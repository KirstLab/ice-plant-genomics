source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))
suppressPackageStartupMessages({
  library(clusterProfiler); library(GOSemSim); library(GO.db); library(AnnotationDbi); library(openxlsx)
  library(data.table)
})

g2g_arg <- sub("^--gene2go=", "", grep("^--gene2go=", commandArgs(trailingOnly = TRUE), value = TRUE))
GENE2GO <- if (length(g2g_arg)) g2g_arg else
  "/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/go_annotation/gene2go.long.tsv"
FDR_GO <- 0.05; MIN_GS <- 10; MAX_GS <- 500; SIM_CUTOFF <- 0.7; MIN_SET <- 10
ONTS <- c(BP = "biological process", MF = "molecular function", CC = "cellular component")
ROOTS <- c("GO:0008150", "GO:0003674", "GO:0005575")

GO_DIR <- file.path(OUT, "go")
for (d in c("tables", "figures")) dir.create(file.path(GO_DIR, d), recursive = TRUE, showWarnings = FALSE)
go_table  <- function(n) file.path(GO_DIR, "tables", n)
go_figure <- function(n) file.path(GO_DIR, "figures", n)

g2g <- read.delim(GENE2GO, stringsAsFactors = FALSE)
stopifnot(all(c("gene_id", "go_id") %in% names(g2g)))
ids <- unique(g2g$go_id)
known <- ids %in% keys(GOTERM)
syn <- intersect(ids[!known], keys(GOSYNONYM))
syn_map <- setNames(vapply(syn, function(s) GOID(GOSYNONYM[[s]]), ""), syn)
g2g$go_id[g2g$go_id %in% syn] <- syn_map[g2g$go_id[g2g$go_id %in% syn]]
dropped <- setdiff(ids[!known], syn)
g2g <- unique(g2g[g2g$go_id %in% keys(GOTERM), c("gene_id", "go_id")])
u <- unique(g2g$go_id)
g2g$ont <- setNames(Ontology(u), u)[g2g$go_id]
anc_env <- list(BP = GOBPANCESTOR, MF = GOMFANCESTOR, CC = GOCCANCESTOR)

res  <- readRDS(out_rds("contrast_results.rds"))
rhy  <- readRDS(out_rds("rhythm_results.rds"))
memb <- read.delim(out_table("clusters_membership.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
tested <- res$S_vs_C_dayavg$gene_id
sym <- setNames(res$S_vs_C_dayavg$symbol, tested)

T2G <- T2N <- UNIV <- list()
ann_summ <- list()
for (o in names(ONTS)) {
  d <- as.data.table(g2g[g2g$ont == o & g2g$gene_id %in% tested, c("go_id", "gene_id")])
  terms <- unique(d$go_id)
  anc <- mget(terms, anc_env[[o]], ifnotfound = NA)
  anc <- lapply(anc, function(v) v[!is.na(v)])
  expand <- data.table(go_id = rep(names(anc), lengths(anc) + 1L),
                       term = unlist(Map(c, names(anc), anc), use.names = FALSE))
  full <- unique(merge(d, expand, by = "go_id", allow.cartesian = TRUE)[, .(term, gene_id)])
  full <- as.data.frame(full[!term %in% c("all", ROOTS)])
  T2G[[o]] <- full
  T2N[[o]] <- data.frame(term = unique(full$term), name = Term(unique(full$term)))
  UNIV[[o]] <- unique(full$gene_id)
  ann_summ[[o]] <- data.frame(ontology = o, genes_tested = length(tested), genes_annotated = length(UNIV[[o]]),
                              pct_annotated = round(100 * length(UNIV[[o]]) / length(tested), 1),
                              terms_after_propagation = length(unique(full$term)))
}
ann_summ <- do.call(rbind, ann_summ)
ann_summ$go_ids_input <- length(ids); ann_summ$go_ids_via_synonym <- length(syn); ann_summ$go_ids_dropped <- length(dropped)
ann_summ$GO_release <- GO_dbInfo()$value[GO_dbInfo()$name == "GOSOURCEDATE"]
write_tsv(ann_summ, go_table("GO_annotation_coverage.tsv"))
print(ann_summ, row.names = FALSE)

sets <- list(); set_info <- list()
add_set <- function(id, family, genes, description) {
  sets[[id]] <<- unique(genes)
  set_info[[id]] <<- data.frame(set = id, family = family, description = description, n_genes = length(unique(genes)))
}
ctr <- c(setNames(paste0("S_vs_C_ZT", ZTS), paste0("ZT", ZTS)), dayavg = "S_vs_C_dayavg")
for (s in names(ctr)) {
  r <- res[[ctr[[s]]]]
  when <- if (s == "dayavg") "averaged over the day" else paste("at", s)
  for (dir in c("up", "down")) {
    add_set(paste0(s, "_", dir), "salt response (FDR < 0.05)", r$gene_id[r$DE == dir],
            sprintf("%s in salt %s, FDR < 0.05", dir, when))
    add_set(paste0(s, "_", dir, "_lfc1"), "salt response (|log2FC| > 1)", r$gene_id[r$strong_DE == dir],
            sprintf("%s in salt %s, glmTreat |log2FC| > 1, FDR < 0.05", dir, when))
  }
}
add_set("interaction", "diel profile differs (C3 vs CAM)", res$interaction$gene_id[res$interaction$FDR < FDR_CUT],
        "condition x time interaction, FDR < 0.05")
add_set("rhythmic_S_only", "diel rhythm", rhy$gene_id[rhy$rhythm_class == "rhythmic in S only"],
        "24-h rhythmic in salt only (cosinor FDR < 0.05)")
add_set("rhythmic_C_only", "diel rhythm", rhy$gene_id[rhy$rhythm_class == "rhythmic in C only"],
        "24-h rhythmic in well-watered only (cosinor FDR < 0.05)")
add_set("diffrhythm", "diel rhythm", rhy$gene_id[rhy$diffrhythm_FDR < FDR_CUT],
        "differential 24-h rhythm S vs C (amplitude and/or phase), FDR < 0.05")
kcols <- grep("^cluster_k", names(memb), value = TRUE)
kcol <- c(setdiff(kcols, "cluster_k4"), kcols)[1]
for (cl in sort(unique(memb[[kcol]]))) {
  add_set(sprintf("%s_%d", sub("cluster_", "", kcol), cl), sprintf("co-expression clusters (%s)", sub("cluster_", "", kcol)),
          memb$gene_id[memb[[kcol]] == cl], sprintf("diel co-expression cluster %d of %s", cl, sub("cluster_k", "k = ", kcol)))
}
set_info <- do.call(rbind, set_info)

semdata <- lapply(names(ONTS), function(o) godata(annoDb = NULL, ont = o, computeIC = FALSE))
names(semdata) <- names(ONTS)
ratio <- function(x) vapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]), 1)

run_one <- function(id, o) {
  g <- intersect(sets[[id]], UNIV[[o]])
  if (length(g) < MIN_SET) return(NULL)
  e <- enricher(g, universe = UNIV[[o]], TERM2GENE = T2G[[o]], TERM2NAME = T2N[[o]],
                minGSSize = MIN_GS, maxGSSize = MAX_GS, pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
  if (is.null(e) || !nrow(e@result)) return(NULL)
  tab <- e@result
  tab$representative <- FALSE
  if (sum(tab$p.adjust < FDR_GO) > 1) {
    e@pvalueCutoff <- FDR_GO; e@ontology <- o
    s <- tryCatch(clusterProfiler::simplify(e, cutoff = SIM_CUTOFF, by = "p.adjust", select_fun = min,
                                            measure = "Wang", semData = semdata[[o]]),
                  error = function(err) { message("simplify failed for ", id, "/", o, ": ", conditionMessage(err)); NULL })
    keep <- if (is.null(s)) tab$ID[tab$p.adjust < FDR_GO] else s@result$ID
    tab$representative[tab$ID %in% keep] <- TRUE
  } else {
    tab$representative[tab$p.adjust < FDR_GO] <- TRUE
  }
  data.frame(set = id, ontology = o, go_id = tab$ID, term = tab$Description,
             n_set_in_term = tab$Count, n_set_annotated = length(g),
             n_term = as.integer(sub("/.*", "", tab$BgRatio)), n_universe = length(UNIV[[o]]),
             fold_enrichment = round(ratio(tab$GeneRatio) / ratio(tab$BgRatio), 3),
             pvalue = signif(tab$pvalue, 4), FDR = signif(tab$p.adjust, 4),
             significant = tab$p.adjust < FDR_GO, representative = tab$representative,
             genes = tab$geneID,
             gene_symbols = vapply(strsplit(tab$geneID, "/"), function(v) {
               s <- sym[v]; paste(unique(s[!is.na(s) & nzchar(s)]), collapse = "/") }, ""),
             stringsAsFactors = FALSE)
}
all_res <- list()
for (id in names(sets)) for (o in names(ONTS)) {
  all_res[[paste(id, o)]] <- run_one(id, o)
}
all_res <- do.call(rbind, all_res)
all_res$annotation <- ANNOTATION
all_res <- all_res[order(all_res$set, all_res$ontology, all_res$pvalue), ]
sig <- all_res[all_res$significant, ]

gz <- gzfile(go_table("GO_enrichment_all_tested.tsv.gz"), "w")
write.table(all_res, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
write_tsv(sig, go_table("GO_enrichment_significant.tsv"))

top_terms <- function(id, o, n = 3) {
  x <- sig[sig$set == id & sig$ontology == o & sig$representative, ]
  paste(head(x$term[order(x$FDR)], n), collapse = "; ")
}
summ <- do.call(rbind, lapply(names(sets), function(id) {
  cbind(set_info[set_info$set == id, ],
        n_annotated_BP = length(intersect(sets[[id]], UNIV$BP)),
        sig_BP = sum(sig$set == id & sig$ontology == "BP"), rep_BP = sum(sig$set == id & sig$ontology == "BP" & sig$representative),
        sig_MF = sum(sig$set == id & sig$ontology == "MF"), sig_CC = sum(sig$set == id & sig$ontology == "CC"),
        top_BP = top_terms(id, "BP"), top_MF = top_terms(id, "MF", 2))
}))
write_tsv(summ, go_table("GO_set_summary.tsv"))
print(summ[, c("set", "n_genes", "sig_BP", "rep_BP", "sig_MF", "sig_CC")], row.names = FALSE)

wb <- createWorkbook()
readme <- data.frame(item = c("annotation", "GO source", "GO release", "test", "universe", "term size",
                              "representative", "run", "sheets"),
  value = c(sprintf("%s genes; GO from eggNOG-mapper 2.1.13 + InterProScan 5.75-106.0, unioned per gene", ANNOTATION),
            GENE2GO, ann_summ$GO_release[1],
            "hypergeometric over-representation (clusterProfiler::enricher), BH FDR per set x ontology; significant = FDR < 0.05",
            "genes tested in the DE analysis with >= 1 term in the ontology (terms propagated to ancestors)",
            sprintf("%d-%d genes within the universe", MIN_GS, MAX_GS),
            sprintf("most significant term of each group of similar terms (Wang similarity > %.1f); others kept, flagged FALSE", SIM_CUTOFF),
            RUN_TAG, "one sheet per gene set: significant terms only; full results in GO_enrichment_all_tested.tsv.gz"))
addWorksheet(wb, "README"); writeData(wb, "README", readme)
addWorksheet(wb, "coverage"); writeData(wb, "coverage", ann_summ)
addWorksheet(wb, "set_summary"); writeData(wb, "set_summary", summ)
for (id in names(sets)) {
  x <- sig[sig$set == id, ]
  if (!nrow(x)) next
  x <- x[order(match(x$ontology, names(ONTS)), !x$representative, x$FDR), setdiff(names(x), "annotation")]
  sh <- substr(id, 1, 31); addWorksheet(wb, sh); writeData(wb, sh, x); freezePane(wb, sh, firstRow = TRUE)
}
saveWorkbook(wb, go_table("GO_enrichment.xlsx"), overwrite = TRUE)

wrap_term <- function(x, w = 48) vapply(x, function(s) paste(strwrap(s, w), collapse = "\n"), "")
dot_matrix <- function(ids, labels, facet = NULL, o = "BP", n_top = 5, title, file) {
  x <- sig[sig$set %in% ids & sig$ontology == o, ]
  if (!nrow(x)) { message("no significant ", o, " terms for ", file); return(invisible()) }
  pick <- unique(unlist(lapply(ids, function(id) {
    y <- x[x$set == id & x$representative, ]; head(y$go_id[order(y$FDR)], n_top) })))
  x <- x[x$go_id %in% pick, ]
  x$col <- factor(labels[x$set], levels = unique(labels))
  if (!is.null(facet)) x$facet <- factor(facet[x$set], levels = unique(facet))
  best <- do.call(rbind, lapply(split(x, x$go_id), function(d) d[which.min(d$FDR), ]))
  lev <- best$go_id[order(match(best$set, ids), best$FDR)]
  term_lab <- setNames(wrap_term(sprintf("%s (%s)", best$term, best$go_id)), best$go_id)
  x$row <- factor(term_lab[x$go_id], levels = rev(term_lab[lev]))
  x$mlog10 <- pmin(-log10(x$FDR), 20)
  p <- ggplot(x, aes(col, row)) +
    geom_point(aes(size = fold_enrichment, colour = mlog10)) +
    scale_colour_gradientn("-log10 FDR", colours = c("#b7d3f6", "#6da7ec", "#2a78d6", "#1c5cab", "#0d366b"),
                           limits = c(-log10(FDR_GO), 20)) +
    scale_size_area("fold\nenrichment", max_size = 5) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, title = title,
         subtitle = sprintf("GO %s; top %d non-redundant terms per set; dots only where FDR < %.2f", ONTS[[o]], n_top, FDR_GO)) +
    theme_de(8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 6.5, lineheight = 0.85),
          legend.position = "right", panel.grid.major = element_line(colour = INK$grid, linewidth = 0.2))
  if (!is.null(facet)) p <- p + facet_grid(~facet)
  h <- 1.6 + 0.24 * nlevels(x$row) + 0.08 * sum(grepl("\n", levels(x$row)))
  w <- 3 + 0.45 * length(unique(labels)) * (if (is.null(facet)) 1 else length(unique(facet))) + 3.2
  stem <- sub("\\.png$", "", file)
  ggsave(go_figure(paste0(stem, ".pdf")), p, width = w, height = h)
  ggsave(go_figure(paste0(stem, ".png")), p, width = w, height = h, dpi = 200)
}
zt_lab <- c(paste0("ZT", ZTS), "day avg"); zt_ids <- c(paste0("ZT", ZTS), "dayavg")
for (tier in c("", "_lfc1")) {
  ids <- c(paste0(zt_ids, "_up", tier), paste0(zt_ids, "_down", tier))
  labs_ <- setNames(rep(zt_lab, 2), ids)
  fac <- setNames(rep(c("Up in salt", "Down in salt"), each = length(zt_ids)), ids)
  for (o in c("BP", "MF")) {
    dot_matrix(ids, labs_, fac, o = o, n_top = 4,
               title = sprintf("Salt-responsive genes per Zeitgeber time (%s)",
                               if (tier == "") "FDR < 0.05" else "|log2FC| > 1, glmTreat"),
               file = sprintf("GO_salt_perZT%s_%s.png", tier, o))
  }
}
cl_ids <- grep("^k[0-9]+_", names(sets), value = TRUE)
dot_matrix(cl_ids, setNames(paste("cluster", sub(".*_", "", cl_ids)), cl_ids), o = "BP", n_top = 6,
           title = "Diel co-expression clusters", file = "GO_clusters_BP.png")
dy_ids <- c("interaction", "diffrhythm", "rhythmic_C_only", "rhythmic_S_only")
dot_matrix(dy_ids, setNames(c("C x time interaction", "differential rhythm", "rhythmic in C only", "rhythmic in S only"), dy_ids),
           o = "BP", n_top = 6, title = "Genes whose diel behaviour differs between C3 and CAM", file = "GO_diel_BP.png")
cat("done:", nrow(sig), "significant term x set x ontology rows\n")
