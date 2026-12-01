source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))
suppressPackageStartupMessages(library(ComplexHeatmap))

y     <- readRDS(out_rds("y.rds"))
fit   <- readRDS(out_rds("fit_cellmeans.rds"))
res   <- readRDS(out_rds("contrast_results.rds"))
rhy   <- readRDS(out_rds("rhythm_results.rds"))
memb  <- read.delim(out_table("clusters_membership.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
annot <- read.delim(out_table("gene_annotation_all.tsv"), stringsAsFactors = FALSE)
panel <- read.csv(PANEL_CSV, stringsAsFactors = FALSE)

stopifnot(!anyDuplicated(panel$LOC_id), !anyDuplicated(panel$label))
miss <- setdiff(panel$LOC_id, annot$gene_id)
if (length(miss)) stop("panel LOC IDs absent from ", ANNOTATION, ": ", paste(miss, collapse = ", "))
chk <- annot[match(panel$LOC_id, annot$gene_id), ]
bad_mcr <- panel$label[!is.na(chk$Mcr_id) & chk$Mcr_id != panel$Mcr_id]
if (length(bad_mcr)) warning("panel Mcr_id differs from the best tmap match for: ", paste(bad_mcr, collapse = ", "))
panel$v2_symbol <- chk$symbol
panel$v2_description <- chk$description
panel$expressed <- panel$LOC_id %in% rownames(y)
if (any(!panel$expressed)) message("filtered out (low expression): ", paste(panel$label[!panel$expressed], collapse = ", "))
pe <- panel[panel$expressed, ]
pe$pathway <- factor(pe$pathway, levels = unique(panel$pathway))

getcol <- function(nm, col) res[[nm]][[col]][match(pe$LOC_id, res[[nm]]$gene_id)]
tab <- pe[, c("label", "symbol", "pathway", "LOC_id", "Mcr_id", "class_code", "source", "note", "v2_description")]
tab$annotation <- ANNOTATION
tab$dayavg_logFC <- getcol("S_vs_C_dayavg", "logFC")
tab$dayavg_FDR <- getcol("S_vs_C_dayavg", "FDR")
tab$dayavg_category_2024 <- getcol("S_vs_C_dayavg", "category_2024")
tab$dayavg_strong_lfc1 <- getcol("S_vs_C_dayavg", "strong_DE")
for (z in ZTS) {
  nm <- paste0("S_vs_C_ZT", z)
  tab[[paste0("logFC_ZT", z)]] <- getcol(nm, "logFC")
  tab[[paste0("FDR_ZT", z)]] <- getcol(nm, "FDR")
  tab[[paste0("category_ZT", z)]] <- getcol(nm, "category_2024")
}
tab$interaction_FDR <- getcol("interaction", "FDR")
tab$time_in_C_FDR <- getcol("time_in_C", "FDR")
tab$time_in_S_FDR <- getcol("time_in_S", "FDR")
rcols <- c("peak_ZT_C", "peak_ZT_S", "phase_shift_h", "amp_C_log2", "amp_S_log2", "rhythm_C_FDR", "rhythm_S_FDR",
           "diffrhythm_FDR", "cosinor_adequate", "rhythm_class")
tab <- cbind(tab, rhy[match(pe$LOC_id, rhy$gene_id), rcols])
for (cc in grep("^cluster_k", colnames(memb), value = TRUE)) tab[[cc]] <- memb[[cc]][match(pe$LOC_id, memb$gene_id)]
num <- vapply(tab, is.numeric, logical(1))
tab[num] <- lapply(tab[num], signif, 4)
write_tsv(tab, out_table("gene_panel_results.tsv"))
write_tsv(panel[!panel$expressed, c("label", "LOC_id", "Mcr_id", "pathway")], out_table("gene_panel_not_expressed.tsv"))

lcpm <- cpm(y, log = TRUE)[pe$LOC_id, , drop = FALSE]
long <- data.frame(LOC_id = rep(pe$LOC_id, ncol(lcpm)), sample = rep(colnames(lcpm), each = nrow(lcpm)),
                   log2cpm = as.vector(lcpm))
long <- cbind(long, y$samples[long$sample, c("condition", "ZT")])
agg <- do.call(rbind, lapply(split(long, list(long$LOC_id, long$condition, long$ZT), drop = TRUE), function(d)
  data.frame(LOC_id = d$LOC_id[1], condition = d$condition[1], ZT = d$ZT[1],
             mean = mean(d$log2cpm), se = sd(d$log2cpm) / sqrt(nrow(d)))))
agg <- merge(agg, pe[, c("LOC_id", "label", "pathway")], by = "LOC_id")
long <- merge(long, pe[, c("LOC_id", "label", "pathway")], by = "LOC_id")
sig_lab <- with(tab, sprintf("%s\nS/C %+.1f log2%s", label, dayavg_logFC, ifelse(dayavg_FDR < FDR_CUT, " *", "")))
names(sig_lab) <- tab$label
for (pw in levels(pe$pathway)) {
  a <- agg[agg$pathway == pw, ]; l <- long[long$pathway == pw, ]
  if (!nrow(a)) next
  lv <- pe$label[pe$pathway == pw]
  l$ZTj <- l$ZT + ifelse(l$condition == "C", -0.4, 0.4)
  a$facet <- factor(sig_lab[a$label], levels = sig_lab[lv]); l$facet <- factor(sig_lab[l$label], levels = sig_lab[lv])
  n <- length(lv); nc <- min(5, n)
  p <- ggplot(a, aes(ZT, mean, colour = condition, fill = condition, shape = condition)) +
    diel_layers() +
    geom_point(data = l, aes(ZTj, log2cpm), size = 0.9, alpha = 0.35) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.8, linewidth = 0.4) +
    geom_line(linewidth = 0.7) + geom_point(size = 2) +
    facet_wrap(~facet, ncol = nc, scales = "free_y") +
    labs(y = "log2 CPM (length- and TMM-normalised)",
         title = sprintf("%s genes: diel expression, salt vs well-watered", pw),
         subtitle = "Lines: mean ± SE; small points: replicates. Title: day-averaged log2(S/C), * FDR < 0.05") +
    theme_de(9) + theme(strip.text = element_text(size = 8))
  save_plot(p, paste0("panel_profiles_", gsub("[^A-Za-z0-9]+", "_", pw)), 2.6 * nc + 0.6, 2.4 * ceiling(n / nc) + 1.2)
}

L <- as.matrix(tab[, c(paste0("logFC_ZT", ZTS), "dayavg_logFC")])
Fd <- as.matrix(tab[, c(paste0("FDR_ZT", ZTS), "dayavg_FDR")])
dimnames(L) <- dimnames(Fd) <- list(tab$label, c(paste0("ZT", ZTS), "day avg"))
lim <- 4
hm <- Heatmap(pmax(pmin(L, lim), -lim), name = "log2(S/C)",
              col = circlize::colorRamp2(c(-lim, -lim / 2, 0, lim / 2, lim), DIV_COLS),
              cluster_rows = FALSE, cluster_columns = FALSE,
              row_split = tab$pathway, row_title_gp = grid::gpar(fontsize = 8), row_title_rot = 0,
              column_split = factor(c(rep("per ZT", length(ZTS)), "avg"), levels = c("per ZT", "avg")),
              column_title = NULL, row_names_gp = grid::gpar(fontsize = 7), column_names_gp = grid::gpar(fontsize = 8),
              rect_gp = grid::gpar(col = INK$surface, lwd = 1),
              cell_fun = function(j, i, x, yy, w, h, fill)
                if (!is.na(Fd[i, j]) && Fd[i, j] < FDR_CUT) grid::grid.text("*", x, yy, gp = grid::gpar(fontsize = 8, col = INK$primary)),
              heatmap_legend_param = list(at = c(-lim, -2, 0, 2, lim), labels = c(paste0("<=-", lim), -2, 0, 2, paste0(">=", lim))))
for (dev in c("pdf", "png")) {
  f <- out_figure(paste0("panel_logFC_heatmap.", dev))
  if (dev == "pdf") pdf(f, 6, 10) else png(f, 6, 10, units = "in", res = 200)
  draw(hm, column_title = "Salt vs well-watered per ZT (* FDR < 0.05; lights off at ZT12)",
       column_title_gp = grid::gpar(fontsize = 9)); dev.off()
}

M <- (fit$coefficients + log(1e6)) / log(2)
Zall <- t(scale(t(pmax(M[, CELL_LEVELS], -2))))
Zall <- Zall[is.finite(rowSums(Zall)), ]
int_fdr <- res$interaction$FDR[match(rownames(Zall), res$interaction$gene_id)]
ppck <- pe[pe$symbol == "PPCK1", c("label", "LOC_id")]
R <- cor(t(Zall), t(Zall[ppck$LOC_id, , drop = FALSE]))
colnames(R) <- ppck$label
nb <- data.frame(annot[match(rownames(Zall), annot$gene_id), c("gene_id", "symbol", "description", "Mcr_id", "annotation")],
                 round(R, 3), interaction_FDR = signif(int_fdr, 4),
                 dayavg_logFC = round(res$S_vs_C_dayavg$logFC[match(rownames(Zall), res$S_vs_C_dayavg$gene_id)], 3),
                 dayavg_FDR = signif(res$S_vs_C_dayavg$FDR[match(rownames(Zall), res$S_vs_C_dayavg$gene_id)], 4),
                 check.names = FALSE)
main2 <- ppck$label[ppck$LOC_id %in% c("LOC_00016861", "LOC_00016862")]
nb$min_r_main_PPCK1 <- apply(R[, main2, drop = FALSE], 1, min)
nb$is_PPCK1_reference <- nb$gene_id %in% ppck$LOC_id[ppck$label %in% main2]
nb$neighbour <- nb$min_r_main_PPCK1 >= 0.8 & nb$interaction_FDR < FDR_CUT & !nb$is_PPCK1_reference
nb$paper_2025_gene <- nb$gene_id %in% pe$LOC_id[pe$pathway == "PPCK1 network" | pe$symbol == "UVR8"]
nb <- nb[order(-nb$min_r_main_PPCK1), ]
write_tsv(nb[nb$neighbour | nb$paper_2025_gene | nb$gene_id %in% ppck$LOC_id, ], out_table("PPCK1_coexpression_neighbours.tsv"))
cat(sprintf("PPCK1 neighbours (r >= 0.8 with both named copies, interaction FDR < 0.05): %d genes (%d up in salt)\n",
            sum(nb$neighbour), sum(nb$neighbour & nb$dayavg_FDR < FDR_CUT & nb$dayavg_logFC > 0)))
print(nb[nb$paper_2025_gene, c("gene_id", "symbol", "min_r_main_PPCK1", "interaction_FDR", "dayavg_logFC")], row.names = FALSE)

cat("\nPanel sanity checks (day-averaged log2 S/C, FDR; peak ZT C -> S):\n")
print(tab[tab$label %in% c("PPC1", "PPCK1 (Mcr_009573)", "PPCK1 (Mcr_009574)", "MOD1 (NADP-ME)", "PPDK", "LHY", "TOC1",
                           "LUX (Mcr_014497)"),
          c("label", "dayavg_logFC", "dayavg_FDR", "peak_ZT_C", "peak_ZT_S", "diffrhythm_FDR")], row.names = FALSE)
