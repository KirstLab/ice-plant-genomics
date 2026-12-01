source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))
suppressPackageStartupMessages({ library(ComplexHeatmap); library(openxlsx) })

y <- readRDS(out_rds("y_disp.rds"))
design <- model.matrix(~0 + cell, data = y$samples)
colnames(design) <- levels(y$samples$cell)
fit <- glmQLFit(y, design, robust = TRUE)
saveRDS(fit, out_rds("fit_cellmeans.rds"))

for (dev in c("pdf", "png")) {
  f <- out_figure(paste0("qc_ql_dispersion.", dev))
  if (dev == "pdf") pdf(f, 6, 5) else png(f, 6, 5, units = "in", res = 200)
  plotQLDisp(fit, main = "QL dispersion (cell-means model)"); dev.off()
}

cvec <- function(weights) {
  v <- setNames(numeric(ncol(design)), colnames(design))
  v[names(weights)] <- weights
  v
}
zt_later <- ZTS[-1]
one_df <- c(
  setNames(lapply(ZTS, function(z) cvec(setNames(c(1, -1), paste0(c("S_ZT", "C_ZT"), z)))),
           paste0("S_vs_C_ZT", ZTS)),
  list(S_vs_C_dayavg = cvec(setNames(rep(c(1, -1) / length(ZTS), each = length(ZTS)),
                                     c(paste0("S_ZT", ZTS), paste0("C_ZT", ZTS)))))
)
multi_df <- list(
  interaction = sapply(zt_later, function(z)
    cvec(setNames(c(1, -1, -1, 1), c(paste0("S_ZT", z), paste0("C_ZT", z), "S_ZT0", "C_ZT0")))),
  time_in_C = sapply(zt_later, function(z) cvec(setNames(c(1, -1), c(paste0("C_ZT", z), "C_ZT0")))),
  time_in_S = sapply(zt_later, function(z) cvec(setNames(c(1, -1), c(paste0("S_ZT", z), "S_ZT0"))))
)
multi_colnames <- list(
  interaction = paste0("logFC_SvsC_ZT", zt_later, "_minus_ZT0"),
  time_in_C   = paste0("logFC_C_ZT", zt_later, "_vs_ZT0"),
  time_in_S   = paste0("logFC_S_ZT", zt_later, "_vs_ZT0")
)

ANN_COLS <- c("gene_id", "symbol", "description", "Mcr_id", "Mcr_class_code", "Mcr_note",
              "chrom", "start", "end", "strand", "biotype", "annotation")
ann <- fit$genes[, ANN_COLS]

cell_log2cpm <- (fit$coefficients + log(1e6)) / log(2)
range_within <- function(cols) apply(cell_log2cpm[, cols, drop = FALSE], 1, function(v) diff(range(v)))

results <- list()
for (nm in names(one_df)) {
  ct  <- one_df[[nm]]
  qlf <- topTags(glmQLFTest(fit, contrast = ct), n = Inf, sort.by = "none")$table
  trt <- topTags(glmTreat(fit, contrast = ct, lfc = TREAT_LFC), n = Inf, sort.by = "none")$table
  stopifnot(identical(rownames(qlf), rownames(ann)), identical(rownames(trt), rownames(ann)))
  results[[nm]] <- data.frame(
    ann, contrast = nm,
    logFC = qlf$logFC, logCPM = qlf$logCPM, F = qlf$F, PValue = qlf$PValue, FDR = qlf$FDR,
    DE = ifelse(qlf$FDR < FDR_CUT, ifelse(qlf$logFC > 0, "up", "down"), "ns"),
    category_2024 = category_2024(qlf$logFC, qlf$FDR),
    treat_PValue = trt$PValue, treat_FDR = trt$FDR,
    strong_DE = ifelse(trt$FDR < FDR_CUT, ifelse(trt$logFC > 0, "up", "down"), "ns"),
    check.names = FALSE
  )
}
for (nm in names(multi_df)) {
  qlf <- topTags(glmQLFTest(fit, contrast = multi_df[[nm]]), n = Inf, sort.by = "none")$table
  stopifnot(identical(rownames(qlf), rownames(ann)))
  lfc <- qlf[, grep("^logFC", colnames(qlf))]
  colnames(lfc) <- multi_colnames[[nm]]
  span <- switch(nm,
    interaction = apply(sapply(ZTS, function(z) cell_log2cpm[, paste0("S_ZT", z)] - cell_log2cpm[, paste0("C_ZT", z)]),
                        1, function(v) diff(range(v))),
    time_in_C = range_within(paste0("C_ZT", ZTS)),
    time_in_S = range_within(paste0("S_ZT", ZTS)))
  results[[nm]] <- data.frame(ann, contrast = nm, lfc, logCPM = qlf$logCPM, F = qlf$F,
                              PValue = qlf$PValue, FDR = qlf$FDR, range_log2 = span,
                              DE = ifelse(qlf$FDR < FDR_CUT, "significant", "ns"), check.names = FALSE)
}
saveRDS(results, out_rds("contrast_results.rds"))

write_tsv(data.frame(ann[, c("gene_id", "symbol", "annotation")], round(cell_log2cpm, 4), check.names = FALSE),
          out_table("fitted_cell_log2cpm.tsv"))

for (nm in names(results)) {
  r <- results[[nm]]
  write_tsv(r[order(r$PValue), ], out_table(paste0("DE_", nm, ".tsv")))
}

CATS <- c("highly upregulated", "upregulated", "marginally upregulated",
          "marginally downregulated", "downregulated", "highly downregulated")
summ_all <- do.call(rbind, lapply(names(results), function(nm) {
  r <- results[[nm]]
  is1 <- nm %in% names(one_df)
  cats <- if (is1) as.vector(table(factor(r$category_2024, levels = CATS))) else rep(NA, length(CATS))
  data.frame(contrast = nm, df = if (is1) 1L else ncol(multi_df[[nm]]), genes_tested = nrow(r),
             FDR05_total = sum(r$DE != "ns"),
             FDR05_up = if (is1) sum(r$DE == "up") else NA, FDR05_down = if (is1) sum(r$DE == "down") else NA,
             treat_lfc1_up = if (is1) sum(r$strong_DE == "up") else NA,
             treat_lfc1_down = if (is1) sum(r$strong_DE == "down") else NA,
             t(setNames(cats, CATS)), check.names = FALSE)
}))
write_tsv(summ_all, out_table("DE_summary.tsv"))
print(summ_all[, 1:8], row.names = FALSE)

wb <- createWorkbook()
readme <- data.frame(
  sheet = c("summary", names(results)),
  description = c(
    "Number of genes per contrast at FDR < 0.05 (QL F-test) and with |log2FC| > 1 (glmTreat, FDR < 0.05).",
    paste0("Salt (S) minus well-watered (C) at ZT", ZTS, " (lights on ZT0, off ZT12). logFC = log2(S/C)."),
    "Salt minus well-watered averaged over the six ZTs (mean of the per-ZT log2FCs).",
    "Condition x time interaction (5 df): does the diel profile differ between C3 and CAM?",
    "Time effect within well-watered plants (5 df): diel genes in C3.",
    "Time effect within salt-treated plants (5 df): diel genes in CAM."),
  stringsAsFactors = FALSE)
readme <- rbind(readme, data.frame(sheet = "note",
  description = sprintf("Gene IDs are %s LOC_* IDs; they are NOT stable across annotation versions. Run: %s.", ANNOTATION, RUN_TAG)))
addWorksheet(wb, "README"); writeData(wb, "README", readme)
addWorksheet(wb, "summary"); writeData(wb, "summary", summ_all)
for (nm in names(results)) {
  sh <- substr(nm, 1, 31)
  addWorksheet(wb, sh)
  r <- results[[nm]]
  writeData(wb, sh, r[order(r$PValue), ])
  freezePane(wb, sh, firstRow = TRUE)
}
saveWorkbook(wb, out_table("DE_results.xlsx"), overwrite = TRUE)

md <- do.call(rbind, lapply(names(one_df), function(nm) results[[nm]][, c("contrast", "logCPM", "logFC", "DE")]))
md$contrast <- factor(md$contrast, levels = names(one_df),
                      labels = c(paste0("S vs C at ZT", ZTS), "S vs C, day average"))
md$DE <- factor(md$DE, levels = c("ns", "down", "up"))
md <- md[order(md$DE), ]
n_lab <- aggregate(DE ~ contrast, md, function(d) sprintf("up %d / down %d", sum(d == "up"), sum(d == "down")))
p <- ggplot(md, aes(logCPM, logFC, colour = DE)) +
  geom_hline(yintercept = 0, colour = INK$axis, linewidth = 0.3) +
  geom_point(size = 0.35, alpha = 0.6) +
  geom_text(data = n_lab, aes(x = Inf, y = Inf, label = DE), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.5, size = 2.8, colour = INK$secondary) +
  facet_wrap(~contrast, ncol = 4) +
  scale_colour_manual(NULL, values = c(ns = INK$axis, down = DIV_COLS[1], up = DIV_COLS[5]),
                      labels = c(ns = "not DE", down = "down in salt", up = "up in salt")) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Average log2 CPM", y = "log2 fold change (S / C)",
       title = "Salt vs well-watered, per Zeitgeber time and day-averaged (FDR < 0.05)") +
  theme_de()
save_plot(p, "DE_MD_plots", 12, 6.5)

for (dir in c("up", "down")) {
  sets <- setNames(lapply(paste0("S_vs_C_ZT", ZTS), function(nm) results[[nm]]$gene_id[results[[nm]]$DE == dir]),
                   paste0("ZT", ZTS))
  m <- make_comb_mat(sets)
  m <- m[comb_size(m) >= 10]
  up <- UpSet(m, set_order = paste0("ZT", ZTS), comb_order = order(-comb_size(m)),
              column_title = sprintf("Genes %s in salt at each ZT (FDR < 0.05; intersections >= 10 genes)",
                                     ifelse(dir == "up", "up", "down")),
              comb_col = ifelse(dir == "up", DIV_COLS[5], DIV_COLS[1]),
              top_annotation = upset_top_annotation(m, add_numbers = TRUE, numbers_rot = 90,
                                                    numbers_gp = grid::gpar(fontsize = 6)))
  for (dev in c("pdf", "png")) {
    f <- out_figure(sprintf("DE_upset_perZT_%s.%s", dir, dev))
    if (dev == "pdf") pdf(f, 11, 5) else png(f, 11, 5, units = "in", res = 200)
    draw(up); dev.off()
  }
}

yet <- DGEList(y$counts, group = y$samples$condition)
yet <- normLibSizes(yet)
yet <- estimateDisp(yet)
et <- topTags(exactTest(yet, pair = c("C", "S")), n = Inf, sort.by = "none")$table
glm_avg <- results$S_vs_C_dayavg
xc <- data.frame(
  metric = c("pearson_r_logFC", "exact_FDR05", "glm_dayavg_FDR05", "both_FDR05", "exact_only", "glm_only",
             "exact_treat_like_|lfc|>1&FDR05", "glm_treat_lfc1"),
  value = c(round(cor(et$logFC, glm_avg$logFC), 4),
            sum(et$FDR < FDR_CUT), sum(glm_avg$FDR < FDR_CUT),
            sum(et$FDR < FDR_CUT & glm_avg$FDR < FDR_CUT),
            sum(et$FDR < FDR_CUT & glm_avg$FDR >= FDR_CUT),
            sum(et$FDR >= FDR_CUT & glm_avg$FDR < FDR_CUT),
            sum(et$FDR < FDR_CUT & abs(et$logFC) > 1), sum(glm_avg$strong_DE != "ns")))
write_tsv(xc, out_table("crosscheck_exacttest_vs_glm_dayavg.tsv"))
print(xc, row.names = FALSE)
