source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))
suppressPackageStartupMessages(library(ComplexHeatmap))

y <- readRDS(out_rds("y.rds"))
s <- y$samples
lcpm <- cpm(y, log = TRUE)

s$sample <- factor(s$sample, levels = s$sample)
p <- ggplot(s, aes(sample, lib.size / 1e6, fill = condition)) +
  geom_col(width = 0.8) +
  scale_fill_manual(NULL, values = COND_COLS, labels = COND_LABEL) +
  labs(x = NULL, y = "Assigned reads (millions)", title = "Library sizes (Salmon estimated counts)") +
  theme_de() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
save_plot(p, "qc_library_sizes", 9, 4)

mds <- plotMDS(lcpm, top = 500, dim.plot = c(1, 2), plot = FALSE)
ve <- round(100 * mds$var.explained, 1)
coords <- mds$eigen.vectors[, 1:4] %*% diag(sqrt(mds$eigen.values[1:4]))
md <- rbind(
  data.frame(s, x = coords[, 1], y = coords[, 2], dims = sprintf("Dim 1 (%.1f%%) vs Dim 2 (%.1f%%)", ve[1], ve[2])),
  data.frame(s, x = coords[, 3], y = coords[, 4], dims = sprintf("Dim 3 (%.1f%%) vs Dim 4 (%.1f%%)", ve[3], ve[4]))
)
md$flag <- ifelse(md$sample == "D21_0AM_C2", "D21_0AM_C2", "")
p <- ggplot(md, aes(x, y, colour = condition, shape = condition)) +
  geom_point(size = 2.6) +
  geom_text(aes(label = paste0("ZT", ZT)), size = 2.4, nudge_y = 0.12, colour = INK$secondary, show.legend = FALSE) +
  geom_text(aes(label = flag), size = 2.6, nudge_y = -0.18, colour = INK$primary, show.legend = FALSE) +
  facet_wrap(~dims, scales = "free") +
  scale_colour_manual(NULL, values = COND_COLS, labels = COND_LABEL) +
  scale_shape_manual(NULL, values = COND_SHAPE, labels = COND_LABEL) +
  labs(x = "Leading log2FC dimension", y = "Leading log2FC dimension",
       title = "MDS of samples (top 500 genes, pairwise)") +
  theme_de()
save_plot(p, "qc_mds", 11, 5)

top <- head(order(apply(lcpm, 1, var), decreasing = TRUE), 2000)
L <- lcpm[top, ]
d_rep <- vapply(seq_len(ncol(L)), function(j) {
  mates <- which(s$cell == s$cell[j] & seq_len(ncol(L)) != j)
  sqrt(sum((L[, j] - rowMeans(L[, mates, drop = FALSE]))^2))
}, numeric(1))
score <- data.frame(sample = s$sample, cell = s$cell, n_mates = as.integer(table(s$cell)[s$cell]) - 1L,
                    dist_to_mates = round(d_rep, 2), score = round(d_rep / median(d_rep), 2))
score <- score[order(-score$score), ]
write_tsv(score, out_table("qc_replicate_outlier_score.tsv"))
print(head(score, 8), row.names = FALSE)

cc <- cor(L)
seq_cols <- circlize::colorRamp2(seq(min(cc), 1, length.out = 5),
                                 c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))
ha <- HeatmapAnnotation(condition = s$condition, ZT = factor(s$ZT, levels = ZTS),
                        col = list(condition = COND_COLS,
                                   ZT = setNames(c("#fdf2d0", "#f9dc8c", "#f2b940", "#8a8f99", "#5b606b", "#30343c"), ZTS)),
                        annotation_name_gp = grid::gpar(fontsize = 8))
hm <- Heatmap(cc, name = "Pearson r", col = seq_cols, top_annotation = ha,
              row_names_gp = grid::gpar(fontsize = 6), column_names_gp = grid::gpar(fontsize = 6),
              column_title = "Sample correlation (log-CPM, 2,000 most variable genes)")
for (dev in c("pdf", "png")) {
  f <- out_figure(paste0("qc_sample_correlation.", dev))
  if (dev == "pdf") pdf(f, 9, 8) else png(f, 9, 8, units = "in", res = 200)
  draw(hm); dev.off()
}

design <- model.matrix(~0 + cell, data = s)
colnames(design) <- levels(s$cell)
y <- estimateDisp(y, design, robust = TRUE)
saveRDS(y, out_rds("y_disp.rds"))
for (dev in c("pdf", "png")) {
  f <- out_figure(paste0("qc_bcv.", dev))
  if (dev == "pdf") pdf(f, 6, 5) else png(f, 6, 5, units = "in", res = 200)
  plotBCV(y, main = sprintf("BCV (common %.3f)", sqrt(y$common.dispersion))); dev.off()
}
cat(sprintf("common BCV = %.3f\n", sqrt(y$common.dispersion)))
