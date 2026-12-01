source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))
suppressPackageStartupMessages({ library(ComplexHeatmap); library(cluster) })

k_arg <- sub("^--k=", "", grep("^--k=", commandArgs(trailingOnly = TRUE), value = TRUE))
K_PAPER <- 4
MIN_RANGE_LOG2 <- 1
FLOOR_LOG2CPM <- -2
ELBOW_GAIN <- 0.05

res <- readRDS(out_rds("contrast_results.rds"))
fit <- readRDS(out_rds("fit_cellmeans.rds"))
M <- (fit$coefficients + log(1e6)) / log(2)
M <- pmax(M[, CELL_LEVELS], FLOOR_LOG2CPM)

passes <- function(r) r$FDR < FDR_CUT & r$range_log2 >= MIN_RANGE_LOG2
stopifnot(identical(res$interaction$gene_id, rownames(M)))
sig <- passes(res$interaction) | passes(res$time_in_C) | passes(res$time_in_S)
rng <- function(cols) apply(M[, cols, drop = FALSE], 1, function(v) diff(range(v)))
sig <- sig & (rng(grep("^C_", colnames(M))) >= MIN_RANGE_LOG2 | rng(grep("^S_", colnames(M))) >= MIN_RANGE_LOG2 |
              apply(M[, grep("^S_", colnames(M))] - M[, grep("^C_", colnames(M))], 1, function(v) diff(range(v))) >= MIN_RANGE_LOG2)
genes_used <- rownames(M)[sig]
Z <- t(scale(t(M[genes_used, ])))
message(sprintf("clustering %d genes", nrow(Z)))

set.seed(1)
ks <- 2:12
sub_idx <- sample(nrow(Z), min(4000, nrow(Z)))
D_sub <- dist(Z[sub_idx, ])
km_all <- lapply(ks, function(k) { set.seed(1); kmeans(Z, k, nstart = 50, iter.max = 200, algorithm = "MacQueen") })
kstat <- data.frame(
  k = ks,
  tot_withinss = sapply(km_all, `[[`, "tot.withinss"),
  mean_silhouette = sapply(km_all, function(km) mean(silhouette(km$cluster[sub_idx], D_sub)[, "sil_width"])))
kstat$pct_ss_explained <- round(100 * (1 - kstat$tot_withinss / sum(Z^2)), 1)
kstat$gain_next_k <- c(-diff(kstat$tot_withinss) / sum(Z^2), NA)
write_tsv(kstat, out_table("clusters_k_selection.tsv"))
print(kstat, row.names = FALSE)

K_BEST <- if (length(k_arg)) as.integer(k_arg) else kstat$k[which(kstat$gain_next_k < ELBOW_GAIN)[1]]
message(sprintf("k chosen: %d (paper comparison: %d)", K_BEST, K_PAPER))

p <- ggplot(kstat, aes(k)) +
  geom_line(aes(y = tot_withinss / max(tot_withinss)), colour = COND_COLS["C"], linewidth = 0.7) +
  geom_point(aes(y = tot_withinss / max(tot_withinss)), colour = COND_COLS["C"], size = 2.2) +
  geom_line(aes(y = mean_silhouette / max(mean_silhouette)), colour = COND_COLS["S"], linewidth = 0.7) +
  geom_point(aes(y = mean_silhouette / max(mean_silhouette)), colour = COND_COLS["S"], size = 2.2, shape = 17) +
  geom_vline(xintercept = c(K_PAPER, K_BEST), colour = INK$muted, linetype = c(3, 2)) +
  annotate("text", x = max(ks), y = c(0.97, 0.9), hjust = 1, size = 3,
           label = c("within-cluster SS (scaled)", "mean silhouette (scaled)"), colour = unname(COND_COLS)) +
  scale_x_continuous(breaks = ks) +
  labs(y = "relative to maximum", title = "Choosing k for k-means",
       subtitle = sprintf("dashed: chosen k = %d (elbow, next cluster adds < 5%% of SS); dotted: k = %d (2025 paper)",
                          K_BEST, K_PAPER)) +
  theme_de()
save_plot(p, "clusters_k_selection", 6.5, 4.5)

reorder_clusters <- function(km) {
  cen <- km$centers
  o <- order(apply(cen[, grep("^S_", colnames(cen))], 1, which.max),
             apply(cen[, grep("^C_", colnames(cen))], 1, which.max))
  match(km$cluster, o)
}
panel <- read.csv(PANEL_CSV, stringsAsFactors = FALSE)
membership <- data.frame(fit$genes[genes_used, c("gene_id", "symbol", "description", "Mcr_id", "annotation")])

for (k in unique(c(K_BEST, K_PAPER))) {
  km <- km_all[[which(ks == k)]]
  cl <- reorder_clusters(km)
  membership[[paste0("cluster_k", k)]] <- cl

  prof <- data.frame(gene = rep(genes_used, ncol(Z)), cell = rep(colnames(Z), each = nrow(Z)),
                     z = as.vector(Z), cluster = rep(cl, ncol(Z)))
  prof$condition <- sub("_ZT.*", "", prof$cell)
  prof$ZT <- as.numeric(sub(".*_ZT", "", prof$cell))
  agg <- aggregate(z ~ cluster + condition + ZT, prof, function(v) c(mean = mean(v), sd = sd(v)))
  agg <- data.frame(agg[, 1:3], mean = agg$z[, "mean"], sd = agg$z[, "sd"])
  sizes <- table(cl)
  hits <- merge(panel, data.frame(LOC_id = genes_used, cluster = cl), by = "LOC_id")
  cen <- sapply(split(as.data.frame(Z), cl), colMeans)
  lab <- sapply(names(sizes), function(i) {
    ci <- cen[, i]; cC <- ci[paste0("C_ZT", ZTS)]; cS <- ci[paste0("S_ZT", ZTS)]
    lvl <- mean(cS) - mean(cC)
    sprintf("Cluster %s (n = %d)\nC peak ZT%d, S peak ZT%d; %s", i, sizes[i],
            ZTS[which.max(cC)], ZTS[which.max(cS)],
            ifelse(lvl > 0.5, "higher in salt", ifelse(lvl < -0.5, "lower in salt", "similar level")))
  })
  write_tsv(data.frame(cluster = hits$cluster, hits[, c("label", "LOC_id", "pathway")])[order(hits$cluster, hits$pathway), ],
            out_table(sprintf("clusters_k%d_panel_genes.tsv", k)))
  agg$cluster_lab <- factor(lab[as.character(agg$cluster)], levels = lab)
  p <- ggplot(agg, aes(ZT, mean, colour = condition, fill = condition, shape = condition)) +
    diel_layers() +
    geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) + geom_point(size = 2) +
    facet_wrap(~cluster_lab, ncol = min(4, k)) +
    labs(y = "Expression z-score (mean ± SD)",
         title = sprintf("Diel co-expression clusters, k = %d (%d genes)", k, length(genes_used)),
         subtitle = "Panel-gene membership: tables/clusters_k*_panel_genes.tsv") +
    theme_de(9) + theme(strip.text = element_text(size = 8, hjust = 0))
  save_plot(p, sprintf("clusters_k%d_profiles", k), 3.2 * min(4, k), 2.9 * ceiling(k / 4) + 1)

  hm <- Heatmap(Z, name = "z-score", cluster_columns = FALSE, show_row_names = FALSE,
                row_split = factor(cl), cluster_row_slices = FALSE, show_row_dend = FALSE,
                col = circlize::colorRamp2(c(-2, -1, 0, 1, 2), DIV_COLS),
                column_split = factor(sub("_ZT.*", "", colnames(Z)), levels = c("C", "S"), labels = COND_LABEL),
                column_labels = sub(".*_", "", colnames(Z)), use_raster = TRUE,
                row_title_gp = grid::gpar(fontsize = 8), column_title_gp = grid::gpar(fontsize = 9))
  for (dev in c("pdf", "png")) {
    f <- out_figure(sprintf("clusters_k%d_heatmap.%s", k, dev))
    if (dev == "pdf") pdf(f, 6, 8) else png(f, 6, 8, units = "in", res = 200)
    draw(hm, column_title = sprintf("Fitted diel profiles, k = %d", k)); dev.off()
  }
}

avg <- res$S_vs_C_dayavg
membership$dayavg_logFC <- round(avg$logFC[match(membership$gene_id, avg$gene_id)], 3)
membership$dayavg_FDR   <- signif(avg$FDR[match(membership$gene_id, avg$gene_id)], 4)
membership <- cbind(membership, round(Z, 3))
write_tsv(membership, out_table("clusters_membership.tsv"))

ppck <- panel$LOC_id[panel$symbol == "PPCK1"]
for (k in unique(c(K_BEST, K_PAPER))) {
  cc <- paste0("cluster_k", k)
  pc <- unique(membership[[cc]][membership$gene_id %in% ppck])
  cat(sprintf("k = %d: PPCK1 copies in cluster(s) %s; cluster sizes: %s\n", k, paste(pc, collapse = ","),
              paste(table(membership[[cc]]), collapse = " ")))
}
