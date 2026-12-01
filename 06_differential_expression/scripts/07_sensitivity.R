suppressPackageStartupMessages(library(edgeR))
DE_DIR <- "/blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq/de_edgeR"
PRIMARY <- "excl_D21_0AM_C2"; ALT <- "all_samples"
a <- readRDS(file.path(DE_DIR, "results", PRIMARY, "rds", "contrast_results.rds"))
b <- readRDS(file.path(DE_DIR, "results", ALT, "rds", "contrast_results.rds"))

cmp <- do.call(rbind, lapply(names(a), function(nm) {
  x <- a[[nm]]; z <- b[[nm]]
  g <- intersect(x$gene_id, z$gene_id)
  x <- x[match(g, x$gene_id), ]; z <- z[match(g, z$gene_id), ]
  sa <- x$FDR < 0.05; sb <- z$FDR < 0.05
  lfc <- if ("logFC" %in% names(x)) cor(x$logFC, z$logFC) else NA
  data.frame(contrast = nm, genes_common = length(g),
             DE_primary = sum(sa), DE_all_samples = sum(sb), DE_both = sum(sa & sb),
             jaccard = round(sum(sa & sb) / sum(sa | sb), 3), logFC_pearson = round(lfc, 4))
}))
write.table(cmp, file.path(DE_DIR, "results", "sensitivity_D21_0AM_C2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cmp, row.names = FALSE)
