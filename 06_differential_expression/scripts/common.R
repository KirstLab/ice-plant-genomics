suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
})

PROJ   <- "/blue/kirst/wendellpereira/ice_plant/ice_plant_RNAseq"
DE_DIR <- file.path(PROJ, "de_edgeR")

COUNTS_TSV  <- file.path(PROJ, "results/star_salmon/salmon.merged.gene_counts.tsv")
LENGTHS_TSV <- file.path(PROJ, "results/star_salmon/salmon.merged.gene_lengths.tsv")
META_CSV    <- file.path(PROJ, "sample_metadata.csv")
GFF_V2      <- file.path(PROJ, "IcePlantAssembly_Polished.fasta.functional_note.pseudo_label.gff")
TMAP_V2     <- "/blue/kirst/wendellpereira/ice_plant/eviann_annotation_v2/EviAnnV2_vs_MAKER2.IcePlantAssembly_Polished.fasta.functional_note.pseudo_label.gff.tmap"
GFF_MAKER2  <- "/blue/kirst/wendellpereira/ice_plant/eviann_annotation/ICE_V1_polished_MAKER2_AllModels.gff"
PANEL_CSV   <- file.path(DE_DIR, "gene_panel.csv")

ANNOTATION <- "EviAnn_v2"

FAILED_SAMPLES <- "D21_0AM_S3"

ZT_MAP <- c("8AM" = 0, "12PM" = 4, "4PM" = 8, "8PM" = 12, "0AM" = 16, "4AM" = 20)
ZTS    <- unname(sort(ZT_MAP))
COND_LABEL <- c(C = "Well-watered (C3)", S = "Salt 21 d (CAM)")
CELL_LEVELS <- paste0(rep(c("C", "S"), each = length(ZTS)), "_ZT", rep(ZTS, 2))

FDR_CUT <- 0.05
TREAT_LFC <- 1

.args <- commandArgs(trailingOnly = TRUE)
.excl <- sub("^--exclude=", "", grep("^--exclude=", .args, value = TRUE))
EXCLUDE <- if (length(.excl) && nzchar(.excl)) strsplit(.excl, ",")[[1]] else character(0)
RUN_TAG <- if (length(EXCLUDE)) paste0("excl_", paste(EXCLUDE, collapse = "_")) else "all_samples"
OUT <- file.path(DE_DIR, "results", RUN_TAG)
for (d in c("tables", "figures", "rds")) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
out_table  <- function(name) file.path(OUT, "tables", name)
out_figure <- function(name) file.path(OUT, "figures", name)
out_rds    <- function(name) file.path(OUT, "rds", name)
message("run: ", RUN_TAG, " -> ", OUT)

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

category_2024 <- function(logFC, fdr) {
  cat <- ifelse(logFC > 1.5, "highly upregulated",
         ifelse(logFC > 1,   "upregulated",
         ifelse(logFC > 0,   "marginally upregulated",
         ifelse(logFC < -1.5, "highly downregulated",
         ifelse(logFC < -1,   "downregulated",
                              "marginally downregulated")))))
  ifelse(fdr < FDR_CUT, cat, "not DE")
}

wrap12 <- function(h) ((h + 12) %% 24) - 12

COND_COLS  <- c(C = "#2a78d6", S = "#eb6834")
COND_SHAPE <- c(C = 16, S = 17)
INK <- list(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781",
            grid = "#e1e0d9", axis = "#c3c2b7", surface = "#fcfcfb")
DIV_COLS <- c("#184f95", "#6da7ec", "#f0efec", "#ec8a89", "#b72d2c")
DARK_FILL <- "#e1e0d9"

theme_de <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.background  = element_rect(fill = INK$surface, colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = INK$grid, linewidth = 0.3),
      axis.line        = element_line(colour = INK$axis, linewidth = 0.3),
      axis.text        = element_text(colour = INK$secondary),
      axis.title       = element_text(colour = INK$secondary),
      plot.title       = element_text(colour = INK$primary, face = "bold"),
      plot.subtitle    = element_text(colour = INK$secondary),
      strip.text       = element_text(colour = INK$primary, face = "bold"),
      legend.text      = element_text(colour = INK$secondary),
      legend.position  = "top"
    )
}

diel_layers <- function() {
  list(
    annotate("rect", xmin = 12, xmax = 22, ymin = -Inf, ymax = Inf, fill = DARK_FILL, alpha = 0.6),
    scale_x_continuous("Zeitgeber time (h; lights off at ZT12)", breaks = ZTS, limits = c(-1, 22), expand = c(0, 0)),
    scale_colour_manual(NULL, values = COND_COLS, labels = COND_LABEL),
    scale_fill_manual(NULL, values = COND_COLS, labels = COND_LABEL),
    scale_shape_manual(NULL, values = COND_SHAPE, labels = COND_LABEL)
  )
}

save_plot <- function(p, name, width, height) {
  ggsave(out_figure(paste0(name, ".pdf")), p, width = width, height = height)
  ggsave(out_figure(paste0(name, ".png")), p, width = width, height = height, dpi = 200)
}
