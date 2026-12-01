source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))

read_mat <- function(path) {
  x <- read.delim(path, check.names = FALSE, row.names = 1)
  as.matrix(x[, -1])
}
cts <- read_mat(COUNTS_TSV)
len <- read_mat(LENGTHS_TSV)
stopifnot(identical(dimnames(cts), dimnames(len)), all(len > 0), !anyNA(cts))

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
stopifnot(!any(FAILED_SAMPLES %in% colnames(cts)))
meta <- meta[!meta$sample %in% FAILED_SAMPLES, ]
stopifnot(setequal(meta$sample, colnames(cts)), nrow(meta) == 35)
stopifnot(all(EXCLUDE %in% meta$sample))
meta <- meta[!meta$sample %in% EXCLUDE, ]

meta$ZT        <- unname(ZT_MAP[meta$timepoint])
stopifnot(!anyNA(meta$ZT))
meta$condition <- factor(meta$group, levels = c("C", "S"))
meta$cell      <- factor(paste0(meta$condition, "_ZT", meta$ZT), levels = CELL_LEVELS)
meta$phase     <- ifelse(meta$ZT < 12, "light", "dark")
meta <- meta[order(meta$condition, meta$ZT, meta$replicate), ]
rownames(meta) <- meta$sample
cts <- cts[, meta$sample]
len <- len[, meta$sample]
stopifnot(identical(colnames(cts), meta$sample))

gff <- read.delim(pipe(sprintf("awk -F'\\t' '$3==\"gene\"' '%s'", GFF_V2)),
                  header = FALSE, quote = "", stringsAsFactors = FALSE)
attr_of <- function(a, key) {
  m <- regmatches(a, regexpr(paste0(key, "=[^;]*"), a))
  out <- rep(NA_character_, length(a))
  out[grepl(paste0(key, "="), a)] <- sub(paste0("^", key, "="), "", m)
  out
}
note <- attr_of(gff$V9, "Note")
hit  <- sub("^Similar to ", "", note)
has_sym <- grepl("^Similar to [^ :]+: ", note)
genes <- data.frame(
  gene_id     = attr_of(gff$V9, "ID"),
  chrom       = gff$V1, start = gff$V4, end = gff$V5, strand = gff$V7,
  biotype     = attr_of(gff$V9, "gene_biotype"),
  symbol      = ifelse(has_sym, sub(":.*$", "", hit), NA),
  description = ifelse(grepl("^Similar to ", note),
                       sub(" \\([^()]*\\)$", "", ifelse(has_sym, sub("^[^:]+: ", "", hit), hit)),
                       note),
  hit_species = ifelse(grepl("\\([^()]*\\)$", note), sub("^.*\\(([^()]*)\\)$", "\\1", note), NA),
  stringsAsFactors = FALSE
)

tmap <- read.delim(TMAP_V2, stringsAsFactors = FALSE)
class_rank <- c("=" = 1, "c" = 2, "j" = 3, "k" = 4, "m" = 5, "n" = 6, "e" = 7, "o" = 8)
tmap <- tmap[tmap$ref_gene_id != "-", ]
tmap$ref_match_len <- suppressWarnings(as.numeric(tmap$ref_match_len))
tmap$ref_match_len[is.na(tmap$ref_match_len)] <- 0
tmap$rank <- ifelse(tmap$class_code %in% names(class_rank), class_rank[tmap$class_code], 99)
tmap <- tmap[order(tmap$qry_gene_id, tmap$rank, -tmap$ref_match_len), ]
tmap <- tmap[!duplicated(tmap$qry_gene_id) & tmap$rank < 99, ]
genes$Mcr_id           <- tmap$ref_gene_id[match(genes$gene_id, tmap$qry_gene_id)]
genes$Mcr_class_code   <- tmap$class_code[match(genes$gene_id, tmap$qry_gene_id)]

maker <- read.delim(pipe(sprintf("awk -F'\\t' '$3==\"gene\"' '%s'", GFF_MAKER2)),
                    header = FALSE, quote = "", stringsAsFactors = FALSE)
maker_note <- vapply(attr_of(maker$V9, "Note"), function(s) if (is.na(s)) NA_character_ else URLdecode(s), "")
genes$Mcr_note <- unname(maker_note[match(genes$Mcr_id, attr_of(maker$V9, "ID"))])
genes$annotation <- ANNOTATION

stopifnot(!anyDuplicated(genes$gene_id), all(rownames(cts) %in% genes$gene_id))
genes <- genes[match(rownames(cts), genes$gene_id), ]
rownames(genes) <- genes$gene_id

y0 <- DGEList(cts, samples = meta, genes = genes, group = meta$cell)
keep <- filterByExpr(y0, group = meta$cell)
message(sprintf("filterByExpr keeps %d of %d genes", sum(keep), length(keep)))

cts_f <- cts[keep, ]
len_f <- len[keep, ]
normMat <- len_f / exp(rowMeans(log(len_f)))
normCts <- cts_f / normMat
eff.lib <- normLibSizes(normCts) * colSums(normCts)
normMat <- sweep(normMat, 2, eff.lib, "*")

y <- DGEList(cts_f, samples = meta, genes = genes[keep, ], group = meta$cell)
y <- scaleOffset(y, log(normMat))
stopifnot(all(is.finite(y$offset)))

write_tsv(data.frame(y$samples[, c("sample", "timepoint", "ZT", "condition", "replicate", "cell", "phase")],
                     lib.size = y$samples$lib.size,
                     eff.lib.size = round(eff.lib)),
          out_table("samples.tsv"))
write_tsv(genes, out_table("gene_annotation_all.tsv"))
saveRDS(y, out_rds("y.rds"))

cat(sprintf("samples: %d  genes kept: %d  cells: %s\n", ncol(y), nrow(y),
            paste(table(y$samples$cell), collapse = " ")))
