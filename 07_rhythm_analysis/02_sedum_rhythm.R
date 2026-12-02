source("07_rhythm_analysis/shift_models.R")

st <- read.delim("data/sedum/sample_table.tsv", stringsAsFactors = FALSE)
meta <- data.frame(sample = st$run, cond = st$condition, ZT = st$ZT)
cts <- read_mat("data/sedum/gene_counts.tsv.gz")
len <- read_mat("data/sedum/gene_lengths.tsv.gz")
groups <- read.delim("data/sedum/gene_groups.tsv", stringsAsFactors = FALSE)
dir.create("results/rhythm", recursive = TRUE, showWarnings = FALSE)

primary <- meta[meta$ZT %in% c(0, 4, 8, 12, 16, 20), ]
alt <- meta[meta$ZT %in% c(2, 6, 10, 14, 18, 22), ]

SED <- run_species(cts, len, primary, groups = groups, dry = TRUE, ncores = 8)
SED$res$species <- "S_album"
SED$res$grid <- "ZT0-20 (6 points)"
fwrite(SED$res, "results/rhythm/sedum_shift_estimates_primary_grid.tsv.gz", sep = "\t")

ALT <- run_species(cts, len, alt, groups = groups, dry = FALSE)
fwrite(ALT$res, "results/rhythm/sedum_shift_estimates_alt_grid.tsv.gz", sep = "\t")

FULL <- run_species(cts, len, meta, groups = groups, dry = FALSE)
fwrite(FULL$res, "results/rhythm/sedum_shift_estimates_full_grid.tsv.gz", sep = "\t")
