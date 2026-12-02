source("07_rhythm_analysis/shift_models.R")

st <- read.delim("data/iceplant/sample_table.tsv", stringsAsFactors = FALSE)
st <- st[st$in_primary_run, ]
meta <- data.frame(sample = st$sample, cond = ifelse(st$condition == "C", "C3", "CAM"), ZT = st$ZT)
cts <- read_mat("data/iceplant/gene_counts.tsv.gz")
len <- read_mat("data/iceplant/gene_lengths.tsv.gz")
groups <- read.delim("data/iceplant/gene_groups.tsv", stringsAsFactors = FALSE)
dir.create("results/rhythm", recursive = TRUE, showWarnings = FALSE)

ICE <- run_species(cts, len, meta, groups = groups, dry = TRUE, ncores = 4)
ICE$res$species <- "M_crystallinum"
ICE$res$grid <- "ZT0-20 (6 points)"
fwrite(ICE$res, "results/rhythm/iceplant_shift_estimates.tsv.gz", sep = "\t")

P <- prep_dge(cts[, meta$sample], len[, meta$sample], meta)
lc <- cpm(P$y, log = TRUE)
fwrite(data.table(gene_id = rownames(lc), lc), "results/rhythm/iceplant_logcpm.tsv.gz", sep = "\t")
