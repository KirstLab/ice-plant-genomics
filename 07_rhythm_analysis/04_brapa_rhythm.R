source("07_rhythm_analysis/shift_models.R")

bc <- as.matrix(read.csv("external/brapa/DroughtTimeCourse_CountTable.csv", row.names = 1, check.names = FALSE))
orth <- read.csv("external/brapa/Brapa_Ath_Orthologues.csv", stringsAsFactors = FALSE)
orth <- unique(orth[grepl("^AT[1-5CM]G[0-9]{5}$", orth$Ath_ortho), c("BRA", "Ath_ortho")])
n <- table(orth$BRA)
orth <- orth[orth$BRA %in% names(n)[n == 1], ]
ids <- intersect(rownames(bc), orth$BRA)
cts <- rowsum(bc[ids, ], orth$Ath_ortho[match(ids, orth$BRA)])

p <- regmatches(colnames(cts), regexec("^S([0-9])([DW])([0-9]+)$", colnames(cts)))
tp <- as.integer(sapply(p, `[`, 4))
meta <- data.frame(sample = colnames(cts), cond = ifelse(sapply(p, `[`, 3) == "W", "C3", "CAM"), ZT = 1 + 4 * ((tp - 1) %% 6))
len <- matrix(1000, nrow(cts), ncol(cts), dimnames = dimnames(cts))

BRA <- run_species(cts, len, meta, dry = FALSE)
BRA$res$species <- "B_rapa"
BRA$res$note <- "C3 = well-watered, CAM = drought (labels reused by the model code)"
dir.create("results/rhythm", recursive = TRUE, showWarnings = FALSE)
fwrite(BRA$res, "results/rhythm/brapa_shift_estimates.tsv.gz", sep = "\t")
