suppressPackageStartupMessages({library(edgeR); library(data.table)})
read_mat <- function(p) { x <- read.delim(p, check.names = FALSE, row.names = 1); as.matrix(x[, -1]) }
sd_cts <- read_mat("results/sedum/salmon.merged.gene_counts.tsv")
sst <- read.delim("data/sedum/sample_table.tsv", stringsAsFactors = FALSE)
pr <- fread("results/units/near_identical_candidate_pairs.tsv")[species == "Salb" & passes_sequence == TRUE]
lc <- cpm(DGEList(sd_cts[, sst$run]), log = TRUE, prior.count = 2)
mc <- rowMeans(cpm(DGEList(sd_cts[, sst$run])))
pr <- pr[gene_a %in% rownames(lc) & gene_b %in% rownames(lc)]
pr[, r_full := mapply(function(a, b) cor(lc[a, ], lc[b, ]), gene_a, gene_b)]
pr[, testable := mc[gene_a] >= 1 & mc[gene_b] >= 1]
ed <- pr[testable & r_full >= 0.97]
components <- function(a, b) {
  nodes <- unique(c(a, b)); par <- setNames(nodes, nodes)
  find <- function(x) { while (par[[x]] != x) x <- par[[x]]; x }
  for (i in seq_along(a)) { ra <- find(a[i]); rb <- find(b[i]); if (ra != rb) par[[rb]] <- ra }
  data.frame(gene_id = nodes, root = sapply(nodes, find), stringsAsFactors = FALSE)
}
cc <- components(ed$gene_a, ed$gene_b)
cc$group_id <- paste0("Salb_GRP", match(cc$root, unique(cc$root)))
fwrite(cc[, c("gene_id", "group_id")], "results/units/sedum_units.tsv", sep = "\t")
