suppressPackageStartupMessages(library(tximport))
st <- read.delim("data/sedum/sample_table.tsv", stringsAsFactors = FALSE)
files <- file.path("results/sedum/salmon", st$run, "quant.sf")
names(files) <- st$run
tx2gene <- read.delim("results/sedum/reference/tx2gene.tsv", stringsAsFactors = FALSE)
txi <- tximport(files, type = "salmon", txOut = TRUE)
gi <- summarizeToGene(txi, tx2gene = tx2gene[, 1:2])
wr <- function(m, fn) write.table(data.frame(gene_id = rownames(m), gene_name = rownames(m), m, check.names = FALSE),
                                  file.path("results/sedum", fn), sep = "\t", quote = FALSE, row.names = FALSE)
wr(gi$counts, "salmon.merged.gene_counts.tsv")
wr(gi$length, "salmon.merged.gene_lengths.tsv")
