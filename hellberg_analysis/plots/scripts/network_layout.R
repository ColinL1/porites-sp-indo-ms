# network_layout.R: NeighborNet of the POFAD distances (as the pipeline's bin/plot_network.R) and its 2D layout,
# as tables for pofad_network.R (phangorn is not in the plotting env).
# usage: Rscript network_layout.R pofad_standardized.tsv out_prefix
#   writes <out_prefix>.nodes.tsv (node, x, y, tip label or empty) and <out_prefix>.edges.tsv (from, to, split)
# env: conda env phylo (ape, phangorn)
suppressPackageStartupMessages({ library(ape); library(phangorn) })
args <- commandArgs(trailingOnly = TRUE)
m <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))
set.seed(1)
nn <- neighborNet(as.dist(m))
xy <- phangorn:::coords(nn, dim = "2D")
nodes <- data.frame(node = seq_len(nrow(xy)), x = xy[, 1], y = xy[, 2],
                    tip = c(nn$tip.label, rep("", nrow(xy) - length(nn$tip.label))))
edges <- data.frame(from = nn$edge[, 1], to = nn$edge[, 2], split = nn$splitIndex)
write.table(nodes, paste0(args[2], ".nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(edges, paste0(args[2], ".edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("network: %d tips, %d nodes, %d edges\n", length(nn$tip.label), nrow(nodes), nrow(edges)))
