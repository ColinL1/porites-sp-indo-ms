#!/usr/bin/env Rscript
# NeighborNet of a distance matrix and its 2D layout, as tables: <out prefix>.nodes.tsv and <out prefix>.edges.tsv.
# usage: network_layout.R <pofad_standardized.tsv> <out prefix>
# env: porites-sp-indo-ms
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
distances <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))
prefix    <- args[2]

set.seed(1)
net <- neighborNet(as.dist(distances))
xy  <- phangorn:::coords(net, dim = "2D")

n_tips <- length(net$tip.label)
nodes <- data.frame(node = seq_len(nrow(xy)), x = xy[, 1], y = xy[, 2],
                    tip = c(net$tip.label, rep("", nrow(xy) - n_tips)))
edges <- data.frame(from = net$edge[, 1], to = net$edge[, 2], split = net$splitIndex)

write.table(nodes, paste0(prefix, ".nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(edges, paste0(prefix, ".edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("network: %d tips, %d nodes, %d edges\n", n_tips, nrow(nodes), nrow(edges)))
