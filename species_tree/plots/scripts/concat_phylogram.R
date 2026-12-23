#!/usr/bin/env Rscript
# Concatenated ML tree with branch lengths.
# usage: concat_phylogram.R <concat .treefile> <outgroup> <prefix> [tree width in inches]
#        concat_phylogram.R [large | small]   (the standard files of the pipeline run)
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))
suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) <= 1) {
  taxon_set <- if (length(args) == 1) args else "large"
  args <- figure_args(gsub("SET", taxon_set, "results/Porites_sp_v1_2/04_concat/SET/SET_concat.treefile"),
                      "Amuricata_GCA_036669905.1",
                      prefix = paste0("plots/concat_phylogram/concat_phylogram_", taxon_set), args = character())
}
tree_file  <- args[1]
outgroup   <- args[2]
prefix     <- args[3]
tree_width <- if (length(args) >= 4) as.numeric(args[4]) else 3.4

scale_length <- 0.005   # substitutions per site

## ---- tree

tree   <- shorten_outgroup(read_tree_rooted(tree_file, outgroup), outgroup)
layout <- tree_layout(tree)

fig <- tree_plot(layout, tree_width)
fig_width      <- attr(fig, "fig_w")
units_per_inch <- attr(fig, "upi")

## ---- break mark in the middle of the outgroup branch

outgroup_tip <- layout |> filter(label == outgroup)
parent_x     <- layout$x[layout$node == outgroup_tip$parent]
fig <- fig + break_mark((parent_x + outgroup_tip$x) / 2, outgroup_tip$y, units_per_inch, 1 / tree_tip_h)

## ---- supports below 100/100

supports <- layout |> filter(!isTip, nzchar(label), label != "100/100")
fig <- fig + geom_text(data = supports, aes(x, y, label = label), hjust = 1.08, vjust = -0.35,
                       size = node_pt / .pt, colour = ink_muted)

## ---- scale bar: top left, or bottom right for trees narrower than 2 inches

if (tree_width < 2) {
  bar_x <- max(layer_scales(fig)$x$limits) - scale_length - 0.02 * units_per_inch
  bar_y <- 1.6
  text_x <- bar_x + scale_length
  text_hjust <- 1
  text_vjust <- 1.5
} else {
  bar_x <- 0
  bar_y <- Ntip(tree) - 0.3
  text_x <- bar_x
  text_hjust <- 0
  text_vjust <- -0.9
}
fig <- fig +
  annotate("segment", x = bar_x, xend = bar_x + scale_length, y = bar_y, yend = bar_y, colour = ink,
           linewidth = 0.45) +
  annotate("text", x = text_x, y = bar_y, label = paste(scale_length, "substitutions/site"),
           hjust = text_hjust, vjust = text_vjust, size = node_pt / .pt, colour = ink)

## ---- output

fig_height <- tree_height(Ntip(tree))
save_fig(fig, prefix, fig_width, fig_height)
saveRDS(list(plot = fig, width = fig_width, height = fig_height), paste0(prefix, ".rds"))

tibble(outgroup = tree_tip_label(outgroup),
       crown_to_outgroup_length = attr(tree, "crown_to_outgroup"),
       drawn_length = attr(tree, "drawn"),
       max_ingroup_root_to_tip = attr(tree, "ingroup_depth"),
       scale_bar = scale_length) |>
  write_tsv(paste0(prefix, ".tsv"))
