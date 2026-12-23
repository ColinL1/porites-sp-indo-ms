#!/usr/bin/env Rscript
# ASTRAL species tree with quartet-support pies.
# usage: astral_quartets.R <astral .tre> <outgroup> <prefix> [tree width in inches] [pp_only]
#        astral_quartets.R [large | small]   (the standard files of the pipeline run)
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))
suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) <= 1) {
  taxon_set <- if (length(args) == 1) args else "large"
  args <- figure_args(gsub("SET", taxon_set, "results/Porites_sp_v1_2/06_astral/SET/SET_astral.tre"),
                      "Amuricata_GCA_036669905.1",
                      prefix = paste0("plots/astral_quartets/astral_quartets_", taxon_set), args = character())
}
tree_file  <- args[1]
outgroup   <- args[2]
prefix     <- args[3]
tree_width <- if (length(args) >= 4) as.numeric(args[4]) else 3.4
pp_only    <- length(args) >= 5 && args[5] == "pp_only"   # print only posterior probabilities below 1

pie_radius_mm <- 1.7

## ---- tree and node values

tree   <- read_tree_rooted(tree_file, outgroup)
layout <- tree_layout(tree, branch.length = "none")
nodes  <- layout |>
  filter(!isTip) |>
  mutate(q1 = astral_value(label, "q1"),
         q2 = astral_value(label, "q2"),
         q3 = astral_value(label, "q3"),
         pp = astral_value(label, "localPP"),
         x_parent = layout$x[match(parent, layout$node)]) |>
  filter(!is.na(q1)) |>
  mutate(q1_text = sprintf("q1 %.2f", q1),
         pp_text = sprintf("PP %.2f", pp),
         branch_text = ifelse(pp < 0.995, paste0(pp_text, "\n", q1_text), q1_text))

## ---- plot

fig <- tree_plot(layout, tree_width)
fig_width      <- attr(fig, "fig_w")
units_per_inch <- attr(fig, "upi")

if (pp_only) {
  pie_edge <- (pie_radius_mm / 25.4 + 0.02) * units_per_inch
  fig <- fig +
    geom_text(data = filter(nodes, pp < 0.995) |> mutate(x_text = x - pie_edge),
              aes(x_text, y, label = pp_text), hjust = 1, vjust = -0.35, size = node_pt / .pt, colour = ink_muted)
} else {
  fig <- fig +
    geom_text(data = nodes, aes((x_parent + x) / 2, y, label = branch_text), vjust = -0.35,
              size = node_pt / .pt, colour = ink_muted, lineheight = 0.9)
}

for (i in seq_len(nrow(nodes))) {
  node <- nodes[i, ]
  fig <- fig + annotation_custom(pie_grob(c(node$q1, node$q2, node$q3), r_mm = pie_radius_mm),
                                 xmin = node$x - 1, xmax = node$x + 1, ymin = node$y - 1, ymax = node$y + 1)
}

# invisible points that create the legend
quartet_names <- names(col_quartet)
legend_points <- tibble(q = factor(quartet_names, quartet_names), x = 0, y = 1)
legend_title  <- if (pp_only) "Quartets" else "Gene-tree quartets"
legend_labels <- if (pp_only) quartet_names else
  c("Main topology (q1)", "First alternative (q2)", "Second alternative (q3)")

fig <- fig +
  geom_point(data = legend_points, aes(x, y, fill = q), shape = 21, size = 0, stroke = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = col_quartet, name = legend_title, labels = legend_labels) +
  guides(fill = guide_legend(override.aes = list(size = 3.2, stroke = 0.3))) +
  theme(legend.position = "inside", legend.position.inside = c(0, 1), legend.justification = c(0, 1),
        legend.title = element_text(size = tip_pt), legend.text = element_text(size = tip_pt - 0.5),
        legend.key.size = unit(3.6, "mm"))

## ---- output

fig_height <- tree_height(Ntip(tree))
save_fig(fig, prefix, fig_width, fig_height)
saveRDS(list(plot = fig, width = fig_width, height = fig_height), paste0(prefix, ".rds"))

nodes |>
  transmute(clade = tree_clades(tree, outgroup)[node - Ntip(tree)], localPP = pp, q1, q2, q3) |>
  write_tsv(paste0(prefix, ".tsv"))
