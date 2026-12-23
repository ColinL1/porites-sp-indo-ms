#!/usr/bin/env Rscript
# Mitogenome tree rooted on P. divaricata; branches with bootstrap support below 50 are collapsed, and the branch
# to the outgroup is shortened.
# usage: mitogenome.R <results dir> <out prefix>
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))
suppressPackageStartupMessages(library(ape))

args <- figure_args("results/Porites_sp_v1_2_nf", prefix = "plots/mitogenome/mitogenome")
mito_dir <- file.path(args[1], "10_mitogenome")
prefix   <- args[2]

root_tip    <- "Pdivaricata2"
min_support <- 50
scale_bar   <- 5e-4   # substitutions per site

## ---- tree

tree <- read_tree_rooted(file.path(mito_dir, "iqtree", "mito_tree.treefile"), root_tip)
if (!target %in% tree$tip.label) stop("the tree has no tip ", target)

# weak branches get a negative length, which di2multi() collapses; the zero-length root branch stays
support <- c(rep(NA, Ntip(tree)), suppressWarnings(as.numeric(tree$node.label)))
is_weak <- !is.na(support[tree$edge[, 2]]) & support[tree$edge[, 2]] < min_support
tree    <- shorten_outgroup(tree, root_tip, stem = 0.06, og = 0.3)
lengths <- attributes(tree)[c("crown_to_outgroup", "drawn", "ingroup_depth")]
tree$edge.length <- ifelse(is_weak, -1, pmax(tree$edge.length, 1e-9))
tree   <- ladderize(di2multi(tree, tol = 0), right = FALSE)
layout <- tree_layout(read.tree(text = write.tree(tree)))

## ---- tip labels: species and accession

# "given OZ316978.1.fasta:OZ316978.1" -> OZ316978.1
# "extracted CALNXI010004988.1 (whole contig, ...)" -> CALNXI010004988.1
sources <- read_tsv(file.path(mito_dir, "mito_sources.tsv"), show_col_types = FALSE)
accession <- ifelse(startsWith(sources$source, "extracted "),
                    sub("^extracted (\\S+).*", "\\1", sources$source),
                    sub(".*:", "", sources$source))
names(accession) <- sources$sample

tips <- layout |>
  filter(isTip) |>
  mutate(is_new = label == target,
         species = sample_lab_short[label],
         lab = ifelse(is_new, species, sprintf("%s (%s)", species, accession[label])),
         expr = tip_expr(lab, is_new),
         col = ifelse(is_new, col_new, ink))

## ---- plot

draw <- function(tree_width) {
  label_gap      <- 0.06   # inches
  units_per_inch <- max(layout$x) / tree_width
  label_widths   <- vapply(tips$lab, label_width_in, 0, size_pt = tip_pt)
  width  <- max(tips$x / units_per_inch + label_widths) + label_gap + 0.05
  n_tips <- nrow(tips)

  edges      <- tree_edges(layout, ifelse(layout$label == target, col_new, ink)) |> filter(part != "vc")
  node_text  <- filter(layout, !isTip, nzchar(label))
  root_edge  <- filter(layout, label == root_tip)
  break_x    <- (layout$x[layout$node == root_edge$parent] + root_edge$x) / 2
  scale_y    <- n_tips - 0.3
  scale_text <- paste(format(scale_bar, scientific = FALSE), "substitutions/site")

  p <- ggplot() +
    geom_tree_edges(edges) +
    geom_text(data = tips, aes(x + label_gap * units_per_inch, y, label = expr, colour = col), parse = TRUE,
              hjust = 0, size = tip_size(tips$is_new) / .pt, family = fig_font) +
    geom_text(data = node_text, aes(x, y, label = label), hjust = 1.15, vjust = -0.4, size = node_pt / .pt,
              colour = ink_muted, family = fig_font) +
    break_mark(break_x, root_edge$y, units_per_inch, 1 / tree_tip_h) +
    annotate("segment", x = 0, xend = scale_bar, y = scale_y, yend = scale_y, colour = ink, linewidth = 0.45) +
    annotate("text", x = 0, y = scale_y, label = scale_text, hjust = 0, vjust = -0.9, size = node_pt / .pt,
             colour = ink, family = fig_font) +
    scale_colour_identity() +
    scale_x_continuous(limits = c(-0.03 * units_per_inch, width * units_per_inch), expand = c(0, 0),
                       breaks = NULL) +
    scale_y_continuous(expand = expansion(add = 0.6), breaks = NULL) +
    coord_cartesian(clip = "off") +
    theme_void(base_size = tip_pt, base_family = fig_font) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(4, 4, 4, 4))
  list(plot = p, width = 0.03 + width + 8 / 72, height = tree_height(n_tips))
}

## ---- output

fig <- draw(3.2)
save_fig(fig$plot, prefix, fig$width, fig$height)
saveRDS(draw(1.95)$plot, paste0(prefix, ".rds"))   # narrower tree for the composite

tibble(outgroup = sample_lab[[root_tip]],
       crown_to_outgroup_length = lengths$crown_to_outgroup,
       drawn_length = lengths$drawn,
       max_ingroup_root_to_tip = lengths$ingroup_depth,
       scale_bar = scale_bar) |>
  write_tsv(paste0(prefix, ".tsv"))
