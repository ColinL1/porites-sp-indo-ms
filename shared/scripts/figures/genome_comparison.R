#!/usr/bin/env Rscript
# Genome comparison figure: A shared orthogroups, B GO enrichment, C COG composition; the second version adds
# D, the assembly and annotation table.
# usage: genome_comparison.R <funannotate_compare dir> <out prefix> <out prefix with table> <orthology .rds>
#                               <go .panels.rds> <stats table .tsv>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "setup.R"))
suppressPackageStartupMessages(library(gridExtra))

args <- commandArgs(trailingOnly = TRUE)
fc_dir       <- args[1]
prefix       <- args[2]
prefix_table <- args[3]
orthology    <- readRDS(args[4])
go           <- readRDS(args[5])
stats_file   <- args[6]

page_width <- 7.5   # inches
text_pt    <- 7

## ---- A: shared orthogroups

panel_orthology <- wrap_elements(full = orthology & theme(text = element_text(size = text_pt),
                                                          axis.title = element_text(size = text_pt)))

## ---- B: GO enrichment, with the legend below or to the right

panel_go <- go$B +
  theme(legend.title = element_text(size = text_pt - 0.5),
        legend.text = element_text(size = text_pt - 1),
        legend.key.height = unit(2.5, "mm"),
        axis.text.y = element_text(size = text_pt - 1, lineheight = 0.85))
panel_go_legend_below <- panel_go +
  theme(legend.position = "bottom", legend.location = "plot", legend.justification = "center",
        legend.direction = "horizontal", legend.box = "horizontal", legend.box.just = "bottom",
        legend.title.position = "top", legend.key.width = unit(4, "mm"))
panel_go_legend_right <- panel_go +
  theme(legend.position = "right", legend.direction = "vertical", legend.box = "vertical", legend.box.just = "left",
        legend.key.height = unit(3.5, "mm"), legend.key.width = unit(2.5, "mm"))

## ---- C: % of proteins per COG category; bar = range of the other Porites

cog <- read_fc_table(file.path(fc_dir, "cogs", "COGS.all.results.csv")) |>
  select(id, all_of(porites)) |>
  pivot_longer(-id, names_to = "genome", values_to = "n") |>
  group_by(genome) |>
  mutate(pct = 100 * n / sum(n)) |>
  ungroup() |>
  mutate(label = str_replace(id, "^\\((\\w)\\) ", "\\1  "),
         is_new = genome == new_genome)

# `wrap` = label width in characters
cog_panel <- function(wrap) {
  d <- cog |>
    mutate(category = str_wrap(label, wrap),
           category = fct_rev(factor(category, levels = sort(unique(category)))))
  other_range <- d |>
    filter(!is_new) |>
    group_by(category) |>
    summarise(low = min(pct), high = max(pct))
  p <- ggplot(d, aes(x = pct, y = category)) +
    geom_segment(data = other_range, aes(x = low, xend = high, y = category, yend = category),
                 inherit.aes = FALSE, colour = grid_col, linewidth = 1.8, lineend = "round") +
    geom_point(data = filter(d, !is_new), colour = col_other, size = 1) +
    geom_point(data = filter(d, is_new), colour = col_new, size = 1.8) +
    scale_x_continuous(breaks = c(0, 10, 20)) +
    labs(x = "Proteins (%)", y = NULL) +
    theme_fig(text_pt) +
    theme(axis.text.y = element_text(size = text_pt - 1.5, lineheight = 0.8),
          panel.grid.major.y = element_blank())
  wrap_elements(full = p)
}

## ---- D: assembly and annotation table, one row per genome

column_names <- c("Assembly size (Mb)"           = "Assembly\n(Mb)",
                  "Scaffold N50 (Mb)"            = "N50\n(Mb)",
                  "Protein-coding genes"         = "Genes",
                  "Proteins with an ortholog"    = "Proteins\nw/ ortholog",
                  "Proteins without an ortholog" = "Proteins\nw/o ortholog")

stats <- read_tsv(stats_file, show_col_types = FALSE) |>
  filter(Metric %in% names(column_names))
cells  <- t(as.matrix(stats[, porites]))
digits <- ifelse(stats$Metric == "Scaffold N50 (Mb)", 1, 0)
cells[] <- mapply(function(value, d) formatC(value, format = "f", digits = d, big.mark = ","),
                  cells, rep(digits, each = nrow(cells)))
colnames(cells) <- column_names[stats$Metric]
cells <- cells[, column_names]
rownames(cells) <- vapply(genome_lab[porites], plotmath_label, "")

table_theme <- ttheme_minimal(
  base_size = text_pt, base_family = fig_font,
  core    = list(fg_params = list(hjust = 1, x = 0.9, col = ink),
                 bg_params = list(fill = c("white", band), col = NA)),
  colhead = list(fg_params = list(hjust = 1, x = 0.9, col = ink_muted, fontface = "plain", lineheight = 0.9)),
  rowhead = list(fg_params = list(parse = TRUE, hjust = 0, x = 0.05, col = ink, fontface = "plain")),
  padding = unit(c(1.6, 1.8), "mm"))
stats_table <- tableGrob(cells, theme = table_theme)

# first data row (the new genome) in its colour
first_row <- which(stats_table$layout$t == 2 & stats_table$layout$name %in% c("core-fg", "rowhead-fg"))
for (i in first_row) stats_table$grobs[[i]]$gp$col <- col_new
panel_table <- wrap_elements(full = stats_table)

## ---- figure; row heights in inches follow from the content

height_top    <- 2.8
height_go     <- go$n_rows_B * 0.16 + 0.9
height_legend <- 0.5
height_table  <- 1.6
height_cog    <- function(row_height) n_distinct(cog$label) * row_height + 0.5

text_theme <- theme(text = element_text(size = text_pt),
                    legend.text = element_text(size = text_pt - 1),
                    plot.tag = element_text(size = text_pt + 3, face = "bold"))

# panels stacked at fixed heights, with empty space below up to `total`
stack_panels <- function(plots, heights, total) {
  if (total > sum(heights) + 0.05) {
    plots   <- c(plots, list(plot_spacer()))
    heights <- c(heights, total - sum(heights))
  }
  wrap_plots(plots, ncol = 1, heights = heights)
}

save_composite <- function(prefix, left, right, widths, height_bottom) {
  fig_height <- height_top + height_bottom + 0.2
  stopifnot(fig_height <= 10)
  bottom_row <- (left | right) + plot_layout(widths = widths)
  fig <- (panel_orthology / bottom_row) +
    plot_layout(heights = c(height_top, height_bottom)) +
    plot_annotation(tag_levels = "A") &
    text_theme
  save_fig(fig, prefix, width = page_width, height = fig_height)
}

# without the table
height_bottom <- max(height_go, height_cog(0.21))
save_composite(prefix,
               left   = stack_panels(list(panel_go_legend_right), height_go, height_bottom),
               right  = stack_panels(list(cog_panel(30)), height_cog(0.21), height_bottom),
               widths = c(0.5, 1),
               height_bottom)

# with the table
height_bottom <- max(height_go + height_legend, height_cog(0.17) + height_table)
save_composite(prefix_table,
               left   = stack_panels(list(panel_go_legend_below), height_go + height_legend, height_bottom),
               right  = stack_panels(list(cog_panel(46), panel_table), c(height_cog(0.17), height_table),
                                     height_bottom),
               widths = c(0.45, 1),
               height_bottom)
