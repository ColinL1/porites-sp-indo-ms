#!/usr/bin/env Rscript
# Species tree figure: panel A over panel B, or over B and C side by side, each at its own size.
# usage: species_tree.R <out prefix> <A .rds> <B .rds> [C .rds]
#        .rds: list(plot, width, height) in inches, optionally header (text) and header_x (inches)
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "setup.R"))
suppressPackageStartupMessages(library(cowplot))

args <- commandArgs(trailingOnly = TRUE)
prefix <- args[1]
panels <- lapply(args[-1], readRDS)
names(panels) <- LETTERS[seq_along(panels)]

## ---- page size in inches

page_width  <- 7.5
page_height <- 10
row_gap     <- 0.15

top    <- panels$A
bottom <- panels[-1]
bottom_widths  <- vapply(bottom, function(panel) panel$width, 0)
bottom_heights <- vapply(bottom, function(panel) panel$height, 0)

# space for the panel letters, less when a row would exceed the page
gutter <- min(0.2, page_width - top$width, (page_width - sum(bottom_widths)) / length(bottom))
fig_width  <- max(gutter + top$width, sum(gutter + bottom_widths))
fig_height <- top$height + row_gap + max(bottom_heights)
stopifnot(fig_width <= page_width, fig_height <= page_height)

## ---- figure

# add a panel with its letter and header; x = left edge, y_top = top edge, in inches from the bottom left
place <- function(fig, panel, letter, x, y_top) {
  fig <- fig +
    draw_plot(panel$plot, x = (x + gutter) / fig_width, y = (y_top - panel$height) / fig_height,
              width = panel$width / fig_width, height = panel$height / fig_height) +
    draw_label(letter, x = (x + 0.02) / fig_width, y = (y_top - 0.04) / fig_height, hjust = 0, vjust = 1,
               fontface = "bold", size = 10, colour = ink)
  if (is.null(panel$header)) return(fig)
  fig +
    draw_label(panel$header, x = (x + gutter + panel$header_x) / fig_width, y = (y_top - 0.14) / fig_height,
               hjust = 0, vjust = 1, fontfamily = fig_font, fontface = "bold", size = tip_pt, colour = ink)
}

fig <- place(ggdraw(), top, "A", 0, fig_height)
x <- 0
for (letter in names(bottom)) {
  fig <- place(fig, bottom[[letter]], letter, x, max(bottom_heights))
  x <- x + gutter + bottom[[letter]]$width
}
fig <- fig + theme(plot.background = element_rect(fill = "white", colour = NA))

save_fig(fig, prefix, fig_width, fig_height)
cat(sprintf("%s: %.2f x %.2f in\n", prefix, fig_width, fig_height))
