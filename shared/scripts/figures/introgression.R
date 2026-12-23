#!/usr/bin/env Rscript
# Introgression figure: A ancestry painting, B Twisst weight difference along the genome, C mean topology weights.
# usage: introgression.R <out prefix> <ancestry .rds> <twisst .panels.rds>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "..", "..", "introgression", "plots", "scripts", "setup_introgression.R"))

args <- commandArgs(trailingOnly = TRUE)
prefix   <- args[1]
ancestry <- readRDS(args[2])
twisst   <- readRDS(args[3])

page_width <- 7.5   # inches
text_pt    <- 7
text_theme <- theme(text = element_text(size = text_pt),
                    axis.text = element_text(size = text_pt - 1),
                    legend.text = element_text(size = text_pt - 0.5),
                    legend.title = element_text(size = text_pt),
                    strip.text = element_text(size = text_pt),
                    plot.tag = element_text(size = text_pt + 3, face = "bold"))

## ---- C: outgroup bars above the robustness grid, topology key below

key_below <- theme(legend.position = "bottom", legend.justification = "center", legend.title.position = "top",
                   legend.key.spacing.x = unit(2.5, "mm"),
                   legend.text = element_text(margin = margin(l = 1.2, unit = "mm")),
                   legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
                   legend.box.spacing = unit(1.5, "mm"))
small_text <- theme(strip.text = element_text(size = text_pt - 0.5),
                    legend.text = element_text(size = text_pt - 0.5))

mean_weights <- (twisst$outgroup_bars / twisst$grid_bars) +
  plot_layout(heights = twisst$bars_heights, guides = "collect") &
  text_theme & key_below & small_text
mean_weights <- wrap_elements(full = mean_weights)

## ---- figure; the height of the lower row follows from the number of bars in C

height_top    <- 1.55
height_bottom <- 3.3 * sum(twisst$bars_heights) / 14.8
fig_height    <- height_top + height_bottom + 0.2
stopifnot(fig_height <= 10)

bottom_row <- (twisst$along_vertical | mean_weights) + plot_layout(widths = c(1, 2))
fig <- (ancestry / bottom_row) +
  plot_layout(heights = c(height_top, height_bottom)) +
  plot_annotation(tag_levels = "A") &
  text_theme &
  theme(plot.margin = margin(5.5, 5.5 + 0.15 * 72, 5.5, 5.5))
save_fig(fig, prefix, width = page_width, height = fig_height)
