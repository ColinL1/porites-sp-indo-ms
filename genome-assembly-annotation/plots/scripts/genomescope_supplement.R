#!/usr/bin/env Rscript
# A GenomeScope2 plot without its title area, as a figure.
# usage: genomescope_supplement.R <GenomeScope plot.png> <out prefix> <width in inches>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
plot_file <- args[1]
prefix    <- args[2]
width     <- as.numeric(args[3])

title_height <- 330   # pixels

pixels <- png::readPNG(plot_file)
pixels <- pixels[(title_height + 1):dim(pixels)[1], , , drop = FALSE]
aspect <- dim(pixels)[1] / dim(pixels)[2]

fig <- ggplot() +
  annotation_raster(pixels, 0, 1, 0, aspect, interpolate = TRUE) +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, aspect), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))
save_fig(fig, prefix, width, width * aspect)
cat(sprintf("%s %.2f x %.2f in\n", prefix, width, width * aspect))
