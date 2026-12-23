#!/usr/bin/env Rscript
# Two assembly panels side by side at equal height: colony photo, k-mer spectrum or POFAD network with the snail plot.
# usage: genome_assembly.R photo   <photo.jpg> <snail.png> <out prefix>
#        genome_assembly.R network <snail.png> <network.rds> <out prefix>
#        genome_assembly.R kmer    <genomescope plot.png> <plot.title.txt | none> <snail.png> <out prefix>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "setup.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
args <- args[-1]

fig_width <- 7.49   # inches
gap       <- 0.25   # inches: panel letters and margins
panels_w  <- fig_width - gap

tag_theme <- theme(plot.tag = element_text(family = fig_font, face = "bold", size = 11, colour = ink),
                   plot.tag.position = "topleft",
                   plot.margin = margin(2, 4, 2, 2))

## ---- panels

# image at its own proportions; `pad` = white border as a fraction of the panel
raster_panel <- function(img, tag, pad = 0) {
  ggplot() +
    annotation_raster(img, pad, 1 - pad, pad, 1 - pad, interpolate = TRUE) +
    coord_fixed(ratio = dim(img)[1] / dim(img)[2], xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    labs(tag = tag) +
    tag_theme
}

# square crop around the colony, scaled to 450 dpi; the black point at 30 of 255 removes the haze
photo_panel <- function(file, side, tag) {
  photo <- magick::image_read(file) |>
    magick::image_crop("2600x2600+933+0") |>
    magick::image_scale(as.character(round(side * 450))) |>
    magick::image_level(black_point = 100 * 30 / 255)
  raster_panel(as.raster(photo), tag, pad = 0.025)
}

# GenomeScope plot without its title area
read_genomescope <- function(file, title_px = 330) {
  img <- png::readPNG(file)
  img[(title_px + 1):dim(img)[1], , , drop = FALSE]
}

# GenomeScope plot with its statistics lines above it, centred on the plot frame
kmer_panel <- function(img, header, header_h, text_pt, tag) {
  ratio <- dim(img)[1] / dim(img)[2]
  p <- ggplot() + annotation_raster(img, 0, 1, 0, ratio, interpolate = TRUE)
  if (length(header)) {
    dark_columns <- which(colMeans(img[, , 1] < 0.5) > 0.5)
    frame_mid <- (min(dark_columns) + max(dark_columns)) / 2 / dim(img)[2]
    p <- p + annotate("text", x = frame_mid, y = ratio + header_h / 2, label = paste(header, collapse = "\n"),
                      family = fig_font, size = text_pt / .pt, lineheight = 1.05, colour = ink)
  }
  p +
    coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, ratio + header_h), expand = FALSE) +
    theme_void() +
    labs(tag = tag) +
    tag_theme
}

## ---- figure; the panel widths follow from the equal heights

if (mode == "photo") {
  out  <- args[3]
  side <- panels_w / 2
  fig  <- photo_panel(args[1], side, "A") + raster_panel(png::readPNG(args[2]), "B")
  fig_height <- side + gap

} else if (mode == "network") {
  out     <- args[3]
  network <- readRDS(args[2])
  network_w <- panels_w / (1 + attr(network, "aspect"))
  snail_w   <- panels_w - network_w
  fig <- raster_panel(png::readPNG(args[1]), "A") + (network + labs(tag = "B") + tag_theme) +
    plot_layout(widths = c(snail_w, network_w))
  fig_height <- snail_w + gap

} else if (mode == "kmer") {
  out     <- args[4]
  text_pt <- 8
  img     <- read_genomescope(args[1])
  header  <- if (args[2] == "none") character(0) else trimws(readLines(args[2]))
  header_in <- if (length(header)) (length(header) * 1.25 + 0.4) * text_pt / 72 else 0
  ratio   <- dim(img)[1] / dim(img)[2]
  snail_w <- (panels_w * ratio + header_in) / (1 + ratio)
  kmer_w  <- panels_w - snail_w
  fig <- kmer_panel(img, header, header_in / kmer_w, text_pt, "A") + raster_panel(png::readPNG(args[3]), "B") +
    plot_layout(widths = c(kmer_w, snail_w))
  fig_height <- snail_w + gap

} else {
  stop("unknown layout: ", mode)
}

save_fig(fig, out, fig_width, fig_height)
cat(sprintf("%s: %.2f x %.2f in\n", out, fig_width, fig_height))
