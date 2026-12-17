# assembly_composite.R: genome assembly figures, two panels side by side, both the same height. Three layouts:
#   photo    composite_1a: A photograph of the sequenced colony (square crop around the colony), B BlobToolKit
#            snail plot of the release (viewer, large fonts)
#   network  composite_1b: A snail plot, B NeighborNet of POFAD distances (Hellberg et al. 2016 nuclear loci and
#            the new assembly; the ggplot of hellberg_analysis/plots/scripts/pofad_network.R)
#   kmer     composite_1c: A GenomeScope2 k-mer spectrum, B snail plot. A is GenomeScope's transformed linear plot
#            (coverage x frequency) drawn on a taller device so that A matches B's height, its title area cropped;
#            with <plot>.title.txt instead of "none", its statistics lines (len, uniq, aa, ab, kcov, err, dup, k, p)
#            are set above the plot in the figure font, centred on the plot frame as GenomeScope places them.
# The figure is 7.49 in wide; the widths are solved so that A and B are equally tall.
# usage: Rscript assembly_composite.R photo   photo.jpeg snail.png out_prefix
#        Rscript assembly_composite.R network snail.png network.rds out_prefix
#        Rscript assembly_composite.R kmer    genomescope_plot.png genomescope_plot.title.txt|none snail.png out_prefix
# env: conda env r_env_DESeq2
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))))
source(file.path(here, "setup.R"))
mode <- args[1]; args <- args[-1]
fig_w <- 7.49; gap <- 0.25                   # in: figure width, room for tags and margins
tag_theme <- theme(plot.tag = element_text(family = fig_font, face = "bold", size = 11, colour = ink),
                   plot.tag.position = "topleft", plot.margin = margin(2, 4, 2, 2))
# an image as a panel, at its own proportions; `pad` (fraction of the panel) of white around it
raster_panel <- function(img, tag, pad = 0) {
  ggplot() + annotation_raster(img, pad, 1 - pad, pad, 1 - pad, interpolate = TRUE) +
    coord_fixed(ratio = dim(img)[1] / dim(img)[2], xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() + labs(tag = tag) + tag_theme
}

if (mode == "photo") {
  photo_jpg <- args[1]; snail_png <- args[2]; out <- args[3]
  side <- (fig_w - gap) / 2                  # both square
  # square crop around the colony (px of the 4000 x 3000 photo; leaves out the camera's date stamp), scaled to
  # 450 dpi at the panel's size (the full resolution is too large for the PDF conversion)
  ph <- magick::image_read(photo_jpg) |> magick::image_crop("2600x2600+933+0") |>
    magick::image_scale(as.character(round(side * 450)))
  ph <- as.raster(ph)
  fig <- raster_panel(ph, "A", pad = 0.025) + raster_panel(png::readPNG(snail_png), "B")
  save_fig(fig, out, fig_w, side + gap)
  cat(sprintf("composite_1 (photo) %.2f x %.2f in (panels %.2f in square)\n", fig_w, side + gap, side))
  quit(save = "no")
}
if (mode == "network") {
  snail_png <- args[1]; net_rds <- args[2]; out <- args[3]
  net <- readRDS(net_rds); asp <- attr(net, "aspect")
  # snail (square) width b, network width n: b + n = fig_w - gap, b = n * asp
  n_w <- (fig_w - gap) / (1 + asp); b_w <- fig_w - gap - n_w
  fig <- raster_panel(png::readPNG(snail_png), "A") + (net + labs(tag = "B") + tag_theme) +
    plot_layout(widths = c(b_w, n_w))
  save_fig(fig, out, fig_w, b_w + gap)
  cat(sprintf("composite_1 (network) %.2f x %.2f in (snail %.2f in, network %.2f in wide)\n", fig_w, b_w + gap, b_w, n_w))
  quit(save = "no")
}
stopifnot(mode == "kmer")
gs_png <- args[1]; gs_title <- args[2]; snail_png <- args[3]; out <- args[4]

no_header <- gs_title == "none"             # plot alone, without the statistics lines
gs_crop_top <- 330                           # px: GenomeScope's title area (the frame starts below it)
hdr_pt <- 8                                  # pt: statistics lines
hdr_lines <- if (no_header) character(0) else trimws(readLines(gs_title))
hdr_in <- if (no_header) 0 else (length(hdr_lines) * 1.25 + 0.4) * hdr_pt / 72   # in: header block above the plot

gs <- png::readPNG(gs_png)
gs <- gs[(gs_crop_top + 1):dim(gs)[1], , , drop = FALSE]
r <- dim(gs)[1] / dim(gs)[2]                 # height / width of the cropped plot
# plot frame (columns of the box drawn by GenomeScope) to centre the header on it, as GenomeScope does
dark <- which(colMeans(gs[, , 1] < 0.5) > 0.5)
frame_mid <- (min(dark) + max(dark)) / 2 / dim(gs)[2]

# A width a_w, B width b_w: a_w + b_w = fig_w - gap and a_w * r + hdr_in = b_w
b_w <- ((fig_w - gap) * r + hdr_in) / (1 + r)
a_w <- fig_w - gap - b_w
hdr_u <- hdr_in / a_w                         # header height in A's data units (x spans 0 to 1)

pa <- ggplot() + annotation_raster(gs, 0, 1, 0, r, interpolate = TRUE)
if (!no_header)
  pa <- pa + annotate("text", x = frame_mid, y = r + hdr_u / 2, label = paste(hdr_lines, collapse = "\n"),
                      family = fig_font, size = hdr_pt / .pt, lineheight = 1.05, colour = ink)
pa <- pa +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, r + hdr_u), expand = FALSE) +
  theme_void() + labs(tag = "A") + tag_theme
pb <- raster_panel(png::readPNG(snail_png), "B")

fig <- pa + pb + plot_layout(widths = c(a_w, b_w))
fig_h <- b_w + gap
save_fig(fig, out, fig_w, fig_h)
cat(sprintf("composite_1 %.2f x %.2f in (A %.2f in wide, plot %.2f + header %.2f in tall; B %.2f in)\n",
            fig_w, fig_h, a_w, a_w * r, hdr_in, b_w))
