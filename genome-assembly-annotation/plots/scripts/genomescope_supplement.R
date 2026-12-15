# genomescope_supplement.R: GenomeScope2's own plot as a standalone figure, title area cropped (as in composite_1c).
# usage: Rscript genomescope_supplement.R genomescope_plot.png out_prefix width_in
# env: conda env r_env_DESeq2
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))))
source(file.path(here, "..", "..", "..", "shared", "scripts", "setup.R"))
gs <- png::readPNG(args[1]); out <- args[2]; w <- as.numeric(args[3])
gs_crop_top <- 330                           # px: GenomeScope's title area, as in shared/scripts/assembly_composite.R
gs <- gs[(gs_crop_top + 1):dim(gs)[1], , , drop = FALSE]
r <- dim(gs)[1] / dim(gs)[2]
fig <- ggplot() + annotation_raster(gs, 0, 1, 0, r, interpolate = TRUE) +
  coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, r), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
save_fig(fig, out, w, w * r)
cat(sprintf("%s %.2f x %.2f in\n", out, w, w * r))
