#!/usr/bin/env Rscript
# ADMIXTURE and mitogenome figure: A ADMIXTURE (K = 2 to 5), B mitogenome tree.
# usage: admixture_mitogenome.R <out prefix> <pca_admixture .panels.rds> <mitogenome .rds>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "..", "..", "introgression", "plots", "scripts", "setup_introgression.R"))

args <- commandArgs(trailingOnly = TRUE)
prefix    <- args[1]
admixture <- readRDS(args[2])$admixture
mito_tree <- readRDS(args[3])

text_pt <- 7
text_theme <- theme(text = element_text(size = text_pt),
                    axis.text = element_text(size = text_pt - 1),
                    strip.text = element_text(size = text_pt),
                    plot.tag = element_text(size = text_pt + 3, face = "bold"))

fig <- (admixture | mito_tree) +
  plot_layout(widths = unit(c(2.2, 3.45), "in")) +
  plot_annotation(tag_levels = "A") &
  text_theme
save_fig(fig, prefix, width = 7.5, height = 2.4)
