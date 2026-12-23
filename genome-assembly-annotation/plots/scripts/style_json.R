#!/usr/bin/env Rscript
# Names, colours and font of setup.R as JSON, for the Python figure scripts (fig_style.py).
# usage: style_json.R <out.json>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
out_file <- args[1]

colours <- list(
  new        = col_new,
  other      = col_other,
  ink        = ink,
  ink_muted  = ink_muted,
  grid       = grid_col,
  band       = band,
  seq_ramp   = seq_ramp,
  mito       = as.list(col_mito),
  genome_rna = as.list(col_genome_rna),
  `repeat`   = as.list(col_repeat),
  gc         = col_gc,
  link       = as.list(col_link)
)
style <- list(
  new_genome_label = new_genome_label,
  italic_terms     = italic_terms,
  font             = list(family = fig_font, files = lapply(fig_font_files, normalizePath)),
  col              = colours
)
jsonlite::write_json(style, out_file, auto_unbox = TRUE, pretty = TRUE)
