#!/usr/bin/env Rscript
# Manuscript table S3, as TSV: D-statistic, f4-ratio (Dsuite) and HyDe test per outgroup.
# usage: tests_table.R <results dir> <out dir>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))

args    <- commandArgs(trailingOnly = TRUE)
results <- args[1]
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

decimals <- function(x, digits) formatC(x, format = "f", digits = digits)
p_value  <- function(p) ifelse(p < 0.001, "< 0.001", decimals(p, 3))

read_dsuite <- function(outgroup) {
  read_tsv(file.path(results, "05_d_statistics", outgroup, "SETS_BBAA.txt"), show_col_types = FALSE) |>
    transmute(Outgroup   = sample_lab_short[[outgroup]],
              P2         = sample_lab_short[P2],
              D          = decimals(Dstatistic, 3),
              `D Z`      = decimals(`Z-score`, 2),
              `D p`      = p_value(`p-value`),
              `f4-ratio` = decimals(`f4-ratio`, 4))
}

hyde <- read_tsv(file.path(results, "08_hyde/hyde_summary.tsv"), show_col_types = FALSE) |>
  transmute(Outgroup = paste("P.", outgroup),
            `HyDe Z` = decimals(Zscore, 1),
            `HyDe p` = p_value(Pvalue),
            `HyDe γ` = decimals(Gamma, 3))

bind_rows(lapply(outgroups, read_dsuite)) |>
  left_join(hyde, by = "Outgroup") |>
  write_tsv(file.path(out_dir, "Table_S3_hybridisation_tests.tsv"))
