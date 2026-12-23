#!/usr/bin/env Rscript
# Manuscript tables with their captions in Word, one file per table.
# usage: tables_docx.R <out dir> <table.tsv> ...
# env: porites-sp-indo-ms
suppressPackageStartupMessages({
  library(flextable)
  library(officer)
  library(stringr)
})

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

captions <- list(   # title and text; *...* in italics
  Table_1_assembly = c(
    "Table 1. Assembly statistics of the *P.* sp. Indonesia genome.",
    "Chromosome-scale scaffolds: scaffolds placed by RagTag on the *P. lobata* chromosomes (total length and",
    "percentage of the assembly in parentheses). Soft-masked: RepeatMasker. QV: Merqury consensus quality value.",
    "BUSCO against anthozoa_odb12; single-copy and duplicated are subsets of complete."),
  Table_2_annotation = c(
    "Table 2. Gene annotation of the *P.* sp. Indonesia genome.",
    "The percentages in the transcript section are relative to the 39,847 mRNAs. All other percentages are relative to",
    "the 36,868 protein-coding genes. High-confidence genes are supported by RNA-seq or protein evidence, or have an",
    "InterPro, Pfam or eggNOG hit. A gene counts as functionally annotated if any of its isoforms is."),
  Table_S1_assemblers = c(
    "Table S1. Assemblers tested on the ONT reads of *Porites* sp. Indonesia.",
    "Contigs of each assembler before polishing and filtering. BUSCO: C complete (S single-copy, D duplicated),",
    "F fragmented, M missing (n = 3,649). NECAT: assembly failed. Canu was selected for the further steps."),
  Table_S2_repeats = c(
    "Table S2. Repeat content of the *P.* sp. Indonesia genome.",
    "RepeatMasker annotation of the final assembly."),
  Table_S3_hybridisation_tests = c(
    paste("Table S3. D-statistics and HyDe tests between *Porites* sp. Indonesia and the candidate parents *P. lobata*",
          "and *P. harrisoni*, per outgroup."),
    "D-statistics and f4-ratios were computed with Dsuite for *P. lobata* and *P. harrisoni* (P1, P2) and *P.* sp.",
    "Indonesia (P3), with the outgroup given in each row. P2 is the species sharing more derived alleles with P3.",
    "Z-scores and p-values for D were obtained by block jackknife, and |Z| \u2265 3 was considered significant. HyDe",
    "tested *P.* sp. Indonesia as a hybrid of *P. lobata* and *P. harrisoni*; \u03b3 is the *P. lobata* contribution",
    "estimated under this model and is not interpretable when the test is not significant. The first four outgroups",
    "fall outside the smallest clade containing the three ingroup taxa in both species trees; *P. cylindrica* and",
    "*P. australiensis* do so only in the concatenated tree.")
)

font_name  <- "Times New Roman"
font_size  <- 10
page_width <- 8.27 - 2   # A4 with margins of 1 inch
wide_table_size   <- 9   # tables with fixed column widths
wide_table_widths <- list(Table_S1_assemblers = c(0.78, 0.82, 1.18, 0.6, 0.53, 0.6, rep(0.35, 5)))   # inches
thick <- fp_border(color = "black", width = 1.5)
thin  <- fp_border(color = "black", width = 0.5)

# text with *...* in italics
text_runs <- function(text, bold) {
  parts  <- str_split_1(text, fixed("*"))
  italic <- seq_along(parts) %% 2 == 0
  unname(Map(function(part, is_italic) {
    ftext(part, fp_text(font.family = font_name, font.size = 11, bold = bold, italic = is_italic))
  }, parts, italic))
}
caption_paragraph <- function(caption) {
  text <- paste(c("", caption[-1]), collapse = " ")
  runs <- c(text_runs(caption[1], bold = TRUE), text_runs(text, bold = FALSE))
  do.call(fpar, c(runs, list(fp_p = fp_par(keep_with_next = TRUE, padding.bottom = 3))))
}

word_table <- function(d, widths = NULL) {
  first    <- d[[1]]
  indent   <- nchar(str_extract(first, "^ *")) / 2
  sections <- which(indent == 0 & rowSums(d[-1] != "") == 0)
  text_columns <- intersect(names(d), c(names(d)[1], "Version", "Settings"))
  d[[1]] <- str_trim(first)

  ft <- flextable(d)
  if (any(str_detect(names(d), ": "))) ft <- separate_header(ft, split = ": ")   # "group: column"
  ft <- ft |>
    font(fontname = font_name, part = "all") |>
    fontsize(size = font_size, part = "all") |>
    bold(part = "header") |>
    align(align = "center", part = "all") |>
    align(j = text_columns, align = "left", part = "body") |>
    valign(valign = "center", part = "all") |>
    padding(padding = 3, part = "all") |>
    border_remove() |>
    hline(border = thin, part = "body") |>
    hline_top(border = thick, part = "header") |>
    hline_bottom(border = thin, part = "header") |>
    hline_bottom(border = thick, part = "body")
  for (level in setdiff(unique(indent), 0)) {
    ft <- padding(ft, i = which(indent == level), j = 1, padding.left = 3 + 12 * level)
  }
  if (length(sections) > 0) ft <- bold(ft, i = sections)
  for (j in seq_along(d)) {
    species <- which(str_detect(d[[j]], "^P\\. [a-z]+$"))
    if (length(species) > 0) ft <- italic(ft, i = species, j = j)
  }
  if (is.null(widths)) return(fit_to_width(autofit(ft), max_width = page_width))
  ft |>
    fontsize(size = wide_table_size, part = "all") |>
    width(width = widths) |>
    set_table_properties(layout = "fixed")
}

a4_page <- prop_section(
  page_size    = page_size(width = 8.27, height = 11.69, orient = "portrait"),
  page_margins = page_mar(top = 1, bottom = 1, left = 1, right = 1))

for (file in args[-1]) {
  name <- tools::file_path_sans_ext(basename(file))
  if (!name %in% names(captions)) stop("no caption for ", name)
  d <- read.delim(file, colClasses = "character", check.names = FALSE, na.strings = NULL, quote = "",
                  encoding = "UTF-8")
  read_docx() |>
    body_add_fpar(caption_paragraph(captions[[name]])) |>
    body_add_flextable(word_table(d, wide_table_widths[[name]]), align = "left") |>
    body_set_default_section(a4_page) |>
    print(target = file.path(out_dir, paste0(name, ".docx")))
}
