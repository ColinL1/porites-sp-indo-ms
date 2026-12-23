#!/usr/bin/env Rscript
# Tables of the assembly and annotation statistics of the Porites genomes: raw values (.tsv), Markdown with the genomes
# as columns (_table.md) or as rows (_table_transposed.md), and the titles and footnotes of the two Markdown tables.
# usage: genome_stats.R <funannotate_compare dir> <out prefix>
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- figure_args("results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare",
                    prefix = "plots/genome_stats/genome_stats")
compare_dir <- args[1]
prefix      <- args[2]

# rows of the table: funannotate's name (or the two counted below), label, factor, digits, section
metrics <- tribble(
  ~id,                          ~label,                          ~scale, ~digits, ~section,
  "Assembly Size",              "Assembly size (Mb)",            1e-6,   0,       "Assembly",
  "Scaffold N50",               "Scaffold N50 (Mb)",             1e-6,   1,       "Assembly",
  "Largest Scaffold",           "Largest scaffold (Mb)",         1e-6,   1,       "Assembly",
  "Num Scaffolds",              "Scaffolds",                     1,      0,       "Assembly",
  "Percent GC",                 "GC (%)",                        1,      1,       "Assembly",
  "pc_genes",                   "Protein-coding genes",          1,      0,       "Gene annotation",
  "Num Proteins",               "Proteins (incl. isoforms)",     1,      0,       "Gene annotation",
  "Prots atleast 1 ortholog",   "Proteins with an ortholog",     1,      0,       "Gene annotation",
  "no_ortholog",                "Proteins without an ortholog",  1,      0,       "Gene annotation"
)

# columns of the transposed table
transposed_metrics <- c("Assembly size (Mb)"           = "Assembly (Mb)",
                        "Scaffold N50 (Mb)"            = "N50 (Mb)",
                        "Protein-coding genes"         = "Genes",
                        "Proteins with an ortholog"    = "Proteins w/ ortholog",
                        "Proteins without an ortholog" = "Proteins w/o ortholog")

## ---- proteins without an ortholog: proteins in ProteinOrtho rows with a single genome

count_proteins <- function(x) ifelse(x == "*", 0, str_count(x, ",") + 1)
no_ortholog <- read_tsv(file.path(compare_dir, "protortho", "funannotate.poff.tsv"),
                        col_types = cols(.default = "c")) |>
  rename_with(~ str_remove(.x, "\\.faa$")) |>
  filter(`# Species` == "1") |>
  select(-(1:3)) |>
  summarise(across(everything(), ~ as.character(sum(count_proteins(.x))))) |>
  mutate(id = "no_ortholog", .before = 1)

## ---- protein-coding genes: gene IDs in the annotation table of each genome

count_genes <- function(genome) {
  annotations <- file.path(compare_dir, "annotations", paste0(genome, ".all.annotations.tsv"))
  gene_ids <- read_tsv(annotations, col_types = cols(.default = "c"), col_select = 1)[[1]]
  as.character(n_distinct(gene_ids))
}
coding_genes <- vapply(names(no_ortholog)[-1], count_genes, "")

## ---- all statistics

stats <- read_fc_table(file.path(compare_dir, "stats", "genome.stats.summary.csv")) |>
  bind_rows(no_ortholog, as_tibble(as.list(c(id = "pc_genes", coding_genes)))) |>
  filter(id %in% metrics$id) |>
  pivot_longer(-id, names_to = "genome", values_to = "raw") |>
  filter(genome %in% porites) |>
  left_join(metrics, by = "id") |>
  mutate(value = as.numeric(str_remove_all(raw, "[^0-9.]")) * scale,
         genome = factor(genome, levels = porites),
         label = factor(label, levels = metrics$label)) |>
  arrange(label, genome)

stats |>
  select(Metric = label, genome, value) |>
  mutate(value = round(value, 6)) |>
  pivot_wider(names_from = genome, values_from = value) |>
  write_tsv(paste0(prefix, "_table.tsv"))

## ---- Markdown tables

md_row       <- function(cells) paste("|", paste(cells, collapse = " | "), "|")
md_alignment <- function(n_values) md_row(c("---", rep("---:", n_values)))
format_value <- function(value, digits) formatC(value, format = "f", digits = digits, big.mark = ",")

stats <- mutate(stats, text = mapply(format_value, value, digits))

# genomes as columns, one bold row per section
by_metric <- stats |>
  select(section, Metric = label, genome, text) |>
  pivot_wider(names_from = genome, values_from = text)
section_rows <- function(name) {
  rows <- by_metric |>
    filter(section == name) |>
    mutate(Metric = paste0("&nbsp;&nbsp;", Metric)) |>
    select(-section)
  c(md_row(c(paste0("**", name, "**"), rep("", length(porites)))), apply(rows, 1, md_row))
}
writeLines(c(md_row(c("Metric", md_label(genome_lab[porites]))),
             md_alignment(length(porites)),
             unlist(lapply(unique(metrics$section), section_rows))),
           paste0(prefix, "_table.md"))

# genomes as rows
by_genome <- stats |>
  filter(label %in% names(transposed_metrics)) |>
  mutate(column = factor(transposed_metrics[as.character(label)], levels = transposed_metrics)) |>
  select(genome, column, text) |>
  arrange(column) |>
  pivot_wider(names_from = column, values_from = text) |>
  arrange(genome) |>
  mutate(genome = md_label(genome_lab[as.character(genome)]))
writeLines(c(md_row(c("Genome", transposed_metrics)),
             md_alignment(length(transposed_metrics)),
             apply(by_genome, 1, md_row)),
           paste0(prefix, "_table_transposed.md"))

## ---- titles and footnotes

table_name      <- basename(paste0(prefix, "_table"))
transposed_name <- paste0(table_name, "_transposed")

title <- md_label(paste("Assembly and annotation statistics of", new_genome_label, "and four other Porites genomes"))
source_note <- md_label(paste("Statistics from funannotate compare. Gene models are those of each source",
                              "annotation (see Methods)."))
ortholog_note <- md_label(paste("Proteins with / without an ortholog: ProteinOrtho (funannotate compare) across",
                                "the five Porites genomes and A. millepora; together they make up the protein total",
                                "(incl. isoforms)."))

tibble(table = c(table_name, transposed_name), title = title) |>
  write_tsv(file.path(dirname(prefix), "titles.tsv"))
tibble(table = rep(c(table_name, transposed_name), each = 2),
       note = c(source_note, ortholog_note, paste(source_note, "N50: scaffold N50."), ortholog_note)) |>
  write_tsv(file.path(dirname(prefix), "notes.tsv"))
