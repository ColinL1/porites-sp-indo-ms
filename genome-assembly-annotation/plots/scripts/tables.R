#!/usr/bin/env Rscript
# Manuscript tables of the assembly and annotation, as TSV: assembly statistics (1), gene annotation (2), assemblers
# tested (S1) and repeats (S2). Leading spaces mark subsets of the row above.
# usage: tables.R <release dir> <out dir>
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
})

args    <- commandArgs(trailingOnly = TRUE)
release <- args[1]
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_table <- function(table, name) write_tsv(table, file.path(out_dir, paste0(name, ".tsv")))
annotation_file <- function(suffix) Sys.glob(file.path(release, "annotation", paste0("*", suffix)))[1]

count   <- function(n) formatC(n, format = "d", big.mark = ",")
percent <- function(n, total) sprintf("%s (%.1f%%)", count(n), 100 * n / total)

## ---- release summary

summary_table <- read_tsv(file.path(release, "qc/summary.tsv"), col_types = "ccc")
metric <- function(name) {
  value <- summary_table$value[summary_table$metric == name]
  if (length(value) != 1) stop("not in qc/summary.tsv: ", name)
  value
}
metric_number <- function(name) as.numeric(metric(name))

## ---- Table 1: assembly statistics

busco <- metric("BUSCO anthozoa_odb12 (n=3649)")
busco_percent <- function(category) str_match(busco, paste0(category, ":([0-9.]+)%"))[, 2]

tribble(
  ~Assembly,                      ~Value,
  "  Total length (bp)",          metric("Total length (bp)"),
  "  Scaffolds",                  metric("Scaffolds"),
  "  Scaffold N50 (bp)",          metric("Scaffold N50 (bp)"),
  "  Scaffold L50",               metric("Scaffold L50"),
  "  Largest scaffold (bp)",      metric("Largest scaffold (bp)"),
  "  Chromosome-scale scaffolds", str_replace(metric("Chromosome-scale scaffolds"), "bp, ", "bp; "),
  "  Contigs",                    metric("Contigs"),
  "  Contig N50 (bp)",            metric("Contig N50 (bp)"),
  "  Gaps",                       metric("Gaps"),
  "  GC (%)",                     metric("GC (%)"),
  "  N (%)",                      metric("N (%)"),
  "  Soft-masked (%)",            metric("Soft-masked (%)"),
  "  Consensus QV",               metric("Consensus QV (Merqury)"),
  "BUSCO",                        "",
  "  Complete (%)",               busco_percent("C"),
  "    Single-copy (%)",          busco_percent("S"),
  "    Duplicated (%)",           busco_percent("D"),
  "  Fragmented (%)",             busco_percent("F"),
  "  Missing (%)",                busco_percent("M")
) |>
  write_table("Table_1_assembly")

## ---- Table 2: gene annotation

n_genes <- metric_number("Protein-coding genes")
n_mrnas <- metric_number("mRNAs")
of_genes <- function(name) percent(metric_number(name), n_genes)
of_mrnas <- function(name) percent(metric_number(name), n_mrnas)

# RNA-seq and protein support of the gene models: evidence= in the GFF
gff_genes <- read_tsv(annotation_file(".gff3"), comment = "#", col_names = FALSE,
                      col_types = cols(.default = "c"), progress = FALSE) |>
  filter(X3 == "gene")
evidence <- str_match(gff_genes$X9, "evidence=([a-z]+)")[, 2]
with_support <- function(level) percent(sum(evidence == level, na.rm = TRUE), n_genes)

# functional annotation per gene: at least one isoform has it
filled <- function(x) !is.na(x) & x != ""
genes <- read_tsv(annotation_file(".annotations.txt"), col_types = cols(.default = "c"), progress = FALSE) |>
  filter(Feature == "mRNA") |>
  group_by(GeneID) |>
  summarise(eggnog        = any(filled(EggNog)),
            interpro      = any(filled(InterPro)),
            pfam          = any(filled(PFAM)),
            go            = any(filled(`GO Terms`)),
            product       = any(filled(Product) & Product != "hypothetical protein"),
            transmembrane = any(filled(Membrane)),
            signal        = any(filled(Secreted)),
            merops        = any(filled(Protease)),
            cazyme        = any(filled(CAZyme))) |>
  mutate(annotated = eggnog | interpro | pfam | go)
stopifnot(nrow(genes) == n_genes, sum(!is.na(evidence)) == n_genes)
annotated_with <- function(column) percent(sum(genes[[column]]), n_genes)

tribble(
  ~Feature,                          ~Value,
  "Genes",                           "",
  "  Protein-coding genes",          count(n_genes),
  "    High-confidence",             of_genes("High-confidence protein-coding genes (subset)"),
  "    Full extrinsic support",      with_support("full"),
  "    Partial extrinsic support",   with_support("partial"),
  "    No extrinsic support",        with_support("none"),
  "    With alternative isoforms",   of_genes("Genes with alternative isoforms"),
  "  tRNA genes",                    metric("tRNA genes"),
  "  ncRNA genes",                   metric("ncRNA genes"),
  "  rRNA genes",                    metric("rRNA genes"),
  "Transcripts",                     "",
  "  mRNAs",                         count(n_mrnas),
  "    Complete CDS",                of_mrnas("mRNAs with complete CDS (start and stop codon)"),
  "    Partial CDS",                 of_mrnas("mRNAs with partial CDS (no start, no stop, or neither)"),
  "    With 5' UTR",                 of_mrnas("mRNAs with 5' UTR"),
  "    With 3' UTR",                 of_mrnas("mRNAs with 3' UTR"),
  "    Single-exon",                 of_mrnas("Single-exon mRNAs"),
  "Gene structure",                  "",
  "  Mean gene length (bp)",         count(metric_number("Mean gene length (bp)")),
  "  Mean protein length (aa)",      metric("Mean protein length (aa)"),
  "  Exons per mRNA (mean)",         metric("Exons per mRNA (mean)"),
  "Functional annotation of protein-coding genes", "",
  "  Functionally annotated",        annotated_with("annotated"),
  "    eggNOG",                      annotated_with("eggnog"),
  "    InterPro",                    annotated_with("interpro"),
  "    Pfam",                        annotated_with("pfam"),
  "    GO terms",                    annotated_with("go"),
  "  Named product",                 annotated_with("product"),
  "  Transmembrane domain",          annotated_with("transmembrane"),
  "  Signal peptide",                annotated_with("signal"),
  "  MEROPS peptidase",              annotated_with("merops"),
  "  CAZyme",                        annotated_with("cazyme")
) |>
  write_table("Table_2_annotation")

## ---- Table S1: assemblers tested

read_tsv(file.path(script_dir, "assembler_comparison.tsv"), col_types = cols(.default = "c"), na = character()) |>
  write_table("Table_S1_assemblers")

## ---- Table S2: repeats

repeat_lines <- readLines(file.path(release, "repeats/repeatmasker.tbl"))

# elements, length and share of the genome in the line of one class
repeat_row <- function(class, label = class) {
  line   <- repeat_lines[startsWith(str_trim(repeat_lines), str_trim(label))][1]
  values <- str_match(line, "(\\d+)?\\s+(\\d+) bp\\s*\\(?\\s*([0-9.]+) ?%")
  if (is.na(values[1])) stop("not in repeatmasker.tbl: ", label)
  tibble(Class         = class,
         Elements      = if (is.na(values[2])) "" else count(as.numeric(values[2])),
         `Length (Mb)` = sprintf("%.2f", as.numeric(values[3]) / 1e6),
         `Genome (%)`  = values[4])
}

bind_rows(
  repeat_row("Retroelements"),
  repeat_row("  SINEs"),
  repeat_row("  Penelope"),
  repeat_row("  LINEs"),
  repeat_row("  LTR elements"),
  repeat_row("DNA transposons"),
  repeat_row("  hobo-Activator"),
  repeat_row("  Tc1-IS630-Pogo"),
  repeat_row("  MULE-MuDR"),
  repeat_row("  PiggyBac"),
  repeat_row("  Tourist/Harbinger"),
  repeat_row("Rolling-circles"),
  repeat_row("Unclassified"),
  repeat_row("Satellites"),
  repeat_row("Simple repeats"),
  repeat_row("Low complexity"),
  repeat_row("Total interspersed repeats"),
  repeat_row("Total masked", "bases masked")
) |>
  write_table("Table_S2_repeats")
