# Sample names, colour roles and axis functions of the introgression figures, on top of shared/scripts/setup.R.
# env: porites-sp-indo-ms
intro_dir <- dirname(normalizePath(sys.frame(1)$ofile))
source(file.path(intro_dir, "..", "..", "..", "shared", "scripts", "setup.R"))

## ================================================================ samples (names in references.tsv)

target <- new_genome
p1     <- "Plobata1"     # parent1
p2     <- "Pharrisoni"   # parent2

sample_lab <- c(setNames(new_genome_label, target),
                Plobata1       = "P. lobata (GCA_973946955.1)",
                Plobata2       = "P. lobata (GCA_942486035.1)",
                Pharrisoni     = "P. harrisoni",
                Pcylindrica1   = "P. cylindrica",
                Paustraliensis = "P. australiensis",
                Pdivaricata2   = "P. divaricata",
                Plutea2        = "P. lutea",
                Pevermanni     = "P. evermanni",
                Prus3          = "P. rus")
sample_lab_short <- sub(" \\(GC[AF]_.*\\)$", "", sample_lab)   # without accession

# order in figures
sample_order <- c(target, p1, p2, "Plobata2", "Pcylindrica1", "Paustraliensis", "Pdivaricata2", "Plutea2",
                  "Pevermanni", "Prus3")

# outgroups of D-statistics and Twisst; the last two are outgroups only in the concatenated species tree
outgroups <- c("Plutea2", "Pevermanni", "Prus3", "Pdivaricata2", "Pcylindrica1", "Paustraliensis")

## ================================================================ colours

col_p1   <- col_under   # P. lobata
col_p2   <- col_over    # P. harrisoni
col_both <- col_other   # both parents
col_k    <- c("#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")   # ADMIXTURE components

## ================================================================ functions

# scaffolds of a BED file on one axis, `gap` bp apart: offset = start, mid = position of the label
genome_axis <- function(bed, gap = 3e6) {
  read_tsv(bed, col_names = c("chrom", "start", "end"), show_col_types = FALSE) |>
    mutate(len = end - start,
           offset = cumsum(lag(len + gap, default = 0)),
           mid = offset + len / 2,
           label = str_remove(chrom, "^scaffold_"))
}
scale_x_genome_axis <- function(ax, ...) {
  scale_x_continuous(breaks = ax$mid, labels = ax$label, expand = expansion(mult = 0.005), ...)
}

# bins of a table with columns chrom and bin -> their start and end on that axis
place_bins <- function(d, ax, bin_size) {
  d |>
    inner_join(ax, by = "chrom") |>
    mutate(bin_end = pmin(bin + bin_size, len),
           xmin = offset + bin,
           xmax = offset + bin_end)
}

# sample names -> axis labels with italics
sample_expr <- function(ids, labs = sample_lab) label_expr(labs[ids])
