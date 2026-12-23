#!/usr/bin/env Rscript
# Extrinsic evidence of the gene models, and OMArk completeness and consistency of the proteome, as 100% bars.
# usage: gene_support.R <release.gff3> <OMArk .sum> <out prefix>
#        without arguments: the standard files of the release; runs OMArk (omark_release.sh) when needed
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  annotation <- "../data/results_v1.2/release_curation/Porites_sp_v1.2/annotation/Porites_sp._Indonesia_ID_GA_Por_15"
  args <- figure_args(paste0(annotation, ".gff3"), prefix = "plots/gene_support/gene_support")
  omark_dir  <- "plots/annotation_qc/omark_release"
  omark_file <- file.path(omark_dir, "omark_out/proteins.sum")
  if (!file.exists(omark_file)) {
    status <- system2("bash", c("plots/scripts/omark_release.sh", paste0(annotation, ".proteins.fa"), args[1],
                                "../data/GenomeMaker/config/omamer/Metazoa.h5", omark_dir))
    if (status != 0) stop("omark_release.sh failed")
  }
  args <- c(args[1], omark_file, args[2])
}
gff_file   <- args[1]
omark_file <- args[2]
prefix     <- args[3]

bar_half_height <- 0.34
min_inside      <- 20   # share (%) from which a label fits into its segment
white_text      <- c("full", "partial", "Single", "Duplicated", "Consistent", "Contamination")

## ---- shares

# evidence of the gene models: attribute evidence= of the genes
evidence <- read_tsv(gff_file, comment = "#", col_names = FALSE, col_types = cols(.default = "c"),
                     progress = FALSE) |>
  filter(X3 == "gene", str_detect(X9, "evidence=")) |>
  mutate(category = str_match(X9, "evidence=([a-z]+)")[, 2])
n_with_evidence <- vapply(c("full", "partial", "none"), function(x) sum(evidence$category == x), 0)

# shares in a line of the OMArk summary: completeness starts with S, consistency with A
omark <- readLines(omark_file)
omark_share <- function(first_key, keys) {
  line <- grep(paste0("^", first_key, ":[0-9.]+%"), omark, value = TRUE)
  vapply(keys, function(key) as.numeric(str_match(line, paste0("\\b", key, ":([0-9.]+)%"))[, 2]), 0)
}

segments <- bind_rows(
  tibble(bar = "Gene models,\nextrinsic evidence", cat = c("full", "partial", "none"),
         label = c("Full", "Partial", "None"), pct = 100 * n_with_evidence / nrow(evidence)),
  tibble(bar = "OMArk,\nconserved HOGs", cat = c("Single", "Duplicated", "Missing"),
         label = cat, pct = omark_share("S", c("S", "D", "M"))),
  tibble(bar = "OMArk,\nproteome", cat = c("Consistent", "Inconsistent", "Contamination", "Unknown"),
         label = cat, pct = omark_share("A", c("A", "I", "C", "U")))
) |>
  mutate(bar = factor(bar, rev(unique(bar))), row = as.integer(bar)) |>
  group_by(bar) |>
  mutate(end = cumsum(pct), start = end - pct) |>
  ungroup()

## ---- labels: inside wide segments; the first narrow segment of a bar is named above it, the second below

inside_labels <- segments |>
  filter(pct >= min_inside) |>
  mutate(text = sprintf("%s\n%.0f%%", label, pct), white = cat %in% white_text)
outside_labels <- segments |>
  filter(pct < min_inside, pct > 0) |>
  group_by(bar) |>
  mutate(above = row_number() == 1) |>
  ungroup() |>
  mutate(text = sprintf("%s %.1f%%", label, pct), y = row + ifelse(above, 0.38, -0.38))

## ---- figure

fig <- ggplot(segments) +
  geom_rect(aes(xmin = start, xmax = end, ymin = row - bar_half_height, ymax = row + bar_half_height, fill = cat),
            colour = "white", linewidth = 0.4) +
  geom_text(data = inside_labels, aes((start + end) / 2, row, label = text, colour = white),
            size = 7 / .pt, lineheight = 0.9, family = fig_font) +
  geom_text(data = outside_labels, aes((start + end) / 2, y, label = text, vjust = ifelse(above, 0, 1)),
            hjust = 0.8, size = 6.5 / .pt, colour = ink_muted, family = fig_font) +
  scale_fill_manual(values = c(col_evidence, col_omark), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +
  scale_x_continuous("Share (%)", breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.03))) +
  scale_y_continuous(NULL, breaks = seq_along(levels(segments$bar)), labels = levels(segments$bar),
                     expand = expansion(add = c(0.6, 0.6))) +
  coord_cartesian(clip = "off") +
  theme_fig() +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink, hjust = 1))

save_fig(fig, prefix, 4.8, 2.0)
write_tsv(select(segments, bar, cat, pct), paste0(prefix, ".tsv"))
