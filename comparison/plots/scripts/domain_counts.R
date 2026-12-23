#!/usr/bin/env Rscript
# Protein domains whose count in the new assembly differs most from the other Porites, as a heatmap of counts.
# usage: domain_counts.R <results csv> <out prefix> [top N per direction, default 15] [min count, default 10]
#        domain_counts.R pfam | interpro   (the standard files of the pipeline run)
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("usage: domain_counts.R pfam | interpro")
if (length(args) == 1) {
  counts <- c(pfam = "pfam/pfam.results.csv", interpro = "interpro/interproscan.results.csv")[[args]]
  args   <- figure_args(file.path("results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare", counts),
                        prefix = paste0("plots/domains/", args, "_domains"), args = character())
}
counts_csv <- args[1]   # pfam.results.csv or interproscan.results.csv of funannotate compare
prefix     <- args[2]
n_top      <- if (length(args) >= 3) as.integer(args[3]) else 15L
min_count  <- if (length(args) >= 4) as.numeric(args[4]) else 10

# descriptions of domains from transposable elements, marked with a dagger
te_terms <- c("transpos", "reverse transcriptase", "integrase", "retrotrans", "RNase H", "H2C2 zinc finger", "Tc5",
              "Tc1", "piggyBac", "\\bDDE\\b", "\\bhAT\\b", "gag", "CENP-?B", "Jerky", "Pol polyprotein", "Psq",
              "integrase-like", "Pao")
te_regex     <- regex(paste(te_terms, collapse = "|"), ignore_case = TRUE)
not_te_regex <- regex("Half-A-TPR|Exuperantia", ignore_case = TRUE)

## ---- score: log2 of the count in the new assembly over the median of the other Porites

other_porites <- setdiff(porites, new_genome)
scored <- read_fc_table(counts_csv) |>
  select(id, descriptions, all_of(porites)) |>
  mutate(across(all_of(porites), as.numeric)) |>
  rowwise() |>
  mutate(median_other = median(c_across(all_of(other_porites))),
         max_count = max(c_across(all_of(porites)))) |>
  ungroup() |>
  mutate(log2r = log2((.data[[new_genome]] + 1) / (median_other + 1)),
         te = str_detect(descriptions, te_regex) & !str_detect(descriptions, not_te_regex)) |>
  filter(max_count >= min_count)
write_tsv(arrange(scored, log2r), paste0(prefix, ".scores.tsv"))

## ---- top domains in each direction

more  <- scored |> filter(log2r > 0) |> slice_max(log2r, n = n_top, with_ties = FALSE)
fewer <- scored |> filter(log2r < 0) |> slice_min(log2r, n = n_top, with_ties = FALSE)
selected <- bind_rows(more, fewer) |>
  mutate(direction = paste(ifelse(log2r > 0, "More in", "Fewer in"), new_genome_label),
         label = paste0(str_trunc(str_squish(descriptions), 55), ifelse(te, " †", ""), "  ", id),
         label = fct_reorder(label, log2r))
message(sprintf("%d domains pass min count %g; showing %d (%d TE-related)", nrow(scored), min_count,
                nrow(selected), sum(selected$te)))

## ---- figure

cells <- selected |>
  select(label, direction, all_of(porites)) |>
  pivot_longer(all_of(porites), names_to = "genome", values_to = "count") |>
  mutate(genome = factor(genome, levels = porites))

fig <- ggplot(cells, aes(x = genome, y = label, fill = log10(count + 1))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = count, colour = log10(count + 1) > 1.6), size = 2.3) +
  facet_grid(direction ~ ., scales = "free_y", space = "free_y", labeller = labeller_italic) +
  scale_fill_gradientn(colours = seq_ramp, name = "domain count", breaks = log10(c(1, 11, 101, 1001)),
                       labels = c(0, 10, 100, 1000)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +
  scale_x_genome() +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7),
        panel.grid = element_blank(),
        strip.text.y = element_text(angle = -90))

save_fig(fig, prefix, width = 7.5, height = 2 + nrow(selected) * 0.17)
