#!/usr/bin/env Rscript
# Ancestry along the genome: share of diagnostic sites homozygous for P. lobata, heterozygous, or homozygous for
# P. harrisoni, in 1 Mb bins.
# usage: ancestry_painting.R <results dir> <out prefix>
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))

args <- figure_args("results/Porites_sp_v1_2_nf", prefix = "plots/ancestry_painting/ancestry_painting")
results <- args[1]
prefix  <- args[2]

bin_size  <- 1e6
min_sites <- 50   # bins with fewer sites are left empty

pattern_labels <- c(hom_P1       = "Homozygous P. lobata",
                    het_opposite = "Heterozygous",
                    hom_P2       = "Homozygous P. harrisoni")
pattern_colours <- c(hom_P1 = col_p1, het_opposite = col_both, hom_P2 = col_p2)

## ---- sites per bin

scaffolds <- genome_axis(file.path(results, "00_inputs", "scaffolds.bed"))
windows   <- read_tsv(file.path(results, "04_ancestry_painting", "window_ancestry.tsv"), show_col_types = FALSE)

bins <- windows |>
  mutate(bin = floor(win_start / bin_size) * bin_size) |>
  group_by(chrom, bin) |>
  summarise(across(c(hom_P1, het_opposite, hom_P2), sum), .groups = "drop") |>
  mutate(total = hom_P1 + het_opposite + hom_P2) |>
  filter(total >= min_sites) |>
  place_bins(scaffolds, bin_size)

bins |>
  select(chrom, bin_start = bin, bin_end, hom_P1, het_opposite, hom_P2, total) |>
  write_tsv(paste0(prefix, ".tsv"))

## ---- plot

shares <- bins |>
  pivot_longer(c(hom_P1, het_opposite, hom_P2), names_to = "pattern", values_to = "n") |>
  mutate(pattern = factor(pattern, levels = names(pattern_labels))) |>
  arrange(chrom, bin, pattern) |>
  group_by(chrom, bin) |>
  mutate(ymax = cumsum(n) / total,
         ymin = lag(ymax, default = 0)) |>
  ungroup()

# the outline has the fill colour, which hides the seams between bins in PDF viewers
fig <- ggplot(shares) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = pattern, colour = pattern),
            linewidth = 0.1) +
  scale_fill_manual(values = pattern_colours, labels = label_expr(pattern_labels), name = NULL,
                    aesthetics = c("fill", "colour")) +
  scale_x_genome_axis(scaffolds) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
  labs(x = "Scaffold", y = "Share of\ndiagnostic sites") +
  theme_fig() +
  theme(panel.grid = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.location = "panel",
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

saveRDS(fig, paste0(prefix, ".rds"))
save_fig(fig, prefix, width = 7.5, height = 1.9)
