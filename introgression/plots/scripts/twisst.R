#!/usr/bin/env Rscript
# Twisst topology weights: A difference T1 - T2 along the genome (outgroup P. lutea), B mean weights per outgroup and
# over the robustness grid. T1 = new genome with P. lobata, T2 = new genome with P. harrisoni, T3 = species tree.
# usage: twisst.R <results dir> <out prefix>
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))

args <- figure_args("results/Porites_sp_v1_2_nf", prefix = "plots/twisst/twisst")
results <- args[1]
prefix  <- args[2]

bin_size       <- 1e6
min_windows    <- 3   # bins with fewer Twisst windows are left empty
along_outgroup <- "Plutea2"

topology_labels  <- c(T1 = "P. sp. Indonesia + P. lobata",
                      T3 = "P. lobata + P. harrisoni",
                      T2 = "P. sp. Indonesia + P. harrisoni")
topology_colours <- c(T1 = col_p1, T3 = col_both, T2 = col_p2)

## ---- weights along the genome

# topology of a weights file, "((A,B),C,D);" -> T1, T2 or T3, from the pair joined first
classify_topology <- function(newick, outgroup) {
  pair <- sort(str_split(str_match(newick, "^\\(\\(([^)]+)\\)")[, 2], ",")[[1]])
  is_pair <- function(a, b) identical(pair, sort(c(a, b)))
  if (is_pair(p1, p2)) return("T3")
  if (is_pair(p1, target) || is_pair(p2, outgroup)) return("T1")
  if (is_pair(p1, outgroup) || is_pair(p2, target)) return("T2")
  stop("unknown topology: ", newick)
}

# weights per window, scaled to sum 1
read_weights <- function(outgroup) {
  prefix_og    <- file.path(results, "06_twisst", outgroup, outgroup)
  weights_file <- paste0(prefix_og, "_weights.csv.gz")
  header     <- grep("^#topo", readLines(weights_file, n = 10), value = TRUE)
  topologies <- vapply(str_remove(header, "^#\\S+ "), classify_topology, "", outgroup = outgroup)
  names(topologies) <- str_match(header, "^#(\\S+)")[, 2]

  weights <- read_tsv(weights_file, comment = "#", show_col_types = FALSE)
  names(weights) <- topologies[names(weights)]
  windows <- read_tsv(paste0(prefix_og, "_windows.tsv"), show_col_types = FALSE)
  stopifnot(nrow(windows) == nrow(weights))

  bind_cols(windows, weights) |>
    mutate(total = T1 + T2 + T3) |>
    filter(total > 0) |>
    mutate(across(c(T1, T2, T3), ~ .x / total),
           outgroup = outgroup,
           bin = floor((start + end) / 2 / bin_size) * bin_size)
}

scaffolds <- genome_axis(file.path(results, "00_inputs", "scaffolds.bed"))
bins <- read_weights(along_outgroup) |>
  group_by(outgroup, chrom, bin) |>
  summarise(n_windows = n(), across(c(T1, T3, T2), mean), .groups = "drop") |>
  filter(n_windows >= min_windows) |>
  place_bins(scaffolds, bin_size) |>
  mutate(difference = T1 - T2,
         side = factor(ifelse(difference >= 0, "T1", "T2"), levels = c("T1", "T2")))
bins |>
  select(outgroup, chrom, bin_start = bin, bin_end, n_windows, T1, T3, T2) |>
  write_tsv(paste0(prefix, ".along.tsv"))

limits <- c(-1, 1) * max(abs(bins$difference))
scale_fill_side <- scale_fill_manual(values = topology_colours[c("T1", "T2")],
                                     labels = label_expr(c("P. lobata", "P. harrisoni")),
                                     name = NULL, aesthetics = c("fill", "colour"))
legend_below <- theme(legend.position = "bottom", legend.justification = "left", legend.location = "panel",
                      legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))

# the outline has the fill colour, which hides the seams between bins in PDF viewers
along <- ggplot(bins) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = pmin(difference, 0), ymax = pmax(difference, 0),
                fill = side, colour = side), linewidth = 0.1) +
  geom_hline(yintercept = 0, colour = ink_muted, linewidth = 0.25) +
  scale_fill_side +
  scale_x_genome_axis(scaffolds) +
  scale_y_continuous(limits = limits, expand = expansion(mult = 0.05)) +
  labs(x = "Scaffold", y = "Topology weight\ndifference") +
  theme_fig() +
  legend_below +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.box.spacing = unit(1, "mm"))

# the same with the genome from top to bottom, for the composite
along_vertical <- ggplot(bins) +
  geom_rect(aes(ymin = xmin, ymax = xmax, xmin = pmin(difference, 0), xmax = pmax(difference, 0),
                fill = side, colour = side), linewidth = 0.1) +
  geom_vline(xintercept = 0, colour = ink_muted, linewidth = 0.25) +
  scale_fill_side +
  scale_y_reverse(breaks = scaffolds$mid, labels = scaffolds$label, expand = expansion(mult = 0.005)) +
  scale_x_continuous(limits = limits, breaks = c(-1, -0.5, 0, 0.5, 1), expand = expansion(mult = 0.05)) +
  labs(y = "Scaffold", x = "Topology weight difference") +
  theme_fig() +
  legend_below +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.direction = "horizontal", legend.title.position = "top",
        legend.box.spacing = unit(1.5, "mm"), legend.spacing.y = unit(0.5, "mm"))

## ---- mean weights

# one row per topology; share = weight / sum of the three weights
to_shares <- function(d, ...) {
  d |>
    pivot_longer(c(T1, T3, T2), names_to = "topo", values_to = "weight") |>
    group_by(...) |>
    mutate(share = weight / sum(weight)) |>
    ungroup() |>
    mutate(topo = factor(topo, levels = names(topology_labels)))
}

outgroup_weights <- read_tsv(file.path(results, "06_twisst", "twisst_summary.tsv"), show_col_types = FALSE) |>
  rename_with(~ str_replace(.x, "^(T[123])_.*", "\\1")) |>
  to_shares(outgroup) |>
  mutate(outgroup = factor(outgroup, levels = rev(outgroups)),
         panel = "Outgroups (default settings)")

representations <- c(rand2 = "Pseudo-haplotypes", phased2 = "Phased haplotypes", cons1 = "IUPAC consensus")
grid_weights <- read_tsv(file.path(results, "07_twisst_robustness", "robustness_summary.tsv"),
                         show_col_types = FALSE) |>
  to_shares(representation, window_snps, method) |>
  mutate(representation = factor(representations[representation], levels = representations),
         window = factor(paste(window_snps, "SNPs"), levels = paste(sort(unique(window_snps)), "SNPs")),
         method = factor(method, levels = c("ML", "NJ")))

bind_rows(mutate(outgroup_weights, run = "default"), mutate(grid_weights, run = "robustness")) |>
  select(run, outgroup, representation, window_snps, method, topo, weight, share) |>
  write_tsv(paste0(prefix, ".mean_weights.tsv"))

# stacked bars with the percentages printed; dashed lines at 1/3 and 2/3 mark equal weights
bar_layers <- function() {
  list(geom_col(aes(fill = topo), width = 0.8, colour = "white", linewidth = 0.3,
                position = position_stack(reverse = TRUE)),
       geom_text(aes(label = round(100 * share), colour = topo), size = 6 / .pt, family = fig_font,
                 position = position_stack(vjust = 0.5, reverse = TRUE)),
       geom_vline(xintercept = c(1, 2) / 3, linetype = "22", colour = ink, linewidth = 0.25),
       scale_fill_manual(values = topology_colours, labels = label_expr(topology_labels),
                         breaks = names(topology_labels), name = "Topology"),
       scale_colour_manual(values = c(T1 = "white", T3 = ink, T2 = "white"), guide = "none"),
       scale_x_continuous(breaks = c(0, 0.5, 1), labels = c(0, 50, 100), expand = c(0, 0)),
       theme_fig(),
       theme(panel.grid = element_blank(), strip.text = element_text(face = "plain", hjust = 0.5)))
}

outgroup_bars <- ggplot(outgroup_weights, aes(x = share, y = outgroup)) +
  bar_layers() +
  facet_wrap(~ panel) +
  scale_y_discrete(labels = function(x) sample_expr(x)) +
  labs(x = NULL, y = NULL)

grid_bars <- ggplot(grid_weights, aes(x = share, y = method)) +
  bar_layers() +
  facet_grid(window ~ representation, switch = "y") +
  labs(x = "Share of topology weight (%)", y = NULL) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
        panel.spacing.y = unit(1.2, "mm"), panel.spacing.x = unit(5, "mm"))

# relative heights: number of bars plus the facet titles
bars_heights <- c(length(outgroups) + 1.2, 8 + 2.6)

## ---- output

saveRDS(list(along = along, along_vertical = along_vertical, outgroup_bars = outgroup_bars, grid_bars = grid_bars,
             bars_heights = bars_heights),
        paste0(prefix, ".panels.rds"))

key_below <- theme(legend.position = "bottom", legend.justification = "left", legend.title.position = "top",
                   legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
                   legend.box.spacing = unit(1.5, "mm"))
mean_weights <- (outgroup_bars / grid_bars) + plot_layout(heights = bars_heights, guides = "collect") & key_below

fig <- (along / wrap_elements(full = mean_weights)) +
  plot_layout(heights = c(1.3, 3.6)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))
save_fig(fig, prefix, width = 7.5, height = 5.1)
