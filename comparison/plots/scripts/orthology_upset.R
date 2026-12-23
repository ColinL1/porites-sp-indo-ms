#!/usr/bin/env Rscript
# UpSet plot of the orthogroups shared between genomes, with the total per genome.
# usage: orthology_upset.R <funannotate_compare dir> <out prefix> [number of sets, default 20]
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- figure_args("results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare",
                    prefix = "plots/orthology/orthology_upset")
compare_dir <- args[1]
prefix      <- args[2]
n_top       <- if (length(args) >= 3) as.integer(args[3]) else 20L

genome_rows <- rev(all_genomes)   # bottom to top

## ---- genomes in every orthogroup

# "Porites.lobata-gene-PLOB.00028857-T1" -> "Porites_lobata"; protein IDs of the new assembly have no prefix
genome_prefix <- "^[A-Z][a-z]+\\.[a-z]+(?=-)"
members <- read_tsv(file.path(compare_dir, "orthology", "orthology_groups.txt"), col_names = FALSE,
                    col_types = cols(.default = "c")) |>
  select(orthogroup = X1, protein = X5) |>
  separate_rows(protein, sep = ",\\s*") |>
  mutate(genome = coalesce(str_replace(str_extract(protein, genome_prefix), "\\.", "_"), new_genome))
stopifnot(all(members$genome %in% all_genomes))

genome_sets <- members |>
  distinct(orthogroup, genome) |>
  mutate(genome = factor(genome, levels = all_genomes)) |>
  arrange(orthogroup, genome) |>
  group_by(orthogroup) |>
  summarise(set = paste(genome, collapse = "&"), n_genomes = n(), has_new = new_genome %in% genome,
            .groups = "drop")

intersections <- genome_sets |>
  count(set, n_genomes, has_new, name = "n") |>
  arrange(desc(n))
write_tsv(intersections, paste0(prefix, ".intersections.tsv"))

totals <- genome_sets |>
  separate_rows(set, sep = "&") |>
  count(genome = set, name = "n") |>
  mutate(is_new = genome == new_genome, genome = factor(genome, levels = genome_rows))

## ---- largest sets, in four classes

class_all     <- "Shared by all genomes"
class_porites <- "Shared by all Porites"
class_with    <- paste("Including", new_genome_label)
class_without <- paste("Without", new_genome_label)
class_colours <- setNames(c(ink, "#5a5a55", col_new, col_other),
                          c(class_all, class_porites, class_with, class_without))

top <- intersections |>
  slice_head(n = n_top) |>
  mutate(x = factor(row_number()),
         class = case_when(n_genomes == length(all_genomes) ~ class_all,
                           set == paste(porites, collapse = "&") ~ class_porites,
                           has_new ~ class_with,
                           TRUE ~ class_without),
         class = factor(class, levels = names(class_colours)))
message(sprintf("%d orthogroups, %d intersections; top %d cover %.1f%%", nrow(genome_sets), nrow(intersections),
                n_top, 100 * sum(top$n) / nrow(genome_sets)))

## ---- panels

set_axis <- scale_x_discrete(limits = levels(top$x))

panel_bars <- ggplot(top, aes(x = x, y = n, fill = class)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 2.2, colour = ink_muted) +
  scale_fill_manual(values = class_colours, breaks = c(class_porites, class_with),
                    labels = function(x) label_expr(x), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), labels = scales::label_comma()) +
  set_axis +
  labs(x = NULL, y = "Orthogroups") +
  theme_fig() +
  theme(axis.text.x = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(1, 1),
        legend.justification = c(1, 1),
        legend.key.size = unit(3.5, "mm"),
        legend.text = element_text(size = 8))

dots <- top |>
  select(x, set) |>
  crossing(genome = factor(genome_rows, levels = genome_rows)) |>
  mutate(present = str_detect(paste0("&", set, "&"), paste0("&", genome, "&")))
connectors <- dots |>
  filter(present) |>
  group_by(x) |>
  summarise(low = min(as.integer(genome)), high = max(as.integer(genome)))

panel_sets <- ggplot(dots, aes(x = x, y = genome)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = length(all_genomes) - 0.5, ymax = length(all_genomes) + 0.5,
           fill = band) +
  geom_point(data = filter(dots, !present), colour = grid_col, size = 2.2) +
  geom_segment(data = connectors, aes(x = x, xend = x, y = low, yend = high), inherit.aes = FALSE,
               colour = ink, linewidth = 0.6) +
  geom_point(data = filter(dots, present), colour = ink, size = 2.2) +
  set_axis +
  scale_y_genome() +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.x = element_blank(), panel.grid = element_blank())

panel_totals <- ggplot(totals, aes(y = genome, x = n, fill = is_new)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c(`TRUE` = col_new, `FALSE` = col_other), guide = "none") +
  scale_x_reverse(labels = scales::label_number(scale_cut = scales::cut_short_scale()), breaks = c(0, 20000)) +
  labs(x = "Total orthogroups", y = NULL) +
  theme_fig() +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())

## ---- output

fig <- (plot_spacer() + panel_bars + panel_totals + panel_sets) +
  plot_layout(ncol = 2, widths = c(1, 4.5), heights = c(3, 1.6))
save_fig(fig, prefix, width = 7.5, height = 4.4)
saveRDS(fig, paste0(prefix, ".rds"))
