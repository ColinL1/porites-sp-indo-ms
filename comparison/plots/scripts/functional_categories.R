#!/usr/bin/env Rscript
# Functional categories of the Porites genomes as a heatmap: COG, CAZy, MEROPS, secreted proteins and transcription
# factors. Colour: value relative to the median of the Porites in the row.
# usage: functional_categories.R <funannotate_compare dir> <out prefix> [min TF count, default 10]
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- figure_args("results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare",
                    prefix = "plots/functional_categories/functional_categories")
compare_dir  <- args[1]
prefix       <- args[2]
min_tf_count <- if (length(args) >= 3) as.numeric(args[3]) else 10

cazy_names <- c(AA = "Auxiliary activities", CBM = "Carbohydrate-binding modules", CE = "Carbohydrate esterases",
                GH = "Glycoside hydrolases", GT = "Glycosyltransferases", PL = "Polysaccharide lyases")
merops_names <- c(A = "Aspartic", C = "Cysteine", G = "Glutamic", M = "Metallo", P = "Mixed",
                  S = "Serine", T = "Threonine", I = "Inhibitors")
colour_limit <- 1.5   # log2

compare_file <- function(...) file.path(compare_dir, ...)

## ---- tables: one row per category and genome

to_long <- function(d, source) {
  d |>
    select(id, all_of(porites)) |>
    pivot_longer(all_of(porites), names_to = "genome", values_to = "value") |>
    mutate(value = as.numeric(value), source = source)
}

cog <- read_fc_table(compare_file("cogs", "COGS.all.results.csv")) |>
  to_long("COG (% of proteins with a COG)") |>
  group_by(genome) |>
  mutate(value = 100 * value / sum(value)) |>
  ungroup() |>
  mutate(id = str_replace(id, "^\\((\\w)\\) ", "\\1  "))

cazy <- read_fc_table(compare_file("cazy", "CAZyme.summary.results.csv")) |>
  to_long("CAZy classes") |>
  mutate(id = paste0(id, "  ", cazy_names[id]))

merops <- read_fc_table(compare_file("merops", "MEROPS.summary.results.csv")) |>
  to_long("MEROPS peptidases") |>
  mutate(id = paste0(id, "  ", merops_names[id]))

signalp <- read_fc_table(compare_file("signalp", "signalp.csv")) |>
  rename(genome = id, value = 2) |>
  filter(genome %in% porites) |>
  mutate(id = "Proteins with a signal peptide", source = "SignalP", value = as.numeric(value))

# some InterPro families are listed twice under different names: the first row of each is used
tf <- read_csv(compare_file("tfs", "transcription_factor_counts.csv"), show_col_types = FALSE,
               name_repair = "minimal") |>
  select(-1) |>
  distinct(InterPro, .keep_all = TRUE) |>
  mutate(id = paste0(Description, "  ", InterPro)) |>
  to_long("Transcription factor families") |>
  group_by(id) |>
  filter(max(value) >= min_tf_count) |>
  ungroup()

blocks <- list(cog, cazy, merops, signalp, tf)
source_levels <- vapply(blocks, function(d) d$source[1], "")

categories <- bind_rows(blocks) |>
  group_by(source, id) |>
  mutate(relative = log2((value + 0.5) / (median(value) + 0.5))) |>
  ungroup() |>
  mutate(genome = factor(genome, levels = porites),
         source = factor(source, levels = source_levels),
         text = ifelse(str_starts(source, "COG"), sprintf("%.1f", value),
                       formatC(value, format = "d", big.mark = ",")))

# COG in letter order, the other blocks by decreasing median
row_levels <- categories |>
  group_by(source, id) |>
  summarise(size = median(value), .groups = "drop") |>
  mutate(key = ifelse(str_starts(source, "COG"), rank(id), -size)) |>
  arrange(source, key) |>
  pull(id)
categories <- mutate(categories, id = factor(id, levels = row_levels))

categories |>
  select(source, category = id, genome, value, log2_vs_median = relative) |>
  write_tsv(paste0(prefix, ".tsv"))

## ---- figure

fig <- ggplot(categories, aes(x = genome, y = fct_rev(id),
                              fill = pmax(pmin(relative, colour_limit), -colour_limit))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = text), size = 2.2, colour = ink) +
  facet_grid(source ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
  scale_fill_gradient2(low = col_under, mid = col_mid, high = col_over, midpoint = 0,
                       limits = c(-colour_limit, colour_limit), breaks = c(-1, 0, 1),
                       labels = c("half", "median", "double"),
                       name = label_expr("Relative to\nPorites median")) +
  scale_x_genome() +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7),
        panel.grid = element_blank(),
        strip.text.y = element_text(angle = 0, size = 7.5))

n_rows <- n_distinct(paste(categories$source, categories$id))
save_fig(fig, prefix, width = 7.5, height = 1.6 + n_rows * 0.155)
message(sprintf("%d rows", n_rows))
