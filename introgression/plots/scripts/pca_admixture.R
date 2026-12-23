#!/usr/bin/env Rscript
# PCA (PC1, PC2) and ADMIXTURE (K = 2 to 5) of the genomes.
# usage: pca_admixture.R <results dir> <out prefix>
#        without arguments: the standard files of the pipeline run
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))
suppressPackageStartupMessages(library(ggrepel))

args <- figure_args("results/Porites_sp_v1_2_nf", prefix = "plots/pca_admixture/pca_admixture")
pca_dir <- file.path(args[1], "09_pca_admixture")
prefix  <- args[2]

## ---- PCA

pca <- read_tsv(file.path(pca_dir, "pca.tsv"), show_col_types = FALSE)
variance <- unlist(filter(pca, sample == "variance_explained")[, c("PC1", "PC2")])
near_median <- function(x) abs(x - median(x)) < 0.1
pca <- pca |>
  filter(sample != "variance_explained") |>
  mutate(is_new = sample == target,
         crowded = !is_new & near_median(PC1) & near_median(PC2),
         lab = vapply(sample_lab[sample], plotmath_label, ""))

new_point <- filter(pca, is_new)
crowded   <- filter(pca, crowded)
single    <- filter(pca, !crowded, !is_new)
top_point <- max(single$PC2)
label_size <- 2.3

plot_pca <- ggplot(pca, aes(PC1, PC2)) +
  geom_point(data = filter(pca, !is_new), colour = col_other, size = 1.6) +
  geom_point(data = new_point, colour = col_new, size = 2.2) +
  # genomes at the same position: labels in a column to the lower left
  geom_text_repel(data = crowded, aes(label = lab), parse = TRUE, size = label_size, seed = 1, family = fig_font,
                  colour = ink, nudge_x = -0.3, direction = "y", hjust = 1, ylim = c(NA, -0.05),
                  min.segment.length = 0, segment.colour = ink_muted, segment.size = 0.2, box.padding = 0.1,
                  max.overlaps = Inf) +
  # other genomes: label above the point, or left of it for the topmost
  geom_text(data = new_point, aes(x = PC1 - 0.05, y = PC2 + 0.09, label = lab), parse = TRUE,
            size = label_size, hjust = 0, vjust = 0, colour = col_new) +
  geom_text(data = filter(single, PC2 == top_point), aes(x = PC1 - 0.07, label = lab), parse = TRUE,
            size = label_size, hjust = 1, vjust = 0.5, colour = ink) +
  geom_text(data = filter(single, PC2 != top_point), aes(y = PC2 + 0.07, label = lab), parse = TRUE,
            size = label_size, hjust = 0.5, vjust = 0, colour = ink) +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  expand_limits(y = min(pca$PC2) - 0.4) +
  scale_y_continuous(expand = expansion(mult = 0.06)) +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * variance[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * variance[2])) +
  theme_fig()

## ---- ADMIXTURE

samples <- readLines(file.path(pca_dir, "admixture_samples.txt"))
q_files <- list.files(file.path(pca_dir, "admixture"), "^ad\\.\\d+\\.Q$")
k_values <- sort(as.integer(str_match(q_files, "\\.(\\d+)\\.")[, 2]))

# ancestry proportions for one K; components are numbered by the first genome in which each is largest, so that
# they keep their colour across K
read_q <- function(k) {
  q <- as.matrix(read.table(file.path(pca_dir, "admixture", sprintf("ad.%d.Q", k))))
  rownames(q) <- samples
  q <- q[sample_order, , drop = FALSE]
  q <- q[, order(apply(q, 2, which.max)), drop = FALSE]
  colnames(q) <- paste0("C", seq_len(k))
  as_tibble(q, rownames = "sample") |> mutate(K = k)
}
components <- paste0("C", 1:5)
proportions <- bind_rows(lapply(k_values, read_q)) |>
  pivot_longer(starts_with("C"), names_to = "component", values_to = "q") |>
  filter(!is.na(q))
write_tsv(proportions, paste0(prefix, ".admixture.tsv"))

plot_admixture <- proportions |>
  mutate(sample = factor(sample, levels = rev(sample_order)),
         K = factor(paste0("K = ", K)),
         component = factor(component, levels = rev(components))) |>
  ggplot(aes(x = q, y = sample, fill = component)) +
  geom_col(width = 0.85) +
  facet_wrap(~ K, nrow = 1) +
  scale_fill_manual(values = setNames(col_k, components), guide = "none") +
  scale_y_discrete(labels = function(x) sample_expr(x)) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  labs(x = "Ancestry proportion", y = NULL) +
  theme_fig() +
  theme(panel.grid = element_blank(), panel.spacing.x = unit(1.2, "mm"),
        strip.text = element_text(face = "plain", hjust = 0.5, size = 7.5))

## ---- output

saveRDS(list(pca = plot_pca, admixture = plot_admixture), paste0(prefix, ".panels.rds"))
fig <- (plot_pca | plot_admixture) +
  plot_layout(widths = c(1, 1.15)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))
save_fig(fig, prefix, width = 7.5, height = 2.9)
