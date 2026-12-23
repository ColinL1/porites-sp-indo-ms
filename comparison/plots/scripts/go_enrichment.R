#!/usr/bin/env Rscript
# GO enrichment of the Porites genomes (goatools in funannotate compare: genes of one genome against the genes of all).
#   A  significant terms per genome and namespace
#   B  genome x term: colour = log2 fold enrichment, size = genes; only terms of at least the minimum depth, without
#      parent terms that add nothing to their descendants
# usage: go_enrichment.R <funannotate_compare dir> <out prefix> <go.obo> [min depth, default 3]
#        without arguments: the standard files of the pipeline run; downloads go.obo
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  args <- c(figure_args("results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare",
                        prefix = "plots/go_enrichment/go_enrichment"), "plots/data/go_2024-11-03.obo")
  if (!file.exists(args[3])) {
    dir.create("plots/data", showWarnings = FALSE)
    download.file("https://release.geneontology.org/2024-11-03/ontology/go.obo", args[3], quiet = TRUE)
  }
}
compare_dir <- args[1]
prefix      <- args[2]
obo_file    <- args[3]
min_depth   <- if (length(args) >= 4) as.integer(args[4]) else 3L

namespaces <- c(BP = "Biological process", MF = "Molecular function", CC = "Cellular component")
namespace_labeller <- as_labeller(setNames(str_replace(namespaces, " ", "\n"), names(namespaces)))
term_height <- 0.2   # inches per term in B

## ---- significant terms

read_terms <- function(genome) {
  file.path(compare_dir, "go_enrichment", paste0(genome, ".go.enrichment.txt")) |>
    read_tsv(col_types = cols(.default = "c"), comment = "") |>
    rename(GO = `# GO`) |>
    mutate(genome = genome)
}
fraction <- function(ratio) {
  parts <- str_split_fixed(ratio, "/", 2)
  as.numeric(parts[, 1]) / as.numeric(parts[, 2])
}

terms <- bind_rows(lapply(porites, read_terms)) |>
  mutate(across(c(depth, study_count), as.integer),
         across(c(p_uncorrected, p_fdr), as.numeric),
         fold = fraction(ratio_in_study) / fraction(ratio_in_pop),
         log2fe = log2(fold),
         direction = recode(enrichment, e = "over", p = "under"),
         NS = factor(NS, levels = names(namespaces)),
         genome = factor(genome, levels = porites))

terms |>
  select(genome, GO, NS, name, depth, direction, ratio_in_study, ratio_in_pop, fold, study_count,
         p_uncorrected, p_fdr) |>
  arrange(genome, NS, desc(abs(log2(fold)))) |>
  write_tsv(paste0(prefix, ".terms.tsv"))

# terms without genes in the genome are drawn at the lowest finite value
terms <- mutate(terms, log2fe = ifelse(is.infinite(log2fe) & log2fe < 0, min(log2fe[is.finite(log2fe)]), log2fe))

## ---- A: terms per genome, namespace and direction

counts <- terms |>
  count(genome, NS, direction) |>
  complete(genome, NS, direction = c("over", "under"), fill = list(n = 0)) |>
  mutate(signed = ifelse(direction == "under", -n, n))
count_limit <- max(abs(counts$signed))

panel_counts <- ggplot(counts, aes(y = fct_rev(genome), x = signed, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = ink_muted, linewidth = 0.3) +
  geom_text(data = filter(counts, n > 0), aes(label = n, hjust = ifelse(signed < 0, 1.2, -0.2)),
            size = 2.4, colour = ink_muted) +
  facet_wrap(~NS, nrow = 1, labeller = namespace_labeller) +
  scale_fill_manual(values = c(over = col_over, under = col_under),
                    labels = c(over = "over-represented", under = "under-represented"), name = NULL) +
  scale_x_continuous(limits = c(-count_limit, count_limit) * 1.25, labels = abs) +
  scale_y_genome() +
  labs(x = "significant GO terms (FDR < 0.001)", y = NULL) +
  theme_fig() +
  theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank())

## ---- is_a parents of every term in the obo file

obo <- readLines(obo_file)
block_starts <- c(which(obo == "[Term]"), which(obo == "[Typedef]")[1])
block     <- findInterval(seq_along(obo), block_starts)
is_id     <- grepl("^id: GO:", obo)
is_parent <- grepl("^is_a: GO:", obo)
block_id  <- setNames(sub("^id: ", "", obo[is_id]), block[is_id])
parents_of <- split(substr(obo[is_parent], 7, 16), block_id[as.character(block[is_parent])])

ancestors_of <- function(id) {
  found <- character()
  todo  <- parents_of[[id]]
  while (length(todo)) {
    found <- union(found, todo)
    todo  <- setdiff(unlist(parents_of[todo]), found)
  }
  found
}

## ---- B: a term is redundant if its shown descendants are significant in the same genomes and directions

shown_terms <- filter(terms, depth >= min_depth)
shown_ids   <- unique(shown_terms$GO)
ancestors   <- lapply(setNames(shown_ids, shown_ids), ancestors_of)
significant_in <- split(paste(shown_terms$genome, shown_terms$direction), shown_terms$GO)

is_redundant <- function(id) {
  descendants <- shown_ids[vapply(ancestors, function(a) id %in% a, logical(1))]
  length(descendants) > 0 && all(significant_in[[id]] %in% unlist(significant_in[descendants]))
}
redundant <- shown_ids[vapply(shown_ids, is_redundant, logical(1))]
message(sprintf("collapsed %d redundant parent terms: %s", length(redundant),
                paste(unique(shown_terms$name[shown_terms$GO %in% redundant]), collapse = "; ")))
shown_terms <- filter(shown_terms, !GO %in% redundant)

# rows of each namespace in the order of a clustering of log2 fold enrichment (0 where not significant)
cluster_rows <- function(d, key) {
  wide <- d |>
    select(name, genome, log2fe) |>
    pivot_wider(names_from = genome, values_from = log2fe, values_fill = 0)
  profiles <- as.matrix(wide[, -1])
  order <- if (nrow(profiles) > 2) hclust(dist(profiles))$order else seq_len(nrow(profiles))
  tibble(name = wide$name[order], row = seq_along(order))
}
row_order <- shown_terms |> group_by(NS) |> group_modify(cluster_rows) |> ungroup()
shown_terms <- shown_terms |>
  left_join(row_order, by = c("NS", "name")) |>
  mutate(term = fct_reorder(str_wrap(name, 48), row))
fold_limit <- max(abs(shown_terms$log2fe))

panel_terms <- ggplot(shown_terms, aes(x = genome, y = term)) +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = band) +
  geom_point(aes(size = study_count, fill = log2fe), shape = 21, colour = ink_muted, stroke = 0.25) +
  facet_grid(NS ~ ., scales = "free_y", space = "free_y", labeller = namespace_labeller) +
  scale_fill_gradient2(low = col_under, mid = col_mid, high = col_over, midpoint = 0,
                       limits = c(-fold_limit, fold_limit), name = "log2 fold\nenrichment") +
  scale_size_area(max_size = 5, breaks = c(10, 100, 1000), trans = "sqrt", name = "genes") +
  scale_x_genome(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.text.y = element_text(size = 7, lineheight = 0.85),
        strip.text.y = element_text(angle = -90, hjust = 0.5),
        panel.spacing.y = unit(6, "pt"))

## ---- output

n_rows <- nrow(row_order)
fig <- panel_counts / panel_terms +
  plot_layout(heights = c(2.2, n_rows * term_height)) +
  plot_annotation(tag_levels = "A")
save_fig(fig, prefix, width = 7.5, height = 2.6 + n_rows * term_height + 1.4)
saveRDS(list(A = panel_counts, B = panel_terms, n_rows_B = n_rows), paste0(prefix, ".panels.rds"))
message(sprintf("%d significant terms (%d unique); %d shown in B (depth >= %d)",
                nrow(terms), n_distinct(terms$GO), n_rows, min_depth))
