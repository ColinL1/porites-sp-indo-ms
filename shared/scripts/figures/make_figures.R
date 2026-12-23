#!/usr/bin/env Rscript
# Every multi-panel figure, from the panels made by the figure commands of each README, into shared/figures/.
# usage: make_figures.R
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(script_dir, "..", "..", ".."))   # repository root
source("shared/scripts/setup.R")

assembly_plots      <- "genome-assembly-annotation/plots"
tree_plots          <- "species_tree/plots"
introgression_plots <- "introgression/plots"
comparison_plots    <- "comparison/plots"
hellberg_plots      <- "hellberg_analysis/plots"

tree_results     <- "species_tree/results/Porites_sp_v1_2"
compare_results  <- "comparison/results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare"
hellberg_results <- "hellberg_analysis/hellberg/results/Porites_sp_v1_2"
tree_outgroup    <- "Amuricata_GCA_036669905.1"

main  <- function(name) file.path("shared/figures", name)                     # figures of the main text
other <- function(name) file.path("shared/figures/not_in_manuscript", name)   # other versions and extra figures
panel <- function(name) file.path("shared/figures/panels", name)              # panels used only in these figures
for (dir in c(other(""), panel(""))) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

# run a figure script; stop when it fails
run <- function(script, ...) {
  message("== ", script, " ", paste(c(...), collapse = " "))
  status <- system2(file.path(R.home("bin"), "Rscript"), c(script, ...))
  if (status != 0) stop(script, " failed (exit ", status, ")")
}

# stop when an input is missing
need <- function(...) {
  files   <- c(...)
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop("missing (run the figure commands in that analysis's README first):\n  ", paste(missing, collapse = "\n  "))
  }
}

## ---- Figure 1: genome assembly

assembly_figure <- "shared/scripts/figures/genome_assembly.R"
photo   <- "static/photos/Porites_sp_indonesia_colony_ID_GA_Por_15_P9073419.jpg"
snail   <- file.path(assembly_plots, "btk/snail.png")
kmer    <- file.path(assembly_plots, "kmer_spectrum/genomescope_all_reads_v1.1_noheader/transformed_linear_plot.png")
network <- file.path(hellberg_plots, "pofad_network/pofad_network_all.rds")
need(photo, snail, kmer, network)

run(assembly_figure, "photo",   photo, snail, main("Figure_1_genome_assembly"))
run(assembly_figure, "network", snail, network,        other("genome_assembly_snail_network"))
run(assembly_figure, "kmer",    kmer, "none", snail,   other("genome_assembly_kmer_snail"))

## ---- Figure 2: POFAD network and species tree (large set)

tree_figure       <- "shared/scripts/figures/species_tree.R"
tanglegram        <- file.path(tree_plots, "scripts/tanglegram.R")
astral_quartets   <- file.path(tree_plots, "scripts/astral_quartets.R")
concat_phylogram  <- file.path(tree_plots, "scripts/concat_phylogram.R")
astral_tree       <- file.path(tree_results, "06_astral/large/large_astral.tre")
concat_tree       <- file.path(tree_results, "04_concat/large/large_concat.treefile")
tanglegram_large  <- file.path(tree_plots, "tanglegram/tanglegram_large.rds")
quartets_large    <- file.path(tree_plots, "astral_quartets/astral_quartets_large.rds")
need(astral_tree, concat_tree, tanglegram_large, quartets_large)

# panels
run(tanglegram, astral_tree, concat_tree, tree_outgroup, panel("tanglegram_phylo_large"), "phylogram")
run(astral_quartets, astral_tree, tree_outgroup, panel("astral_quartets_narrow_large"), "1.5", "pp_only")
run(concat_phylogram, concat_tree, tree_outgroup, panel("concat_phylogram_narrow_large"), "1.5")

# ASTRAL tree with quartet pies against the concatenated phylogram
run(tanglegram, astral_tree, concat_tree, tree_outgroup, panel("tanglegram_quartets_large"), "phylogram", "quartets")

# tanglegram with phylogram, quartet tree; then tanglegram, narrow quartet tree, narrow phylogram
run(tree_figure, other("species_tree_tanglegram_quartets"), panel("tanglegram_phylo_large.rds"), quartets_large)
run(tree_figure, other("species_tree_tanglegram_quartets_phylogram"), tanglegram_large,
    panel("astral_quartets_narrow_large.rds"), panel("concat_phylogram_narrow_large.rds"))

# POFAD network with and without header, over the tanglegram with quartet pies
network_layout <- file.path(hellberg_plots, "pofad_network/pofad_network_all")
need(paste0(network_layout, ".nodes.tsv"))
run(file.path(hellberg_plots, "scripts/pofad_network.R"), network_layout,
    file.path(hellberg_results, "06_pofad/all_loci/all_loci/pofad_individuals.tsv"),
    panel("pofad_network_rot"), "-40", "bottomright", "2")

network_plot <- readRDS(panel("pofad_network_rot.rds"))
tree_panel   <- panel("tanglegram_quartets_large.rds")
panel_width  <- 7.5 - 0.2                                   # page width minus the panel letter
free_height  <- 10 - readRDS(tree_panel)$height - 0.15        # page height minus the tanglegram and the gap
network_panel <- list(plot   = network_plot + theme(plot.margin = margin(4, 4, 4, 0.4 * 72)),
                      width  = panel_width,
                      height = min(panel_width * attr(network_plot, "aspect"), free_height))
saveRDS(c(network_panel, header = "POFAD NeighborNet", header_x = 0.09), panel("pofad_network_panel.rds"))
saveRDS(network_panel, panel("pofad_network_panel_noheader.rds"))
run(tree_figure, main("Figure_2_phylogeny"), panel("pofad_network_panel.rds"), tree_panel)
run(tree_figure, other("phylogeny_no_header"), panel("pofad_network_panel_noheader.rds"), tree_panel)

## ---- Figure 3: introgression

ancestry <- file.path(introgression_plots, "ancestry_painting/ancestry_painting.rds")
twisst   <- file.path(introgression_plots, "twisst/twisst.panels.rds")
need(ancestry, twisst)
run("shared/scripts/figures/introgression.R", main("Figure_3_introgression"), ancestry, twisst)

## ---- genome comparison, without and with the statistics table

go    <- file.path(comparison_plots, "go_enrichment/go_enrichment.panels.rds")
stats <- file.path(comparison_plots, "genome_stats/genome_stats_table.tsv")
need(compare_results, go, stats)
run(file.path(comparison_plots, "scripts/orthology_upset.R"), compare_results, panel("orthology_top12"), "12")
run("shared/scripts/figures/genome_comparison.R", compare_results,
    other("genome_comparison"), other("genome_comparison_with_table"), panel("orthology_top12.rds"), go, stats)

## ---- ADMIXTURE and mitogenome tree

admixture <- file.path(introgression_plots, "pca_admixture/pca_admixture.panels.rds")
mito_tree <- file.path(introgression_plots, "mitogenome/mitogenome.rds")
need(admixture, mito_tree)
run("shared/scripts/figures/admixture_mitogenome.R", other("admixture_mitogenome"), admixture, mito_tree)

message("figures written to ", normalizePath("shared/figures"))
