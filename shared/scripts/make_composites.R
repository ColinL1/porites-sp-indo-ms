#!/usr/bin/env Rscript
# Every multi-panel figure, from the panels made by the figure commands of each README, into shared/plots/.
# usage: make_composites.R
# env: r_env_DESeq2
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(script_dir, "..", ".."))   # repository root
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

out   <- function(name) file.path("shared/plots", name)
parts <- function(name) file.path("shared/plots/parts", name)   # panels used only in these figures
dir.create("shared/plots/parts", recursive = TRUE, showWarnings = FALSE)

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

## ---- 1: genome assembly

assembly_composite <- "shared/scripts/assembly_composite.R"
photo   <- "data/20230907_ID_GA_Por_15_P9073419 (1).jpeg"
snail   <- file.path(assembly_plots, "btk/snail.png")
kmer    <- file.path(assembly_plots, "kmer_spectrum/genomescope_all_reads_v1.1_noheader/transformed_linear_plot.png")
network <- file.path(hellberg_plots, "pofad_network/pofad_network_all.rds")
need(photo, snail, kmer, network)

run(assembly_composite, "photo",   shQuote(photo), snail, out("composite_1a"))
run(assembly_composite, "network", snail, network,        out("composite_1b"))
run(assembly_composite, "kmer",    kmer, "none", snail,   out("composite_1c"))

## ---- 3: species tree, large set

tree_composite    <- "shared/scripts/species_tree_composite.R"
tanglegram        <- file.path(tree_plots, "scripts/tanglegram.R")
astral_quartets   <- file.path(tree_plots, "scripts/astral_quartets.R")
concat_phylogram  <- file.path(tree_plots, "scripts/concat_phylogram.R")
astral_tree       <- file.path(tree_results, "06_astral/large/large_astral.tre")
concat_tree       <- file.path(tree_results, "04_concat/large/large_concat.treefile")
tanglegram_large  <- file.path(tree_plots, "tanglegram/tanglegram_large.rds")
quartets_large    <- file.path(tree_plots, "astral_quartets/astral_quartets_large.rds")
need(astral_tree, concat_tree, tanglegram_large, quartets_large)

# panels
run(tanglegram, astral_tree, concat_tree, tree_outgroup, parts("tanglegram_phylo_large"), "phylogram")
run(astral_quartets, astral_tree, tree_outgroup, parts("astral_quartets_narrow_large"), "1.5", "pp_only")
run(concat_phylogram, concat_tree, tree_outgroup, parts("concat_phylogram_narrow_large"), "1.5")

# 3a: ASTRAL tree with quartet pies against the concatenated phylogram
run(tanglegram, astral_tree, concat_tree, tree_outgroup, out("composite_3a"), "phylogram", "quartets")

# 3b: tanglegram with phylogram, quartet tree; 3c: tanglegram, narrow quartet tree, narrow phylogram
run(tree_composite, out("composite_3b"), parts("tanglegram_phylo_large.rds"), quartets_large)
run(tree_composite, out("composite_3c"), tanglegram_large, parts("astral_quartets_narrow_large.rds"),
    parts("concat_phylogram_narrow_large.rds"))

# 3d, 3e: POFAD network with and without header, over 3a
network_layout <- file.path(hellberg_plots, "pofad_network/pofad_network_all")
need(paste0(network_layout, ".nodes.tsv"))
run(file.path(hellberg_plots, "scripts/pofad_network.R"), network_layout,
    file.path(hellberg_results, "06_pofad/all_loci/all_loci/pofad_individuals.tsv"),
    parts("pofad_network_rot"), "-40", "bottomright", "2")

network_plot <- readRDS(parts("pofad_network_rot.rds"))
panel_width  <- 7.5 - 0.2                                                  # page width minus the panel letter
free_height  <- 10 - readRDS(out("composite_3a.rds"))$height - 0.15        # page height minus 3a and the gap
network_panel <- list(plot   = network_plot + theme(plot.margin = margin(4, 4, 4, 0.4 * 72)),
                      width  = panel_width,
                      height = min(panel_width * attr(network_plot, "aspect"), free_height))
saveRDS(c(network_panel, header = "POFAD NeighborNet", header_x = 0.09), parts("pofad_network_panel.rds"))
saveRDS(network_panel, parts("pofad_network_panel_noheader.rds"))
run(tree_composite, out("composite_3d"), parts("pofad_network_panel.rds"), out("composite_3a.rds"))
run(tree_composite, out("composite_3e"), parts("pofad_network_panel_noheader.rds"), out("composite_3a.rds"))

## ---- 4: introgression

ancestry <- file.path(introgression_plots, "ancestry_painting/ancestry_painting.rds")
twisst   <- file.path(introgression_plots, "twisst/twisst.panels.rds")
need(ancestry, twisst)
run("shared/scripts/introgression_composite.R", out("composite_4"), ancestry, twisst)

## ---- 5: genome comparison, without and with the statistics table

go    <- file.path(comparison_plots, "go_enrichment/go_enrichment.panels.rds")
stats <- file.path(comparison_plots, "genome_stats/genome_stats_table.tsv")
need(compare_results, go, stats)
run(file.path(comparison_plots, "scripts/orthology_upset.R"), compare_results, parts("orthology_top12"), "12")
run("shared/scripts/comparison_composite.R", compare_results, out("composite_5a"), out("composite_5b"),
    parts("orthology_top12.rds"), go, stats)

## ---- S1: ADMIXTURE and mitogenome tree

admixture <- file.path(introgression_plots, "pca_admixture/pca_admixture.panels.rds")
mito_tree <- file.path(introgression_plots, "mitogenome/mitogenome.rds")
need(admixture, mito_tree)
run("shared/scripts/introgression_supplement.R", out("composite_S1"), admixture, mito_tree)

message("figures written to ", normalizePath("shared/plots"))
