#!/usr/bin/env Rscript
# Build every composite (multi-panel) figure of the manuscript into shared/plots/, numbered in manuscript order:
#   composite_1a-c     genome assembly (1a A colony photo, B snail; 1b A snail, B POFAD network of the Hellberg et al.
#                      2016 markers; 1c A k-mer spectrum, B snail)
#   (no composite 2; the marker network is panel B of composite_1b)
#   composite_3a-e     species tree, large set (3a merged, 3b phylogram in A, 3c A | B narrow | C narrow,
#                      3d/3e A the POFAD network (turned; 3d with a header) over B as 3a)
#   composite_4        introgression (A ancestry painting, B Twisst along the genome, C Twisst weights)
#   composite_5a, 5b   genome comparison (5b with the assembly/annotation table)
#   composite_S1       introgression supplement (A ADMIXTURE, B mitogenome tree)
# The composites glue panels saved by the figure scripts of each analysis (.rds, .png): run the commands in the READMEs first.
# Panels drawn only for a composite are drawn here, with the analysis scripts, into shared/plots/parts/.
# Exception: GenomeScope's plots (its container) are made with the commands in genome-assembly-annotation/README.md, including
# the taller-device fit used only by 1c.
# usage: Rscript shared/scripts/make_composites.R      (from any folder; env: conda env r_env_DESeq2)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(script_dir, "..", ".."))           # repository root: all paths below are relative to it

## ---------------------------------------------------------------- inputs (the output paths of the README commands)
asm   <- "genome-assembly-annotation/plots"
tree  <- "species_tree/plots"
intro <- "introgression/plots"
comp  <- "comparison/plots"
tree_res <- "species_tree/results/Porites_sp_v1_2"
fc_dir   <- "comparison/results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare"
outgroup <- "Amuricata_GCA_036669905.1"
out   <- "shared/plots"
parts <- file.path(out, "parts")
dir.create(parts, recursive = TRUE, showWarnings = FALSE)

# run one plot script with its own command line; stop at the first failure
run <- function(script, ...) {
  message("== ", script, " ", paste(c(...), collapse = " "))
  status <- system2(file.path(R.home("bin"), "Rscript"), c(script, ...))
  if (status != 0) stop(script, " failed (exit ", status, ")")
}
need <- function(...) {
  f <- c(...); miss <- f[!file.exists(f)]
  if (length(miss)) stop("missing (run the figure commands in that analysis's README first):\n  ", paste(miss, collapse = "\n  "))
}

## ---------------------------------------------------------------- 1. genome assembly
gs  <- file.path(asm, "kmer_spectrum/genomescope_all_reads_v1.1/transformed_linear_plot")
gs_noheader <- file.path(asm, "kmer_spectrum/genomescope_all_reads_v1.1_noheader/transformed_linear_plot.png")
snail <- file.path(asm, "btk/snail.png")
photo <- "data/20230907_ID_GA_Por_15_P9073419 (1).jpeg"
network <- "hellberg_analysis/plots/pofad_network/pofad_network_all.rds"
need(gs_noheader, snail, photo, network)
run("shared/scripts/assembly_composite.R", "photo", shQuote(photo), snail, file.path(out, "composite_1a"))
run("shared/scripts/assembly_composite.R", "network", snail, network, file.path(out, "composite_1b"))
run("shared/scripts/assembly_composite.R", "kmer", gs_noheader, "none", snail, file.path(out, "composite_1c"))

## ---------------------------------------------------------------- 3. species tree (large set)
astral <- file.path(tree_res, "06_astral/large/large_astral.tre")
concat <- file.path(tree_res, "04_concat/large/large_concat.treefile")
need(astral, concat, file.path(tree, "tanglegram/tanglegram_large.rds"), file.path(tree, "astral_quartets/astral_quartets_large.rds"))
# 3a: one panel, ASTRAL-IV cladogram with quartet pies against the concatenated phylogram
run(file.path(tree, "scripts/tanglegram.R"), astral, concat, outgroup, file.path(out, "composite_3a"), "phylogram", "quartets")
# composite-only panels: tanglegram with the concatenated tree as a phylogram; narrow quartet tree and phylogram
run(file.path(tree, "scripts/tanglegram.R"), astral, concat, outgroup, file.path(parts, "tanglegram_phylo_large"), "phylogram")
run(file.path(tree, "scripts/astral_quartets.R"), astral, outgroup, file.path(parts, "astral_quartets_narrow_large"), "1.5", "pp_only")
run(file.path(tree, "scripts/concat_phylogram.R"), concat, outgroup, file.path(parts, "concat_phylogram_narrow_large"), "1.5")
# 3b: A tanglegram (phylogram), B quartet tree; 3c: A tanglegram (cladograms), B narrow quartet tree, C narrow phylogram
run("shared/scripts/species_tree_composite.R", file.path(out, "composite_3b"),
    file.path(parts, "tanglegram_phylo_large.rds"), file.path(tree, "astral_quartets/astral_quartets_large.rds"))
run("shared/scripts/species_tree_composite.R", file.path(out, "composite_3c"), file.path(tree, "tanglegram/tanglegram_large.rds"),
    file.path(parts, "astral_quartets_narrow_large.rds"), file.path(parts, "concat_phylogram_narrow_large.rds"))
# 3d: A the POFAD network (turned 40 degrees clockwise: its widest, flattest orientation; legend in two columns at
# the bottom right), as large as the Letter page allows (10 in tall, gap 0.15 in) and centred on the page, above B as 3a
net_dir <- "hellberg_analysis/plots/pofad_network"
need(file.path(net_dir, "pofad_network_all.nodes.tsv"))
run("hellberg_analysis/plots/scripts/pofad_network.R", file.path(net_dir, "pofad_network_all"),
    "hellberg_analysis/hellberg/results/Porites_sp_v1_2/06_pofad/all_loci/all_loci/pofad_individuals.tsv",
    file.path(parts, "pofad_network_rot"), "-40", "bottomright", "2")
a3 <- readRDS(file.path(out, "composite_3a.rds")); net <- readRDS(file.path(parts, "pofad_network_rot.rds"))
net_h <- min((7.5 - 0.2) * attr(net, "aspect"), 10 - a3$height - 0.15)
# the panel spans the page width; the network (fixed aspect) is centred in it
# header in line with B's "ASTRAL-IV" (drawn by species_tree_composite.R); the network nudged right of centre by a
# left margin (0.4 in: 0.2 in right)
source("shared/scripts/setup.R")
net <- net + theme(plot.margin = margin(4, 4, 4, 0.4 * 72))
# 3d with the header, 3e without
saveRDS(list(plot = net, width = 7.5 - 0.2, height = net_h, header = "POFAD NeighborNet", header_x = 0.09),
        file.path(parts, "pofad_network_panel.rds"))
saveRDS(list(plot = net, width = 7.5 - 0.2, height = net_h), file.path(parts, "pofad_network_panel_noheader.rds"))
run("shared/scripts/species_tree_composite.R", file.path(out, "composite_3d"), file.path(parts, "pofad_network_panel.rds"),
    file.path(out, "composite_3a.rds"))
run("shared/scripts/species_tree_composite.R", file.path(out, "composite_3e"),
    file.path(parts, "pofad_network_panel_noheader.rds"), file.path(out, "composite_3a.rds"))

## ---------------------------------------------------------------- 4. introgression
ancestry <- file.path(intro, "ancestry_painting/ancestry_painting.rds")
twisst   <- file.path(intro, "twisst/twisst.panels.rds")
need(ancestry, twisst)
run("shared/scripts/introgression_composite.R", file.path(out, "composite_4"), ancestry, twisst)

## ---------------------------------------------------------------- 5. genome comparison
go    <- file.path(comp, "go_enrichment/go_enrichment.panels.rds")
stats <- file.path(comp, "genome_stats/genome_stats_table.tsv")
need(fc_dir, go, stats)
# composite-only panel: UpSet of the 12 largest combinations
run(file.path(comp, "scripts/orthology_upset.R"), fc_dir, file.path(parts, "orthology_top12"), "12")
run("shared/scripts/comparison_composite.R", fc_dir, file.path(out, "composite_5a"), file.path(out, "composite_5b"),
    file.path(parts, "orthology_top12.rds"), go, stats)

## ---------------------------------------------------------------- S1. introgression supplement
admixture <- file.path(intro, "pca_admixture/pca_admixture.panels.rds")
mito      <- file.path(intro, "mitogenome/mitogenome.rds")
need(admixture, mito)
run("shared/scripts/introgression_supplement.R", file.path(out, "composite_S1"), admixture, mito)

message("composites written to ", normalizePath(out))
