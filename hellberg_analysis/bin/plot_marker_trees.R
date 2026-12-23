#!/usr/bin/env Rscript
# Plots of the marker trees, as PDF and PNG; support of at least 70 shown.
#   gene_tree_<locus>   gene tree, rooted on the outgroup if it is monophyletic, else at the midpoint
#   concat_tree         tree of the concatenated loci, one tip per individual (NONE: not drawn)
#   bpp_species_trees   best BPP species tree of each replicate, merged species joined by + (NONE: not drawn)
# usage: [TREE_OUTGROUP=<species,...>] [SUPPORT_NAME=<name>] plot_marker_trees.R <name> <references.tsv>
#          <concat.treefile|NONE> <bpp_species_trees.tsv|NONE> [<gene treefile>...]
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
name       <- args[1]
meta       <- read.delim(args[2], colClasses = "character")
concat_file <- args[3]
bpp_file    <- args[4]
tree_files  <- args[-(1:4)]
outgroup     <- strsplit(Sys.getenv("TREE_OUTGROUP"), ",")[[1]]
support_name <- Sys.getenv("SUPPORT_NAME", "UFBoot")

min_support <- 70
col_new     <- "#6a3d9a"
col_support <- "grey30"
species     <- sort(unique(meta$species))
col_species <- setNames(hcl.colors(length(species), "Dark 3"), species)
source_names <- c(Prada2014 = "Prada", Prada2014_Dryad = "Prada Dryad", Hellberg2016 = "Hellberg")

## ---- labels

# "Porites_sp_indonesia" -> "Porites sp. Indonesia"
pretty_name <- function(x) {
  words <- strsplit(x, "_")[[1]]
  rest  <- words[-1][!tolower(words[-1]) %in% c("sp", "nov")]
  rest  <- paste0(toupper(substring(rest, 1, 1)), substring(rest, 2), collapse = " ")
  sprintf("%s sp. %s", words[1], rest)
}

# "<name>_h1" -> "Porites sp. Indonesia h1"
target_label <- function(tips) {
  allele <- ifelse(startsWith(tips, paste0(name, "_")), paste0(" ", substring(tips, nchar(name) + 2)), "")
  paste0(pretty_name(name), allele)
}

# species colour, black for species without one
species_colour <- function(x) ifelse(is.na(col_species[x]), "black", col_species[x])

## ---- trees

# rooted and ladderized tree, and a description of the root
read_rooted <- function(file) {
  tree <- read.tree(file)
  tip_species <- meta$species[match(tree$tip.label, meta$id)]
  root_tips   <- tree$tip.label[tip_species %in% outgroup]
  root_text   <- "midpoint root"
  if (length(root_tips) > 0 && length(root_tips) < Ntip(tree) && is.monophyletic(unroot(tree), root_tips)) {
    tree      <- root(tree, root_tips, resolve.root = TRUE, edgelabel = TRUE)
    root_text <- paste0("rooted on P. ", paste(outgroup, collapse = " + "))
  } else if (Ntip(tree) > 2) {
    tree <- midpoint(tree, node.labels = "support")
  }
  list(tree = ladderize(tree, right = FALSE), root_text = root_text)
}

draw_tree <- function(tree, labels, colours, bold, title) {
  n_tips <- Ntip(tree)
  cex <- if (n_tips > 150) 0.42 else if (n_tips > 80) 0.55 else 0.7
  par(mar = c(2.5, 0.5, 2, 0.5))
  plot(tree, show.tip.label = FALSE, edge.width = 1, no.margin = FALSE,
       x.lim = c(0, 1.45 * max(node.depth.edgelength(tree))))
  nodes <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  tips  <- seq_len(n_tips)
  text(nodes$xx[tips] + 0.01 * diff(par("usr")[1:2]), nodes$yy[tips], labels, adj = c(0, 0.5), cex = cex,
       col = colours, font = ifelse(bold, 2, 3))

  support <- suppressWarnings(as.numeric(tree$node.label))
  shown   <- which(!is.na(support) & support >= min_support)
  if (length(shown)) {
    text(nodes$xx[n_tips + shown], nodes$yy[n_tips + shown], support[shown], adj = c(1.1, -0.3),
         cex = 0.8 * cex, col = col_support)
  }
  add.scale.bar(cex = 0.7)
  title(title, adj = 0, cex.main = 0.95)
}

tree_height <- function(n_tips) max(4, 0.12 * n_tips + 1)

save_plot <- function(stem, width, height, draw) {
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height)
  draw()
  invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo")
  draw()
  invisible(dev.off())
}

## ---- one plot per locus

for (file in tree_files) {
  locus  <- sub("\\.treefile$", "", basename(file))
  rooted <- read_rooted(file)
  tips   <- rooted$tree$tip.label
  is_new <- startsWith(tips, paste0(name, "_"))
  row      <- match(sub("^D_", "", tips), meta$id)   # IDs with or without the D_ prefix
  tip_meta <- meta[ifelse(is.na(row), match(tips, meta$id), row), ]

  labels <- ifelse(is_new, target_label(tips),
                   sprintf("P. %s  %s  %s %s", tip_meta$species, tips, source_names[tip_meta$source], tip_meta$allele))
  colours <- ifelse(is_new, col_new, species_colour(tip_meta$species))
  title <- sprintf("%s gene tree (%d sequences; %s; %s >= %d)", locus, length(tips), rooted$root_text,
                   support_name, min_support)
  save_plot(paste0("gene_tree_", locus), width = 8, height = tree_height(length(tips)),
            function() draw_tree(rooted$tree, labels, colours, is_new, title))
}

## ---- concatenated tree

if (concat_file != "NONE") {
  tree <- read_rooted(concat_file)$tree
  tip_species <- sub("__.*", "", tree$tip.label)   # tips: <species>__<individual>
  individual  <- sub("^[A-Za-z]+[0-9]{4}_", "", sub(".*?__", "", tree$tip.label))
  is_new  <- tip_species == "target"
  labels  <- ifelse(is_new, target_label(name), sprintf("P. %s  %s", tip_species, individual))
  colours <- ifelse(is_new, col_new, species_colour(tip_species))
  title <- sprintf("Concatenated BPP loci, partitioned ML (%d individuals; midpoint root; UFBoot >= %d)",
                   Ntip(tree), min_support)
  save_plot("concat_tree", width = 8, height = tree_height(Ntip(tree)),
            function() draw_tree(tree, labels, colours, is_new, title))
}

## ---- BPP species trees

# "a+b+c+d" -> three names per line
wrap_merged <- function(label) {
  parts <- strsplit(label, "+", fixed = TRUE)[[1]]
  lines <- sapply(split(parts, ceiling(seq_along(parts) / 3)), paste, collapse = " + ")
  paste(lines, collapse = " +\n")
}

draw_bpp_tree <- function(replicate) {
  tree   <- read.tree(text = replicate$tree)
  is_new <- tree$tip.label == "target"
  tree$tip.label <- ifelse(is_new, target_label(name), sapply(tree$tip.label, wrap_merged))
  par(mar = c(0.5, 0.5, 2, 0.5))
  plot(tree, use.edge.length = FALSE, cex = 0.75, font = 3, tip.color = ifelse(is_new, col_new, "black"),
       x.lim = c(0, 2.1 * max(node.depth(tree))), y.lim = c(0.2, Ntip(tree) + 0.3), label.offset = 0.15,
       edge.width = 1.5)
  title(sprintf("%s: best model, posterior %.2f (%s species)", replicate$replicate, as.numeric(replicate$posterior),
                replicate$n_species), adj = 0, cex.main = 0.85)
}

replicates <- if (bpp_file != "NONE") read.delim(bpp_file, colClasses = "character") else data.frame()
if (nrow(replicates) > 0) {
  n_cols <- min(nrow(replicates), 2)
  n_rows <- ceiling(nrow(replicates) / 2)
  save_plot("bpp_species_trees", width = 5 * n_cols, height = 4.2 * n_rows, function() {
    par(mfrow = c(n_rows, n_cols))
    for (i in seq_len(nrow(replicates))) draw_bpp_tree(replicates[i, ])
  })
}
