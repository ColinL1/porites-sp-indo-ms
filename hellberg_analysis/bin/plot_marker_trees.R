#!/usr/bin/env Rscript
# Gene trees, rooted on the outgroup if it is monophyletic, else at the midpoint; support of at least 70 shown.
# usage: [TREE_OUTGROUP=<species,...>] [SUPPORT_NAME=<name>] plot_marker_trees.R <name> <references.tsv> <treefile>...
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
name       <- args[1]
meta       <- read.delim(args[2], colClasses = "character")
tree_files <- args[-(1:2)]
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
  tip_meta <- meta[match(tips, meta$id), ]

  labels <- ifelse(is_new, target_label(tips),
                   sprintf("P. %s  %s  %s %s", tip_meta$species, tips, source_names[tip_meta$source], tip_meta$allele))
  colours <- ifelse(is_new, col_new, col_species[tip_meta$species])
  title <- sprintf("%s gene tree (%d sequences; %s; %s >= %d)", locus, length(tips), rooted$root_text,
                   support_name, min_support)
  save_plot(paste0("gene_tree_", locus), width = 8, height = max(4, 0.12 * length(tips) + 1),
            function() draw_tree(rooted$tree, labels, colours, is_new, title))
}
