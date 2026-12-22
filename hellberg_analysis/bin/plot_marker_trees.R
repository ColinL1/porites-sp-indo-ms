#!/usr/bin/env Rscript
# Analysis plots of the marker trees (adapted from ../species_tree/bin/plot_trees.R): ape/phangorn, PDF and
# 300 dpi PNG, the new assembly in purple.
#   gene_tree_<locus>     gene tree, rooted on TREE_OUTGROUP (else midpoint); tips coloured by species, support >= 70 shown
# optional, not used by main.nf (NONE):
#   concat_tree           partitioned ML tree of the concatenated BPP loci (one tip per individual)
#   bpp_species_trees     best BPP A11 model of each replicate as a cladogram (merged species joined by +)
# usage: plot_marker_trees.R <name> <references.tsv> <concat.treefile|NONE> <bpp_species_trees.tsv|NONE>
#                            <gene .treefile> ...
suppressPackageStartupMessages({ library(ape); library(phangorn) })

args <- commandArgs(trailingOnly = TRUE)
name <- args[1]; meta_file <- args[2]; concat_file <- args[3]; bpp_file <- args[4]; gene_files <- args[-(1:4)]

col_new <- "#6a3d9a"; col_sup <- "grey30"
meta <- read.delim(meta_file, colClasses = "character")
all_sp <- sort(unique(meta$species))
sp_col <- setNames(hcl.colors(length(all_sp), "Dark 3"), all_sp)
src_short <- c(Prada2014 = "Prada", Prada2014_Dryad = "Prada Dryad", Hellberg2016 = "Hellberg")
# "Porites_sp_indonesia" -> "Porites sp. Indonesia" (as ../species_tree/bin/plot_trees.R); "<name>_h1" -> "... h1"
pretty_name <- function(x) {
  w <- strsplit(x, "_")[[1]]; rest <- w[-1][!tolower(w[-1]) %in% c("sp", "nov")]
  sprintf("%s sp. %s", w[1], paste0(toupper(substring(rest, 1, 1)), substring(rest, 2), collapse = " "))
}
new_label <- function(x) paste0(pretty_name(name), ifelse(startsWith(x, paste0(name, "_")),
                                                          paste0(" ", substring(x, nchar(name) + 2)), ""))

save_plot <- function(stem, width, height, draw) {
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height); draw(); invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo"); draw(); invisible(dev.off())
}
# optional (hellberg_analysis/main.nf): TREE_OUTGROUP = species to root on (midpoint if they are absent or not
# monophyletic), SUPPORT_NAME = name of the branch support in the titles
outgroup_sp <- strsplit(Sys.getenv("TREE_OUTGROUP"), ",")[[1]]
support_name <- Sys.getenv("SUPPORT_NAME", "UFBoot")
root_desc <- "midpoint root"
prep <- function(file) {
  tr <- read.tree(file)
  og <- if (length(outgroup_sp)) tr$tip.label[meta$species[match(tr$tip.label, meta$id)] %in% outgroup_sp] else character()
  root_desc <<- "midpoint root"
  if (length(og) && length(og) < Ntip(tr) && is.monophyletic(unroot(tr), og)) {
    tr <- root(tr, og, resolve.root = TRUE, edgelabel = TRUE)
    root_desc <<- paste0("rooted on P. ", paste(outgroup_sp, collapse = " + "))
  } else if (Ntip(tr) > 2) tr <- midpoint(tr, node.labels = "support")
  ladderize(tr, right = FALSE)
}
draw_tree <- function(tr, labels, cols, title, bold) {
  n <- Ntip(tr); cex <- if (n > 150) 0.42 else if (n > 80) 0.55 else 0.7
  par(mar = c(2.5, 0.5, 2, 0.5))
  plot(tr, show.tip.label = FALSE, edge.width = 1, no.margin = FALSE, x.lim = c(0, 1.45 * max(node.depth.edgelength(tr))))
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  text(lp$xx[1:n] + 0.01 * diff(par("usr")[1:2]), lp$yy[1:n], labels, adj = c(0, 0.5), cex = cex, col = cols,
       font = ifelse(bold, 2, 3))
  sup <- suppressWarnings(as.numeric(tr$node.label))
  show <- which(!is.na(sup) & sup >= 70)
  if (length(show)) text(lp$xx[n + show], lp$yy[n + show], sup[show], adj = c(1.1, -0.3), cex = 0.8 * cex, col = col_sup)
  add.scale.bar(cex = 0.7)
  title(title, adj = 0, cex.main = 0.95)
}
height <- function(n) max(4, 0.12 * n + 1)

## 1. gene trees
for (f in gene_files) {
  locus <- sub("\\.treefile$", "", basename(f))
  tr <- prep(f)
  is_new <- startsWith(tr$tip.label, paste0(name, "_"))
  m <- meta[match(sub("^D_", "", tr$tip.label), meta$id), ]
  m2 <- meta[match(tr$tip.label, meta$id), ]
  m[is.na(m$id), ] <- m2[is.na(m$id), ]
  lab <- ifelse(is_new, new_label(tr$tip.label),
                sprintf("P. %s  %s  %s %s", m$species, tr$tip.label, src_short[m$source], m$allele))
  cols <- ifelse(is_new, col_new, ifelse(is.na(sp_col[m$species]), "black", sp_col[m$species]))
  save_plot(paste0("gene_tree_", locus), 8, height(Ntip(tr)), function()
    draw_tree(tr, lab, cols, sprintf("%s gene tree (%d sequences; %s; %s >= 70)", locus, Ntip(tr), root_desc, support_name), is_new))
}

## 2. concatenated tree
if (concat_file != "NONE") {
  tr <- prep(concat_file)
  sp <- sub("__.*", "", tr$tip.label); ind <- sub(".*?__", "", tr$tip.label)
  is_new <- sp == "target"
  lab <- ifelse(is_new, new_label(name), sprintf("P. %s  %s", sp, sub("^[A-Za-z]+[0-9]{4}_", "", ind)))
  cols <- ifelse(is_new, col_new, ifelse(is.na(sp_col[sp]), "black", sp_col[sp]))
  save_plot("concat_tree", 8, height(Ntip(tr)), function()
    draw_tree(tr, lab, cols, sprintf("Concatenated BPP loci, partitioned ML (%d individuals; midpoint root; UFBoot >= 70)",
                                     Ntip(tr)), is_new))
}

## 3. BPP species trees
bt <- if (bpp_file != "NONE") read.delim(bpp_file, colClasses = "character") else data.frame()
if (nrow(bt) > 0) {
  k <- nrow(bt)
  save_plot("bpp_species_trees", 5 * min(k, 2), 4.2 * ceiling(k / 2), function() {
    par(mfrow = c(ceiling(k / 2), min(k, 2)))
    for (i in seq_len(k)) {
      tr <- read.tree(text = bt$tree[i])
      is_new <- tr$tip.label == "target"
      # merged species: three names per line
      wrap <- function(l) { p <- strsplit(l, "+", fixed = TRUE)[[1]]
        paste(sapply(split(p, ceiling(seq_along(p) / 3)), paste, collapse = " + "), collapse = " +\n") }
      tr$tip.label <- ifelse(is_new, new_label(name), sapply(tr$tip.label, wrap))
      par(mar = c(0.5, 0.5, 2, 0.5))
      plot(tr, use.edge.length = FALSE, cex = 0.75, font = 3, tip.color = ifelse(is_new, col_new, "black"),
           x.lim = c(0, 2.1 * max(node.depth(tr))), y.lim = c(0.2, Ntip(tr) + 0.3), label.offset = 0.15,
           edge.width = 1.5)   # y.lim: room for a wrapped label at the bottom
      title(sprintf("%s: best model, posterior %.2f (%s species)", bt$replicate[i], as.numeric(bt$posterior[i]),
                    bt$n_species[i]), adj = 0, cex.main = 0.85)
    }
  })
}
