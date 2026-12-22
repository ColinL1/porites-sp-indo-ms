#!/usr/bin/env Rscript
# Quartet support, tanglegram and Robinson-Foulds distance of a taxon set.
# usage: plot_trees.R <astral .tre> <concat .treefile> <outgroup> <prefix>
suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
astral_file <- args[1]
concat_file <- args[2]
outgroup    <- args[3]
prefix      <- args[4]

col_quartets   <- c("#2a78d6", "#eb6834", "#1baf7a")   # q1, q2, q3
col_discordant <- "#c8312b"
col_new        <- "#6a3d9a"
genera         <- c(P = "Porites", A = "Acropora")

## ---- functions

# The new genome is the tip without an accession
is_new <- function(tip) !grepl("_GC[AF]_", tip)

# "Plobata1_GCA_973946955.1" -> "Porites lobata 1 (GCA_973946955.1)"; "Porites_sp_indonesia" -> "Porites sp. Indonesia"
pretty_tip <- function(tip, accession = TRUE) {
  m <- regmatches(tip, regexec("^([A-Z])([a-z]+)([0-9]*)_(GC[AF]_[0-9.]+)$", tip))[[1]]
  if (length(m)) {
    number <- if (m[4] == "") "" else paste0(" ", m[4])
    suffix <- if (accession) sprintf(" (%s)", m[5]) else ""
    return(paste0(genera[[m[2]]], " ", m[3], number, suffix))
  }
  words <- strsplit(tip, "_")[[1]]
  rest  <- words[-1][!tolower(words[-1]) %in% c("sp", "nov")]
  rest  <- paste0(toupper(substring(rest, 1, 1)), substring(rest, 2), collapse = " ")
  sprintf("%s sp. %s", words[1], rest)
}

# Number after "key=" in an ASTRAL node label
node_value <- function(label, key) {
  m <- regmatches(label, regexpr(paste0("\\b", key, "=[0-9.eE+-]+"), label))
  if (length(m) == 0) NA_real_ else as.numeric(sub(".*=", "", m))
}

# Tip names below each internal node, as one string per node
clades <- function(tree) {
  sapply(prop.part(tree), function(i) paste(sort(tree$tip.label[i]), collapse = ","))
}

# Node labels named by clade
supports <- function(tree) {
  labels <- c(tree$node.label, rep("", Nnode(tree)))[seq_len(Nnode(tree))]
  setNames(labels, clades(tree))
}

internal_nodes <- function(tree) (Ntip(tree) + 1):(Ntip(tree) + Nnode(tree))

reroot <- function(tree) {
  tree <- root(tree, outgroup, resolve.root = TRUE)
  tree$node.label <- NULL
  tree
}

save_plot <- function(stem, width, height, draw) {
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height)
  draw()
  invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo")
  draw()
  invisible(dev.off())
}

## ---- input

astral <- read.tree(astral_file)
concat <- read.tree(concat_file)
support_astral <- supports(astral)
support_concat <- supports(concat)

## ---- quartet support

tree <- ladderize(reroot(astral), right = FALSE)
tree_clades <- clades(tree)
node_labels <- unname(support_astral[tree_clades])

quartets <- t(sapply(node_labels, function(l) {
  c(q1 = node_value(l, "q1"), q2 = node_value(l, "q2"), q3 = node_value(l, "q3"))
}))
pp <- sapply(node_labels, node_value, key = "localPP")

has_data    <- complete.cases(quartets)
quartets    <- quartets[has_data, , drop = FALSE]
pp          <- pp[has_data]
pie_nodes   <- internal_nodes(tree)[has_data]
q1_text     <- sprintf("q1 %.2f", quartets[, "q1"])
branch_text <- ifelse(pp < 0.995, sprintf("PP %.2f\n%s", pp, q1_text), q1_text)

tip_colour     <- ifelse(is_new(tree$tip.label), col_new, "black")
tree$tip.label <- sapply(tree$tip.label, pretty_tip)

draw_quartets <- function() {
  par(mar = c(2.4, 0.5, 0.5, 0.5))
  plot(tree, use.edge.length = FALSE, cex = 0.95, label.offset = 0.15, edge.width = 1.8, font = 3,
       underscore = TRUE, tip.color = tip_colour, align.tip.label = 3)
  nodelabels(node = pie_nodes, pie = quartets, piecol = col_quartets, cex = 0.8)

  # text above each branch, ending left of the pie
  coords     <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  pie_radius <- 0.8 * diff(par("usr")[1:2]) / 50
  text(coords$xx[pie_nodes] - 1.6 * pie_radius, coords$yy[pie_nodes] + 0.12, branch_text,
       adj = c(1, 0), cex = 0.82, col = "grey15")

  legend("bottom", inset = c(0, -0.3 / par("pin")[2]), xpd = NA, horiz = TRUE, bty = "n", cex = 0.85,
         pch = 22, pt.cex = 1.7, pt.bg = col_quartets,
         legend = c("Main topology (q1)", "First alternative (q2)", "Second alternative (q3)"))
}
save_plot(paste0(prefix, "_astral_quartets"), width = 12, height = 0.5 * Ntip(tree) + 1, draw_quartets)

write.table(data.frame(node = pie_nodes, clade = tree_clades[has_data], round(quartets, 4)),
            paste0(prefix, "_astral_quartets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- Robinson-Foulds distance

left  <- reroot(astral)
right <- reroot(concat)
left$edge.length  <- NULL
right$edge.length <- NULL

rf        <- RF.dist(left, right, normalize = TRUE)
rf_splits <- RF.dist(left, right)
writeLines(sprintf("normalised_RF\t%s", rf), paste0(prefix, "_rf.tsv"))

## ---- tanglegram

facing <- cophylo(left, right, rotate = TRUE, print = FALSE)
left   <- facing$trees[[1]]
right  <- facing$trees[[2]]
n_tips <- Ntip(left)

clades_left  <- clades(left)
clades_right <- clades(right)
nodes_left   <- internal_nodes(left)
nodes_right  <- internal_nodes(right)
only_left    <- !(clades_left %in% clades_right)
only_right   <- !(clades_right %in% clades_left)
pp_left      <- sapply(support_astral[clades_left], node_value, key = "localPP")
text_right   <- support_concat[clades_right]

# support is printed on discordant branches and where it is below the maximum
show_left  <- which(only_left | (!is.na(pp_left) & pp_left < 0.995))
show_right <- which(!is.na(text_right) & nzchar(text_right) & (only_right | text_right != "100/100"))

for (i in 1:2) {
  facing$trees[[i]]$tip.label <- sapply(facing$trees[[i]]$tip.label, pretty_tip, accession = FALSE)
}
facing$assoc <- apply(facing$assoc, 2, function(x) sapply(x, pretty_tip, accession = FALSE))

tree_share <- 0.45   # part of the width taken by each tree and its labels
edge_colour <- function(tree, discordant_nodes) {
  ifelse(tree$edge[, 2] %in% discordant_nodes, col_discordant, "black")
}

draw_tanglegram <- function() {
  plot(facing, part = tree_share, fsize = 0.9, ftype = "i", pts = FALSE, lwd = 2, mar = c(2.2, 0.5, 1.6, 0.5),
       link.type = "curved", link.lty = "solid", link.lwd = 1, link.col = make.transparent("grey40", 0.6),
       edge.col = list(left = edge_colour(left, nodes_left[only_left]),
                       right = edge_colour(right, nodes_right[only_right])))

  if (length(show_left)) {
    nodelabels.cophylo(sprintf("PP %.2f", pp_left[show_left]), nodes_left[show_left], which = "left",
                       frame = "none", adj = c(-0.12, 0.5), cex = 0.82, col = "grey15")
  }
  if (length(show_right)) {
    nodelabels.cophylo(text_right[show_right], nodes_right[show_right], which = "right",
                       frame = "none", adj = c(1.12, 0.5), cex = 0.82, col = "grey15")
  }

  # name of the new genome, printed again in its colour
  coords <- get("last_plot.cophylo", envir = .PlotPhyloEnv)
  new_left  <- which(is_new(left$tip.label))
  new_right <- which(is_new(right$tip.label))
  text(tree_share - 0.5, coords[[1]]$yy[new_left], facing$trees[[1]]$tip.label[new_left],
       pos = 2, offset = 0, cex = 0.9, font = 3, col = col_new)
  text(0.5 - tree_share, coords[[2]]$yy[new_right], facing$trees[[2]]$tip.label[new_right],
       pos = 4, offset = 0, cex = 0.9, font = 3, col = col_new)

  mtext("ASTRAL-IV", side = 3, line = 0.2, adj = 0.02, font = 2, cex = 0.95)
  mtext("Concatenated ML", side = 3, line = 0.2, adj = 0.98, font = 2, cex = 0.95)
  legend("bottom", inset = c(0, -0.3 / par("pin")[2]), xpd = NA, bty = "n", cex = 0.85, lwd = 2,
         col = col_discordant, seg.len = 2, legend = "Discordant branch")
}
save_plot(paste0(prefix, "_tanglegram"), width = 14, height = 0.5 * n_tips + 1.2, draw_tanglegram)

## ---- description of the plots

pretty_clade <- function(clade) {
  paste(sapply(strsplit(clade, ",")[[1]], pretty_tip, accession = FALSE), collapse = ", ")
}
discordant_rows <- c(
  sprintf("| ASTRAL-IV | %s | local PP %.2f |", sapply(clades_left[only_left], pretty_clade), pp_left[only_left]),
  sprintf("| Concatenated ML | %s | SH-aLRT/UFBoot %s |", sapply(clades_right[only_right], pretty_clade),
          text_right[only_right]))

writeLines(c(
  sprintf("# Species-tree plots, %s set", prefix), "",
  sprintf("%d genomes, rooted on %s. The new assembly is %s, shown in purple.",
          n_tips, pretty_tip(outgroup), pretty_tip(left$tip.label[is_new(left$tip.label)])), "",
  sprintf("## %s_astral_quartets (.pdf, .png)", prefix), "",
  "ASTRAL-IV species tree from the BUSCO single-copy gene trees, drawn as a cladogram (no branch lengths).",
  "Pies: share of gene-tree quartets supporting the main topology of each branch (q1, blue) and the two",
  "alternatives (q2, orange; q3, green). Each node is labelled with q1; the local posterior probability (PP)",
  sprintf("is added where it is below 1. Values per clade are in %s_astral_quartets.tsv.", prefix), "",
  sprintf("## %s_tanglegram (.pdf, .png)", prefix), "",
  "ASTRAL-IV species tree (left) against the partitioned concatenated ML tree from IQ-TREE (right), both as",
  "cladograms, with nodes rotated to minimise crossing links. Red: discordant branches, i.e. branches leading",
  "to clades absent from the other tree. Support values are given on every red branch and on any branch below maximal support:",
  "local PP on the left, SH-aLRT (%) / ultrafast bootstrap (%) on the right; all other branches have",
  "local PP >= 0.99 and 100/100.", "",
  sprintf("Normalised Robinson-Foulds distance: %.2f (%d of %d splits differ; also in %s_rf.tsv).",
          rf, as.integer(rf_splits), 2L * (n_tips - 3L), prefix), "",
  "Clades present in one tree only:", "",
  "| Tree | Clade | Support |", "|---|---|---|", discordant_rows),
  paste0(prefix, "_plots_notes.md"))
