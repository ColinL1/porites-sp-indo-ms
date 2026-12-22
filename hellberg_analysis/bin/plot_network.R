#!/usr/bin/env Rscript
# NeighborNet of the POFAD distances with labelled individuals: all of them, and without the outgroup species ("core").
# usage: plot_network.R <name> <pofad_standardized.tsv> <pofad_individuals.tsv> <outgroup species, comma-separated>
#                       [set: all_loci or without_<loci>]
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
name        <- args[1]
distances   <- as.matrix(read.delim(args[2], row.names = 1, check.names = FALSE))
individuals <- read.delim(args[3], colClasses = "character")
outgroup    <- strsplit(args[4], ",")[[1]]
set         <- if (length(args) > 4) args[5] else "all_loci"

species_of <- setNames(individuals$species, individuals$individual)

col_new     <- "#6a3d9a"
col_species <- c(lobata = "#0072B2", lutea = "#E69F00", compressa = "#009E73", evermanni = "#D55E00",
                 annae = "#CC79A7", duerdeni = "#8C6D1F", rus = "#56B4E9", monticulosa = "#2F4F4F",
                 randalli = "#7F7F7F", lichen = "#A6A6A6", brighami = "#8C564B")
other_species <- setdiff(sort(unique(individuals$species)), c("target", names(col_species)))
col_species <- c(col_species, setNames(hcl.colors(max(1, length(other_species)), "Dark 3")[seq_along(other_species)],
                                       other_species))
legend_height <- 0.8   # inches

## ---- labels

# "Porites_sp_indonesia" -> "Porites sp. Indonesia"
pretty_name <- function(x) {
  words <- strsplit(x, "_")[[1]]
  rest  <- words[-1][!tolower(words[-1]) %in% c("sp", "nov")]
  rest  <- paste0(toupper(substring(rest, 1, 1)), substring(rest, 2), collapse = " ")
  sprintf("%s sp. %s", words[1], rest)
}

# one label per position in the network: individuals at the same point share it
network_labels <- function(tips, xy) {
  is_new <- tips == name
  text   <- ifelse(is_new, pretty_name(name), sub("^[a-z]+_", "", tips))
  tip_rows <- seq_along(tips)
  position <- paste(round(xy[tip_rows, 1], 6), round(xy[tip_rows, 2], 6), ifelse(is_new, "target", species_of[tips]))
  groups   <- split(tip_rows, position)
  first    <- vapply(groups, `[`, 1L, 1)
  data.frame(x = xy[first, 1], y = xy[first, 2],
             text = vapply(groups, function(i) paste(text[i], collapse = ", "), ""),
             is_new = is_new[first],
             colour = ifelse(is_new[first], col_new, col_species[species_of[tips[first]]]))
}

# overlap of the labels i and j in x and y, <= 0 if they are apart
label_overlap <- function(i, j, x, y, width, height) {
  c((width[i] + width[j]) / 2 - abs(x[i] - x[j]), height - abs(y[i] - y[j]))
}

# Label centres in the current plot: just outside the tip, crowded ones further out (at most 0.06 of the span), then
# apart vertically.
place_labels <- function(labels, outward, span) {
  width   <- strwidth(labels$text, cex = labels$cex, font = 3) + strwidth("m", cex = 0.5)
  height  <- strheight("Mg", cex = 0.6) * 1.3
  side    <- ifelse(outward[, 1] >= 0, 1, -1)
  gap     <- 0.015 * span
  shift   <- rep(gap, nrow(labels))
  pairs   <- combn(nrow(labels), 2)
  label_x <- function() labels$x + outward[, 1] * shift + side * width / 2
  label_y <- function() labels$y + outward[, 2] * shift

  for (round in 1:200) {
    moved <- FALSE
    for (p in seq_len(ncol(pairs))) {
      i <- pairs[1, p]
      j <- pairs[2, p]
      if (all(label_overlap(i, j, label_x(), label_y(), width, height) > 0)) {
        k <- if (shift[i] <= shift[j]) i else j
        if (shift[k] < 0.06 * span) {
          shift[k] <- shift[k] + 0.2 * height
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }

  x <- label_x()
  y <- label_y()
  for (round in 1:400) {
    moved <- FALSE
    for (p in seq_len(ncol(pairs))) {
      i <- pairs[1, p]
      j <- pairs[2, p]
      overlap <- label_overlap(i, j, x, y, width, height)
      if (all(overlap > 0)) {
        direction <- if (y[i] == y[j]) 1 else sign(y[i] - y[j])
        y[i] <- y[i] + direction * overlap[2] / 2 * 1.05
        y[j] <- y[j] - direction * overlap[2] / 2 * 1.05
        moved <- TRUE
      }
    }
    if (!moved) break
  }
  list(x = x, y = y, width = width, height = height, inner_x = x - side * width / 2, gap = gap)
}

# text with a white outline
halo_text <- function(x, y, labels, col, cex, font) {
  for (angle in seq(0, 2 * pi, length.out = 13)[-13]) {
    text(x + cos(angle) * strwidth("x", cex = cex) * 0.18, y + sin(angle) * strheight("x", cex = cex) * 0.18,
         labels, col = "white", cex = cex, font = font)
  }
  text(x, y, labels, col = col, cex = cex, font = font)
}

## ---- network

# network of the individuals `keep`: a function that draws it, and height / width of the plot
network_plot <- function(keep, title) {
  set.seed(1)
  net <- neighborNet(as.dist(distances[keep, keep]))
  xy  <- phangorn:::coords(net, dim = "2D")
  x_range <- range(xy[, 1])
  y_range <- range(xy[, 2])
  span    <- max(diff(x_range), diff(y_range))

  labels <- network_labels(net$tip.label, xy)
  labels$cex  <- ifelse(labels$is_new, 0.8, 0.6)
  labels$font <- ifelse(labels$is_new, 4, 3)
  outward <- sweep(cbind(labels$x, labels$y), 2, colMeans(xy))
  outward <- outward / pmax(sqrt(rowSums(outward^2)), 1e-9)
  shown_species <- sort(unique(species_of[setdiff(net$tip.label, name)]))

  draw_network <- function() {
    plot.new()
    # the plot area is fitted to points and labels; label sizes depend on it, so this is repeated
    x_lim <- x_range + c(-0.2, 0.2) * span
    y_lim <- y_range + c(-0.06, 0.06) * span
    for (pass in 1:4) {
      plot.window(x_lim, y_lim, asp = 1)
      placed <- place_labels(labels, outward, span)
      x_lim <- range(xy[, 1], placed$x - placed$width / 2, placed$x + placed$width / 2) + c(-1, 1) * 0.01 * span
      y_lim <- range(xy[, 2], placed$y - placed$height / 2, placed$y + placed$height / 2) + c(-1, 1) * 0.01 * span
    }
    plot.window(x_lim, y_lim, asp = 1)
    placed <- place_labels(labels, outward, span)

    from <- net$edge[, 1]
    to   <- net$edge[, 2]
    segments(xy[from, 1], xy[from, 2], xy[to, 1], xy[to, 2], col = "grey40", lwd = 0.6)
    far <- sqrt((placed$inner_x - labels$x)^2 + (placed$y - labels$y)^2) > 1.5 * placed$gap
    segments(labels$x[far], labels$y[far], placed$inner_x[far], placed$y[far], col = "grey65", lwd = 0.4)
    points(labels$x, labels$y, pch = 16, cex = ifelse(labels$is_new, 0.9, 0.5), col = labels$colour)
    halo_text(placed$x, placed$y, labels$text, labels$colour, labels$cex, labels$font)
    title(title, adj = 0, cex.main = 0.85)
  }

  draw_legend <- function() {
    plot.new()
    colours <- c(col_species[shown_species], col_new)
    legend("center", legend = c(paste0("P. ", shown_species), pretty_name(name)), col = colours, text.col = colours,
           pch = 16, text.font = 3, bty = "n", cex = 0.75, ncol = min(6, ceiling(length(colours) / 2)))
  }

  draw <- function() {
    legend_part <- legend_height / par("din")[2]
    par(fig = c(0, 1, legend_part, 1), mar = c(0.2, 0.2, 1.8, 0.2))
    draw_network()
    par(fig = c(0, 1, 0, legend_part), mar = c(0, 0.2, 0, 0.2), new = TRUE)
    draw_legend()
  }
  list(draw = draw, ratio = (diff(y_range) + 0.12 * span) / (diff(x_range) + 0.40 * span))
}

save_plot <- function(stem, plot) {
  width  <- 10
  height <- min(12, max(5, width * plot$ratio + 1.1))
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height)
  plot$draw()
  invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo")
  plot$draw()
  invisible(dev.off())
}

## ---- plots

loci_text <- if (startsWith(set, "without_")) {
  paste("without", gsub("_", ", ", sub("^without_", "", set)))
} else {
  "all loci"
}
all_individuals  <- rownames(distances)
core_individuals <- all_individuals[!species_of[all_individuals] %in% outgroup]

save_plot("pofad_network_all", network_plot(all_individuals, sprintf(
  "POFAD NeighborNet, %d individuals, Hellberg et al. 2016 nuclear loci + target (%s)",
  length(all_individuals), loci_text)))
save_plot("pofad_network_core", network_plot(core_individuals, sprintf(
  "POFAD NeighborNet without %s (%d individuals; %s)",
  paste0("P. ", outgroup, collapse = ", "), length(core_individuals), loci_text)))
