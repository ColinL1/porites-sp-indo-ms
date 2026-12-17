#!/usr/bin/env Rscript
# NeighborNet of the POFAD distances (Hellberg et al. 2016 Fig. 3 / Appendix S4 style; phangorn instead of
# SplitsTree), PDF and 300 dpi PNG, tips coloured by species, the new assembly in purple.
#   pofad_network_all     every individual
#   pofad_network_core    without the outgroup species (as Fig. 3 left out the most divergent taxa)
# usage: plot_network.R <name> <pofad_standardized.tsv> <pofad_individuals.tsv> <outgroup species, comma-separated>
#                       [set: all_loci | without_<loci>]
suppressPackageStartupMessages({ library(ape); library(phangorn) })

args <- commandArgs(trailingOnly = TRUE)
name <- args[1]; mat_file <- args[2]; ind_file <- args[3]; outgroup <- strsplit(args[4], ",")[[1]]
set <- if (length(args) > 4) args[5] else "all_loci"
loci_note <- if (startsWith(set, "without_")) paste("without", gsub("_", ", ", sub("^without_", "", set))) else "all loci"

col_new <- "#6a3d9a"
m <- as.matrix(read.delim(mat_file, row.names = 1, check.names = FALSE))
ind <- read.delim(ind_file, colClasses = "character")
sp <- setNames(ind$species, ind$individual)
# fixed, well separated colour per species (purple kept for the target); others from Okabe-Ito / Tableau
fixed <- c(lobata = "#0072B2", lutea = "#E69F00", compressa = "#009E73", evermanni = "#D55E00",
           annae = "#CC79A7", duerdeni = "#8C6D1F", rus = "#56B4E9", monticulosa = "#2F4F4F",
           randalli = "#7F7F7F", lichen = "#A6A6A6", brighami = "#8C564B")
all_sp <- sort(setdiff(unique(ind$species), "target"))
extra <- setdiff(all_sp, names(fixed))
sp_col <- c(fixed, setNames(hcl.colors(max(1, length(extra)), "Dark 3")[seq_along(extra)], extra))
pretty_name <- function(x) {
  w <- strsplit(x, "_")[[1]]; rest <- w[-1][!tolower(w[-1]) %in% c("sp", "nov")]
  sprintf("%s sp. %s", w[1], paste0(toupper(substring(rest, 1, 1)), substring(rest, 2), collapse = " "))
}
save_plot <- function(stem, width, height, draw) {
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height); draw(); invisible(dev.off())
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 300, type = "cairo"); draw(); invisible(dev.off())
}

# Network drawn from phangorn's 2D layout. Individuals at the same point (distance 0) share one label; labels start
# just outward of their tip, crowded ones move a little further out along their direction, then apart vertically;
# the plot area is fitted to points and labels together; legend in a strip below.
halo_text <- function(x, y, lab, col, cex, font) {
  for (a in seq(0, 2 * pi, length.out = 13)[-13])
    text(x + cos(a) * strwidth("x", cex = cex) * 0.18, y + sin(a) * strheight("x", cex = cex) * 0.18, lab,
         col = "white", cex = cex, font = font)
  text(x, y, lab, col = col, cex = cex, font = font)
}
draw_net <- function(keep, title) {
  set.seed(1)
  nn <- neighborNet(as.dist(m[keep, keep]))
  xy <- phangorn:::coords(nn, dim = "2D")
  tips <- nn$tip.label; n <- length(tips)
  is_new <- tips == name
  lab1 <- ifelse(is_new, pretty_name(name), sub("^[a-z]+_", "", tips))
  key <- paste(round(xy[1:n, 1], 6), round(xy[1:n, 2], 6), ifelse(is_new, "target", sp[tips]))
  grp <- split(seq_len(n), key)
  L <- data.frame(tip = sapply(grp, `[`, 1), text = sapply(grp, function(i) paste(lab1[i], collapse = ", ")))
  L$new <- is_new[L$tip]
  L$col <- ifelse(L$new, col_new, sp_col[sp[tips[L$tip]]])
  used <- sort(unique(sp[tips[!is_new]]))
  rx0 <- range(xy[, 1]); ry0 <- range(xy[, 2]); span <- max(diff(rx0), diff(ry0))
  ratio <- (diff(ry0) + 0.12 * span) / (diff(rx0) + 0.40 * span)
  cen <- colMeans(xy)
  d <- sweep(xy[L$tip, , drop = FALSE], 2, cen); d <- d / pmax(sqrt(rowSums(d^2)), 1e-9)
  side <- ifelse(d[, 1] >= 0, 1, -1)
  ax <- xy[L$tip, 1]; ay <- xy[L$tip, 2]
  cex <- ifelse(L$new, 0.8, 0.6); font <- ifelse(L$new, 4, 3)

  place <- function() {          # label positions in the current user coordinates
    w <- strwidth(L$text, cex = cex, font = 3) + strwidth("m", cex = 0.5)
    h <- strheight("Mg", cex = 0.6) * 1.3
    off <- 0.015 * span
    t <- rep(off, nrow(L))
    pos <- function() list(x = ax + d[, 1] * t + side * w / 2, y = ay + d[, 2] * t)
    for (it in 1:200) {
      p <- pos(); moved <- FALSE
      for (i in seq_len(nrow(L) - 1)) for (j in (i + 1):nrow(L))
        if ((w[i] + w[j]) / 2 - abs(p$x[i] - p$x[j]) > 0 && h - abs(p$y[i] - p$y[j]) > 0) {
          k <- if (t[i] <= t[j]) i else j
          if (t[k] < 0.06 * span) { t[k] <- t[k] + 0.2 * h; moved <- TRUE; p <- pos() }
        }
      if (!moved) break
    }
    p <- pos(); cx <- p$x; cy <- p$y
    for (it in 1:400) {
      moved <- FALSE
      for (i in seq_len(nrow(L) - 1)) for (j in (i + 1):nrow(L)) {
        ox <- (w[i] + w[j]) / 2 - abs(cx[i] - cx[j]); oy <- h - abs(cy[i] - cy[j])
        if (ox > 0 && oy > 0) {
          s <- if (cy[i] == cy[j]) c(-1, 1)[1 + (i < j)] else sign(cy[i] - cy[j])
          cy[i] <- cy[i] + s * oy / 2 * 1.05; cy[j] <- cy[j] - s * oy / 2 * 1.05; moved <- TRUE
        }
      }
      if (!moved) break
    }
    list(cx = cx, cy = cy, w = w, h = h, off = off)
  }
  f <- function() {
    leg <- 0.8 / par("din")[2]     # legend strip: 0.8 inch at the bottom
    par(fig = c(0, 1, leg, 1), mar = c(0.2, 0.2, 1.8, 0.2))
    plot.new()
    xl <- rx0 + c(-0.2, 0.2) * span; yl <- ry0 + c(-0.06, 0.06) * span
    for (pass in 1:4) {          # fit the plot area to points + labels (label sizes depend on the area)
      plot.window(xl, yl, asp = 1)
      P <- place()
      xl <- range(xy[, 1], P$cx - P$w / 2, P$cx + P$w / 2) + c(-1, 1) * 0.01 * span
      yl <- range(xy[, 2], P$cy - P$h / 2, P$cy + P$h / 2) + c(-1, 1) * 0.01 * span
    }
    plot.window(xl, yl, asp = 1)
    P <- place()
    segments(xy[nn$edge[, 1], 1], xy[nn$edge[, 1], 2], xy[nn$edge[, 2], 1], xy[nn$edge[, 2], 2],
             col = "grey40", lwd = 0.6)
    sx <- P$cx - side * P$w / 2
    far <- sqrt((sx - ax)^2 + (P$cy - ay)^2) > 1.5 * P$off
    segments(ax[far], ay[far], sx[far], P$cy[far], col = "grey65", lwd = 0.4)
    points(ax, ay, pch = 16, cex = ifelse(L$new, 0.9, 0.5), col = L$col)
    halo_text(P$cx, P$cy, L$text, L$col, cex, font)
    title(title, adj = 0, cex.main = 0.85)
    par(fig = c(0, 1, 0, leg), mar = c(0, 0.2, 0, 0.2), new = TRUE); plot.new()
    legend("center", legend = c(paste0("P. ", used), pretty_name(name)), col = c(sp_col[used], col_new),
           text.col = c(sp_col[used], col_new), pch = 16, text.font = 3, bty = "n", cex = 0.75,
           ncol = min(6, ceiling((length(used) + 1) / 2)))
  }
  attr(f, "ratio") <- ratio
  f
}
save_net <- function(stem, draw) save_plot(stem, 10, min(12, max(5, 10 * attr(draw, "ratio") + 1.1)), draw)
all <- rownames(m)
save_net("pofad_network_all", draw_net(all,
  sprintf("POFAD NeighborNet, %d individuals, Hellberg et al. 2016 nuclear loci + target (%s)", length(all), loci_note)))
core <- all[!sp[all] %in% outgroup]
save_net("pofad_network_core", draw_net(core,
  sprintf("POFAD NeighborNet without %s (%d individuals; %s)", paste0("P. ", outgroup, collapse = ", "), length(core), loci_note)))
