# Names, colours, font and plot functions of all figure scripts; every figure script sources this file.
# env: porites-sp-indo-ms
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(forcats)
  library(patchwork)
})

## ================================================================ names

new_genome       <- "Porites_sp_indonesia"   # ID of the new assembly in all pipelines
new_genome_label <- "P. sp. Indonesia"       # its name in figures and tables

# genome order in figures
porites     <- c(new_genome, "Porites_lobata", "Porites_lutea", "Porites_evermanni", "Porites_harrisoni")
outgroup    <- "Acropora_millepora"
all_genomes <- c(porites, outgroup)

# regular expressions of the text set in italics: "P. lobata", the "P." of "P. sp.", and genus names
italic_terms <- c("[A-Z]\\. (?!sp\\.)[a-z]+", "[A-Z]\\.(?= sp\\.)", "Porites", "Acropora")

## ================================================================ colours

col_new   <- "#6a3d9a"   # new assembly
col_other <- "#a3a29c"   # other genomes

ink       <- "#2b2b29"   # text and lines
ink_muted <- "#6b6b66"
grid_col  <- "#e6e5e1"
band      <- "#f6f5f2"   # shaded background

# diverging scale and sequential scale
col_under <- "#2a78d6"
col_mid   <- "#f0efec"
col_over  <- "#e34948"
seq_ramp  <- c("#f4f8fd", "#cfe0f6", "#94bdec", "#5596e0", "#2a78d6", "#1b56a0", "#123a6e")

# species trees: quartet support of the main topology (q1) and its alternatives, and branches that differ
col_quartet <- c(q1 = "#2a78d6", q2 = "#eb6834", q3 = "#1baf7a")
col_discord <- col_over

# mitogenome map
col_mito <- c(COX = "#2a78d6", ND = "#eb6834", CYTB = "#1baf7a", ATP = "#eda100", rRNA = "#e87ba4", tRNA = "#52514e")

# circular genome map
col_genome_rna <- c(tRNA = "#52514e", ncRNA = "#eb6834", rRNA = "#e87ba4")
col_repeat     <- c(classified = "#1baf7a", unclassified = col_other)
col_gc         <- "#2a78d6"
col_link       <- c(unplaced = col_other, between = "#eb6834", within = "#2a78d6")

# BlobToolKit phyla and k-mer spectrum
col_phylum <- c("#2a78d6", "#eb6834", "#1baf7a")
col_kmer   <- c(observed = "#94bdec", model = ink, unique = "#1baf7a", errors = "#eb6834")

# annotation: repeat classes, repeat coverage, RNA-seq support of gene models, OMArk categories
col_te_class <- c(DNA = "#2a78d6", LINE = "#eb6834", SINE = "#1baf7a", LTR = "#eda100", RC = "#e87ba4",
                  Unknown = col_other)
repeat_ramp  <- c("#f2fbf7", "#c6ecdc", "#8fd8bb", "#4fc196", "#1baf7a", "#138a5f", "#0c5f41")
col_evidence <- c(full = "#1b56a0", partial = "#5596e0", none = "#cfe0f6")
col_omark    <- c(Single = "#1b56a0", Duplicated = "#5596e0", Missing = "#cfe0f6",
                  Consistent = "#1b56a0", Inconsistent = "#eda100", Contamination = "#e34948", Unknown = col_other)

## ================================================================ sizes of the tree plots

tip_pt     <- 8              # tip labels
new_pt     <- tip_pt + 0.5   # tip label of the new genome
node_pt    <- 6.5            # node values
tree_tip_h <- 0.27           # inches per tip

## ================================================================ font

# PP Mori from shared/fonts/PP_Mori/ or installed on the system, else Arimo
fig_font <- "PP Mori"

sourced_files <- Filter(Negate(is.null), lapply(rev(sys.frames()), function(frame) frame$ofile))
setup_dir     <- if (length(sourced_files)) dirname(normalizePath(sourced_files[[1]])) else "shared/scripts"
fig_font_dir  <- file.path(setup_dir, "..", "fonts", "PP_Mori")

font_installed <- function(family) family %in% systemfonts::system_fonts()$family

if (length(list.files(fig_font_dir, pattern = "-Regular\\.(otf|ttf)$", ignore.case = TRUE)) == 0) {
  fig_font_dir <- NULL
  if (!font_installed(fig_font)) {
    fig_font <- "Arimo"
    message("PP Mori not found (shared/fonts/PP_Mori/): figures use Arimo",
            if (!font_installed(fig_font)) ", which is not installed either: system default font")
  }
}

# first font file in `dir` whose name matches `pattern`
font_file <- function(dir, pattern) {
  files <- list.files(path.expand(dir), pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0) stop("no font file matching ", pattern, " in ", dir)
  files[1]
}

fig_font_files <- if (is.null(fig_font_dir)) {
  list(plain      = systemfonts::match_fonts(fig_font)$path,
       italic     = systemfonts::match_fonts(fig_font, italic = TRUE)$path,
       bold       = systemfonts::match_fonts(fig_font, weight = "bold")$path,
       bolditalic = systemfonts::match_fonts(fig_font, italic = TRUE, weight = "bold")$path)
} else {
  list(plain      = font_file(fig_font_dir, "-Regular\\.(otf|ttf)$"),
       italic     = font_file(fig_font_dir, "-(Regular)?Italic\\.(otf|ttf)$"),
       bold       = font_file(fig_font_dir, "-(Semi)?Bold\\.(otf|ttf)$"),
       bolditalic = font_file(fig_font_dir, "-(Semi)?BoldItalic\\.(otf|ttf)$"))
}

# the font under its own name, and as "sans" for text without a family
register_family <- function(family) do.call(systemfonts::register_font, c(list(family), fig_font_files))
if (!font_installed(fig_font) && !fig_font %in% systemfonts::registry_fonts()$family) register_family(fig_font)
if (!"sans" %in% systemfonts::registry_fonts()$family) register_family("sans")

## ================================================================ labels

# "Porites_lobata" -> "P. lobata"; the new genome -> new_genome_label
pretty_genome <- function(x) {
  words <- str_split_fixed(x, "_", 2)
  ifelse(x == new_genome, new_genome_label, paste0(substr(words[, 1], 1, 1), ". ", words[, 2]))
}
genome_lab <- setNames(pretty_genome(all_genomes), all_genomes)

italic_regex <- paste0("(", paste(italic_terms, collapse = "|"), ")")

pm_quote <- function(x) paste0('"', gsub('(["\\\\])', "\\\\\\1", x), '"')

# one line of text -> plotmath with the italic terms in italics
plotmath_line <- function(text) {
  hits <- str_locate_all(text, italic_regex)[[1]]
  if (nrow(hits) == 0) return(pm_quote(text))
  parts <- character()
  pos <- 1
  for (i in seq_len(nrow(hits))) {
    start <- hits[i, 1]
    end   <- hits[i, 2]
    if (start > pos) parts <- c(parts, pm_quote(substr(text, pos, start - 1)))
    parts <- c(parts, paste0("italic(", pm_quote(substr(text, start, end)), ")"))
    pos <- end + 1
  }
  if (pos <= nchar(text)) parts <- c(parts, pm_quote(substr(text, pos, nchar(text))))
  paste(parts, collapse = "*")
}

# one label -> plotmath; "\n" gives two lines
plotmath_label <- function(text) {
  lines <- str_split(text, "\n")[[1]]
  if (length(lines) == 1) return(plotmath_line(lines))
  paste0("atop(", plotmath_line(lines[1]), ",", plotmath_line(paste(lines[-1], collapse = " ")), ")")
}

# labels -> expressions, for scales and legend titles
label_expr <- function(labels) parse(text = vapply(as.character(labels), plotmath_label, ""))

# facet labeller with italics
labeller_italic <- function(labels) {
  labels[] <- lapply(labels, function(v) vapply(as.character(v), plotmath_label, ""))
  label_parsed(labels)
}

# Markdown: italic terms as *...*
md_label <- function(text) str_replace_all(text, italic_regex, "*\\1*")

## ================================================================ scales and theme

genome_axis_labels <- function(x) label_expr(genome_lab[x])
scale_x_genome <- function(...) scale_x_discrete(labels = genome_axis_labels, ...)
scale_y_genome <- function(genomes = NULL, ...) {
  if (is.null(genomes)) return(scale_y_discrete(labels = genome_axis_labels, ...))
  scale_y_discrete(limits = rev(genomes), labels = genome_axis_labels, ...)
}

theme_fig <- function(base_size = 9) {
  theme_minimal(base_size = base_size, base_family = fig_font) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink_muted),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold", hjust = 0, colour = ink),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.title = element_text(size = 8),
          legend.text = element_text(size = 7))
}

## ================================================================ arguments

# arguments of a figure script. Without any: the standard files of the analysis, as paths from its folder; `prefix` is
# the output, everything else with a "/" has to exist.
figure_args <- function(..., prefix, args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) > 0) return(args)
  setwd(file.path(script_dir, "..", ".."))
  inputs  <- c(...)
  missing <- inputs[grepl("/", inputs) & !file.exists(inputs)]
  if (length(missing) > 0) stop("not found, run the pipeline first: ", paste(missing, collapse = ", "), call. = FALSE)
  dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
  c(inputs, prefix)
}

## ================================================================ output

# fontconfig file that adds `font_dir` to the fonts of the system
fontconfig_with <- function(font_dir) {
  candidates <- c(Sys.getenv("FONTCONFIG_FILE"),
                  file.path(Sys.getenv("CONDA_PREFIX"), "etc", "fonts", "fonts.conf"),
                  "/etc/fonts/fonts.conf")
  system_conf <- candidates[nzchar(candidates) & file.exists(candidates)][1]
  conf <- tempfile(fileext = ".conf")
  writeLines(c('<?xml version="1.0"?>',
               '<!DOCTYPE fontconfig SYSTEM "fonts.dtd">',
               "<fontconfig>",
               sprintf('  <include ignore_missing="yes">%s</include>', system_conf),
               sprintf("  <dir>%s</dir>", normalizePath(font_dir)),
               "</fontconfig>"), conf)
  conf
}

# <prefix>.png (300 dpi) and <prefix>.pdf, sizes in inches. The PDF is drawn as SVG and converted with rsvg-convert,
# which keeps the letter spacing of small text (cairo_pdf rounds glyph positions).
save_fig <- function(fig, prefix, width, height) {
  ggsave(paste0(prefix, ".png"), fig, width = width, height = height, dpi = 300, bg = "white",
         device = ragg::agg_png, limitsize = FALSE)

  svg <- tempfile(fileext = ".svg")
  on.exit(unlink(svg))
  ggsave(svg, fig, width = width, height = height, device = svglite::svglite, bg = "white",
         system_fonts = list(sans = fig_font), limitsize = FALSE)
  # keep the spaces between plotmath pieces
  writeLines(sub("<svg ", "<svg xml:space='preserve' ", readLines(svg), fixed = TRUE), svg)

  env <- character()
  if (!is.null(fig_font_dir)) {
    conf <- fontconfig_with(fig_font_dir)
    on.exit(unlink(conf), add = TRUE)
    env <- paste0("FONTCONFIG_FILE=", conf)
  }
  rsvg <- Sys.which("rsvg-convert")
  if (!nzchar(rsvg)) stop("rsvg-convert not found (conda env porites-sp-indo-ms has it)")
  status <- system2(rsvg, c("-f", "pdf", "-o", shQuote(paste0(prefix, ".pdf")), shQuote(svg)), env = env,
                    stderr = FALSE)
  if (status != 0) stop("rsvg-convert failed for ", prefix)
}

## ================================================================ trees: reading

# "Plobata1_GCA_973946955.1" -> "P. lobata (GCA_973946955.1)"; the new genome -> new_genome_label
tree_tip_label <- function(x) {
  parts <- str_match(x, "^([A-Z])([a-z]+)[0-9]*_(GC[AF]_[0-9.]+)$")
  label <- sprintf("%s. %s (%s)", parts[, 2], parts[, 3], parts[, 4])
  ifelse(x == new_genome, new_genome_label, ifelse(is.na(parts[, 1]), x, label))
}

# tips below every internal node, as one string per node; with `outgroup`, clades that contain it are replaced by
# the other tips, so that the names match between differently rooted trees
tree_clades <- function(tree, outgroup = NULL) {
  vapply(ape::prop.part(tree), function(i) {
    tips <- tree$tip.label[i]
    if (!is.null(outgroup) && outgroup %in% tips) tips <- setdiff(tree$tip.label, tips)
    paste(sort(tips), collapse = ",")
  }, "")
}

# tree rooted on the outgroup and ladderized; node labels are matched by clade because rooting shifts them
read_tree_rooted <- function(file, outgroup) {
  tree <- ape::read.tree(file)
  node_labels <- c(tree$node.label, rep("", tree$Nnode))[seq_len(tree$Nnode)]
  support <- setNames(node_labels, tree_clades(tree, outgroup))
  tree <- ape::ladderize(ape::root(tree, outgroup, resolve.root = TRUE), right = FALSE)
  tree$node.label <- unname(support[tree_clades(tree, outgroup)])
  tree$node.label[is.na(tree$node.label)] <- ""
  tree
}

# number in an ASTRAL node label "[...;localPP=1;q1=0.43;...]"
astral_value <- function(label, key) {
  as.numeric(str_match(label, paste0("\\b", key, "=([0-9.eE+-]+)"))[, 2])
}

# shorten the path from the ingroup to the outgroup to (stem + og) x the ingroup depth; the real and drawn lengths
# are kept as attributes
shorten_outgroup <- function(tr, outgroup, stem = 0.08, og = 0.3) {
  og_tip    <- which(tr$tip.label == outgroup)
  og_edge   <- which(tr$edge[, 2] == og_tip)
  stem_edge <- which(tr$edge[, 1] == ape::Ntip(tr) + 1 & tr$edge[, 2] != og_tip)
  depth     <- max(ape::node.depth.edgelength(ape::drop.tip(tr, outgroup)))
  real      <- sum(tr$edge.length[c(og_edge, stem_edge)])
  tr$edge.length[stem_edge] <- stem * depth
  tr$edge.length[og_edge]   <- og * depth
  attr(tr, "crown_to_outgroup") <- real
  attr(tr, "drawn")             <- (stem + og) * depth
  attr(tr, "ingroup_depth")     <- depth
  tr
}

## ================================================================ trees: drawing

# plotmath tip labels, the new genome in bold
tip_expr <- function(lab, is_new) {
  expr <- vapply(lab, plotmath_label, "")
  bold <- sprintf("bold(%s)", gsub("italic(", "bolditalic(", expr, fixed = TRUE))
  ifelse(is_new, bold, expr)
}
tip_size <- function(is_new) ifelse(is_new, new_pt, tip_pt)

tree_height <- function(n_tip, extra = 0.3) n_tip * tree_tip_h + extra

# printed width in inches of the widest label at `size_pt`
label_width_in <- function(s, size_pt) {
  png_file <- tempfile(fileext = ".png")
  ragg::agg_png(png_file, width = 1, height = 1, units = "in", res = 72)
  on.exit({
    grDevices::dev.off()
    unlink(png_file)
  })
  width_of <- function(expr) {
    text <- grid::textGrob(expr, gp = grid::gpar(fontsize = size_pt, fontfamily = fig_font))
    grid::convertWidth(grid::grobWidth(text), "in", valueOnly = TRUE)
  }
  max(vapply(label_expr(s), width_of, 0))
}

# node coordinates: tips at y = 1..n in the order of the tree, x = depth
tree_layout <- function(tr, ...) {
  as_tibble(as.data.frame(ggtree::ggtree(tr, ladderize = FALSE, ...)$data))
}

# edges of a layout as segments: one vertical line per parent ("v") and one horizontal line into each node ("h"), in
# the colour of the node; coloured branches also get their half of the vertical line ("vc")
tree_edges <- function(d, colour = rep(ink, nrow(d))) {
  edges  <- d |> mutate(colour = colour) |> filter(node != parent)
  parent <- match(edges$parent, d$node)
  horizontal <- tibble(x = d$x[parent], xend = edges$x, y = edges$y, yend = edges$y,
                       colour = edges$colour, node = edges$node, part = "h")
  vertical <- edges |>
    mutate(px = d$x[parent], py = d$y[parent]) |>
    group_by(parent) |>
    summarise(x = first(px), y0 = min(y, first(py)), y1 = max(y, first(py)), .groups = "drop") |>
    transmute(x, xend = x, y = y0, yend = y1, colour = ink, node = parent, part = "v")
  vertical_coloured <- tibble(x = d$x[parent], xend = d$x[parent], y = d$y[parent], yend = edges$y,
                              colour = edges$colour, node = edges$node, part = "vc") |>
    filter(colour != ink)
  bind_rows(vertical, vertical_coloured, horizontal)
}

# layers that draw tree_edges(); square ends of the horizontal lines close the corners
geom_tree_edges <- function(e, linewidth = 0.45) {
  position <- aes(x, y, xend = xend, yend = yend, colour = colour)
  list(geom_segment(data = filter(e, part != "h"), position, linewidth = linewidth, lineend = "butt"),
       geom_segment(data = filter(e, part == "h"), position, linewidth = linewidth, lineend = "square"))
}

# tree with tip labels, `tree_w` inches wide plus the labels. Attributes: fig_w = figure width in inches,
# upi = data units per inch.
tree_plot <- function(d, tree_w, edge_colour = rep(ink, nrow(d)), linewidth = 0.45) {
  tips <- d |>
    filter(isTip) |>
    mutate(is_new = label == new_genome,
           lab = tree_tip_label(label),
           expr = tip_expr(lab, is_new),
           col = ifelse(is_new, col_new, ink))
  root_pad  <- 0.03   # inches: left of the root, before the labels, after the labels
  label_gap <- 0.06
  right_pad <- 0.02
  label_w <- label_width_in(tips$lab, tip_pt)
  x_min   <- min(d$x)
  upi     <- (max(d$x) - x_min) / tree_w
  x_range <- c(x_min - root_pad * upi, max(d$x) + (label_gap + label_w + right_pad) * upi)

  p <- ggplot() +
    geom_tree_edges(tree_edges(d, edge_colour), linewidth) +
    geom_text(data = tips, aes(x + label_gap * upi, y, label = expr, colour = col), parse = TRUE, hjust = 0,
              size = tip_size(tips$is_new) / .pt) +
    scale_colour_identity() +
    scale_x_continuous(limits = x_range, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(add = 0.6)) +
    theme_void(base_size = tip_pt, base_family = fig_font) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(4, 4, 4, 4),
          text = element_text(colour = ink))
  attr(p, "fig_w") <- root_pad + tree_w + label_gap + label_w + right_pad + 8 / 72
  attr(p, "upi")   <- upi
  p
}

# gap and two slanted strokes on a horizontal branch at (x, y); upi, yi = data units per inch
break_mark <- function(x, y, upi, yi) {
  gap <- 0.03 * upi
  dx  <- 0.025 * upi
  dy  <- 0.06 * yi
  strokes <- x + c(-gap, gap) / 2
  list(annotate("rect", xmin = x - gap / 2, xmax = x + gap / 2, ymin = y - 0.4 * dy, ymax = y + 0.4 * dy,
                fill = "white", colour = NA),
       annotate("segment", x = strokes - dx / 2, xend = strokes + dx / 2, y = y - dy / 2, yend = y + dy / 2,
                colour = ink, linewidth = 0.45))
}

# pie of the shares `q`, radius in mm, clockwise from 12 o'clock
pie_grob <- function(q, r_mm, cols = col_quartet) {
  angles <- 2 * pi * c(0, cumsum(q / sum(q)))
  centre <- grid::unit(0.5, "npc")
  wedges <- lapply(seq_along(q), function(i) {
    arc <- pi / 2 - seq(angles[i], angles[i + 1], length.out = max(2, ceiling(60 * q[i])))
    grid::polygonGrob(centre + grid::unit(c(0, r_mm * cos(arc)), "mm"),
                      centre + grid::unit(c(0, r_mm * sin(arc)), "mm"),
                      gp = grid::gpar(fill = cols[i], col = "white", lwd = 0.4))
  })
  ring <- grid::circleGrob(r = grid::unit(r_mm, "mm"), gp = grid::gpar(fill = NA, col = ink, lwd = 0.5))
  do.call(grid::grobTree, c(wedges, list(ring)))
}

## ================================================================ tables

# table of funannotate compare: row names in `id`, one column per genome
read_fc_table <- function(path) {
  d <- read_csv(path, show_col_types = FALSE, name_repair = "minimal")
  names(d)[1] <- "id"
  d
}
