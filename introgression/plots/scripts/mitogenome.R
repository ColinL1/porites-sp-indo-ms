#!/usr/bin/env Rscript
# Mitogenome ML tree (IQ-TREE, 10_mitogenome/iqtree/mito_tree.treefile) with branch lengths, rooted on
# P. divaricata (the pipeline's mito_root), in the style of species_tree/plots/concat_phylogram. Branches with
# ultrafast bootstrap < min_support are collapsed into polytomies; the remaining supports are printed. The path
# to P. divaricata is drawn shortened, with a break mark; its real length is in <prefix>.tsv.
# usage: mitogenome.R <results dir> <out prefix>
# writes <prefix>.pdf/.png, <prefix>.tsv, <prefix>.rds (panel, narrower tree, for the composite)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "setup_introgression.R"))
suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
res <- args[1]; prefix <- args[2]
root_on <- "Pdivaricata2"
min_support <- 50
sb <- 5e-4                                   # scale bar, substitutions/site

tr <- read_tree_rooted(file.path(res, "10_mitogenome", "iqtree", "mito_tree.treefile"), root_on)
if (!target %in% tr$tip.label) stop("the tree has no tip ", target, "; results of another run name?")
# collapse weakly supported branches. Done here by edge and not with a length cutoff: the zero-length
# stem that rooting creates must stay, or the root becomes a polytomy
sup <- c(rep(NA, Ntip(tr)), suppressWarnings(as.numeric(tr$node.label)))     # indexed by node number
weak <- !is.na(sup[tr$edge[, 2]]) & sup[tr$edge[, 2]] < min_support
tr <- shorten_outgroup(tr, root_on, stem = 0.06, og = 0.3)
len <- attributes(tr)[c("crown_to_outgroup", "drawn", "ingroup_depth")]
tr$edge.length[weak] <- -1
tr$edge.length[!weak] <- pmax(tr$edge.length[!weak], 1e-9)
tr <- ladderize(di2multi(tr, tol = 0), right = FALSE)
d <- tree_layout(read.tree(text = write.tree(tr)))                           # tips renumbered in drawing order

# tip labels: species and accession, "given OZ316978.1.fasta:OZ316978.1" -> OZ316978.1; extracted from the
# assembly, "extracted CALNXI010004988.1 (whole contig, ...)" -> CALNXI010004988.1
src <- read_tsv(file.path(res, "10_mitogenome", "mito_sources.tsv"), show_col_types = FALSE)
acc <- setNames(ifelse(startsWith(src$source, "extracted "), sub("^extracted (\\S+).*", "\\1", src$source),
                       sub(".*:", "", src$source)), src$sample)
tips <- d |> filter(isTip) |>
  mutate(is_new = label == target,
         lab = ifelse(is_new, sample_lab_short[label], sprintf("%s (%s)", sample_lab_short[label], acc[label])),
         expr = tip_expr(lab, is_new),
         col = ifelse(is_new, col_new, ink))

draw <- function(tree_w) {
  off <- 0.06
  x1 <- max(d$x); upi <- x1 / tree_w                       # data units per inch
  # only as wide as the longest branch + label needs
  need <- max(tips$x / upi + vapply(tips$lab, label_width_in, 0, size_pt = tip_pt)) + off + 0.05
  edge_col <- ifelse(d$label == target, col_new, ink)
  og <- d |> filter(label == root_on)
  n <- nrow(tips)
  p <- ggplot() +
    geom_tree_edges(tree_edges(d, edge_col) |> filter(part != "vc")) +       # accent on the tip branch only
    geom_text(data = tips, aes(x + off * upi, y, label = expr, colour = col), parse = TRUE, hjust = 0,
              size = tip_size(tips$is_new) / .pt, family = fig_font) +
    geom_text(data = filter(d, !isTip, nzchar(label)), aes(x, y, label = label), hjust = 1.15, vjust = -0.4,
              size = node_pt / .pt, colour = ink_muted, family = fig_font) +
    break_mark((d$x[d$node == og$parent] + og$x) / 2, og$y, upi, 1 / tree_tip_h) +
    annotate("segment", x = 0, xend = sb, y = n - 0.3, yend = n - 0.3, colour = ink, linewidth = 0.45) +
    annotate("text", x = 0, y = n - 0.3, label = paste(format(sb, scientific = FALSE), "substitutions/site"),
             hjust = 0, vjust = -0.9, size = node_pt / .pt, colour = ink, family = fig_font) +
    scale_colour_identity() +
    scale_x_continuous(limits = c(-0.03 * upi, need * upi), expand = c(0, 0), breaks = NULL) +
    scale_y_continuous(expand = expansion(add = 0.6), breaks = NULL) +   # the composite's theme sets axis text
   
    coord_cartesian(clip = "off") +
    theme_void(base_size = tip_pt, base_family = fig_font) +
    theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(4, 4, 4, 4))
  list(plot = p, width = 0.03 + need + 8 / 72, height = tree_height(n))
}

f <- draw(3.2)
save_fig(f$plot, prefix, f$width, f$height)
saveRDS(draw(1.95)$plot, paste0(prefix, ".rds"))
write_tsv(tibble(outgroup = sample_lab[[root_on]], crown_to_outgroup_length = len$crown_to_outgroup,
                 drawn_length = len$drawn, max_ingroup_root_to_tip = len$ingroup_depth, scale_bar = sb),
          paste0(prefix, ".tsv"))
