#!/usr/bin/env Rscript
# ASTRAL species tree against the concatenated ML tree.
# usage: tanglegram.R <astral .tre> <concat .treefile> <outgroup> <prefix> [phylogram] [quartets]
#        tanglegram.R [large | small]   (the standard files of the pipeline run)
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))
suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) <= 1) {
  taxon_set <- if (length(args) == 1) args else "large"
  args <- figure_args(gsub("SET", taxon_set, "results/Porites_sp_v1_2/06_astral/SET/SET_astral.tre"),
                      gsub("SET", taxon_set, "results/Porites_sp_v1_2/04_concat/SET/SET_concat.treefile"),
                      "Amuricata_GCA_036669905.1",
                      prefix = paste0("plots/tanglegram/tanglegram_", taxon_set), args = character())
}
astral_file <- args[1]
concat_file <- args[2]
outgroup    <- args[3]
prefix      <- args[4]
options     <- args[-(1:4)]
right_phylogram <- "phylogram" %in% options   # branch lengths in the right tree
left_pies       <- "quartets" %in% options    # quartet pies on the left tree

pie_radius_mm <- 1.6
scale_length  <- 0.005   # substitutions per site
key_pt        <- tip_pt - 0.5
titles        <- c("ASTRAL-IV", "Concatenated ML")

## ---- trees, the right one rotated to the tip order of the left one

left        <- read_tree_rooted(astral_file, outgroup)
left_nodes  <- tree_layout(left, branch.length = "none")
left_order  <- left$tip.label[order(left_nodes$y[left_nodes$isTip])]

right <- rotateConstr(read_tree_rooted(concat_file, outgroup), left_order)
if (right_phylogram) {
  right       <- shorten_outgroup(right, outgroup)
  right_nodes <- tree_layout(right)
} else {
  right_nodes <- tree_layout(right, branch.length = "none")
}
n_tips <- Ntip(left)

## ---- discordant clades and supports

add_discordance <- function(nodes, tree, other_tree) {
  clades       <- tree_clades(tree, outgroup)
  other_clades <- tree_clades(other_tree, outgroup)
  root_node    <- Ntip(tree) + 1
  nodes |>
    mutate(clade = ifelse(isTip, NA, clades[pmax(node - Ntip(tree), 1)]),
           discordant = !isTip & node != parent & node != root_node &
             !is.na(clade) & nchar(clade) > 0 & !(clade %in% other_clades))
}

left_nodes <- add_discordance(left_nodes, left, right) |>
  mutate(pp = astral_value(label, "localPP"),
         support = ifelse(!isTip & !is.na(pp), sprintf("PP %.2f", pp), ""),
         show_support = !isTip & (discordant | (!is.na(pp) & pp < 0.995)))
right_nodes <- add_discordance(right_nodes, right, left) |>
  mutate(support = ifelse(isTip, "", label),
         show_support = !isTip & nzchar(support) & (discordant | support != "100/100"))

## ---- horizontal layout in inches: tree, labels, links, labels, tree

left_width  <- if (right_phylogram && !left_pies) 1.0 else 1.35
right_width <- if (right_phylogram) 1.7 else 1.35
label_gap   <- 0.06
link_width  <- 0.45
label_width <- label_width_in(tree_tip_label(left$tip.label), tip_pt)
total_width <- left_width + right_width + 2 * (label_gap + label_width) + link_width

left_depth  <- max(left_nodes$x)
right_depth <- max(right_nodes$x)
left_nodes  <- left_nodes  |> mutate(x_in = x / left_depth * left_width)
right_nodes <- right_nodes |> mutate(x_in = total_width - x / right_depth * right_width)

left_label_x  <- left_width + label_gap
right_label_x <- total_width - right_width - label_gap

## ---- plot data

branch_segments <- function(nodes) {
  tree_edges(mutate(nodes, x = x_in), ifelse(nodes$discordant, col_discord, ink))
}
branches <- bind_rows(branch_segments(left_nodes), branch_segments(right_nodes))

left_tips  <- filter(left_nodes, isTip)
right_tips <- filter(right_nodes, isTip)

tip_labels <- bind_rows(mutate(left_tips, x_label = left_label_x, hjust = 0),
                        mutate(right_tips, x_label = right_label_x, hjust = 1)) |>
  mutate(is_new = label == new_genome,
         text = tip_expr(tree_tip_label(label), is_new),
         colour = ifelse(is_new, col_new, ink))

links <- tibble(y_left = left_tips$y,
                y_right = right_tips$y[match(left_tips$label, right_tips$label)],
                x_left = left_label_x + label_width + 0.04,
                x_right = right_label_x - label_width - 0.04)

leaders <- right_tips |>
  mutate(x_tip = x_in - 0.03, x_label = right_label_x + 0.02) |>
  filter(x_tip - x_label > 0.03)

pie_radius <- if (left_pies) pie_radius_mm / 25.4 else 0
supports <- bind_rows(
  left_nodes  |> filter(show_support) |> mutate(x_text = x_in - 0.03 - pie_radius, vjust = -0.35),
  right_nodes |> filter(show_support) |> mutate(x_text = x_in - 0.04, vjust = 0.5))

## ---- trees, labels and links

fig <- ggplot() +
  geom_tree_edges(branches) +
  geom_segment(data = leaders, aes(x = x_tip, xend = x_label, y = y, yend = y),
               colour = col_other, linewidth = 0.3, linetype = "dotted") +
  geom_segment(data = links, aes(x = x_left, xend = x_right, y = y_left, yend = y_right),
               colour = col_other, linewidth = 0.35) +
  geom_text(data = tip_labels, aes(x_label, y, label = text, colour = colour, hjust = hjust),
            parse = TRUE, size = tip_size(tip_labels$is_new) / .pt) +
  geom_text(data = supports, aes(x_text, y, label = support, vjust = vjust),
            hjust = 1, size = node_pt / .pt, colour = ink_muted) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(-0.03, total_width + 0.03), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(add = c(0.6, 0.5))) +
  theme_void(base_size = tip_pt, base_family = fig_font) +
  theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(4, 4, 4, 4))

## ---- titles and colour key

key <- tibble(symbol = "line", colour = col_discord, text = "Discordant branch")
if (left_pies) {
  quartet_key <- tibble(symbol = "dot", colour = col_quartet,
                        text = c("Main topology (q1)", "First alternative (q2)", "Second alternative (q3)"))
  key <- bind_rows(quartet_key, key)
}
key <- key |>
  mutate(symbol_width = ifelse(symbol == "line", 0.2, 0.1),
         item_width = symbol_width + 0.05 + vapply(text, label_width_in, 0, size_pt = key_pt),
         gap_after = ifelse(lead(symbol) != symbol, 0.3, 0.18))
key_width <- sum(key$item_width) + sum(key$gap_after, na.rm = TRUE)

# the key sits between the titles if it fits there, otherwise in a row below the trees
title_widths <- vapply(titles, label_width_in, 0, size_pt = tip_pt)
key_start    <- (total_width - key_width) / 2
key_below    <- key_start < title_widths[1] + 0.25 ||
  key_start + key_width > total_width - title_widths[2] - 0.25
if (key_below) key_start <- 0

title_y <- if (key_below && right_phylogram) n_tips + 1.35 else n_tips + 1
key <- key |>
  mutate(x = key_start + cumsum(lag(item_width + gap_after, default = 0)),
         y = if (key_below) 0.1 else n_tips + 1)

fig <- fig +
  annotate("text", x = c(0, total_width), y = title_y, label = titles, hjust = c(0, 1), vjust = 0.5,
           size = tip_pt / .pt, fontface = "bold", colour = ink) +
  geom_segment(data = filter(key, symbol == "line"), aes(x = x, xend = x + symbol_width, y = y, yend = y),
               colour = col_discord, linewidth = 0.6) +
  geom_point(data = filter(key, symbol == "dot"), aes(x + symbol_width / 2, y, fill = colour),
             shape = 21, size = 2.6, stroke = 0.3, colour = ink) +
  scale_fill_identity() +
  geom_text(data = key, aes(x + symbol_width + 0.05, y, label = text), hjust = 0, size = key_pt / .pt,
            colour = ink)

## ---- quartet pies on the left tree

if (left_pies) {
  pies <- left_nodes |>
    filter(!isTip) |>
    mutate(q1 = astral_value(label, "q1"), q2 = astral_value(label, "q2"), q3 = astral_value(label, "q3")) |>
    filter(!is.na(q1))
  for (i in seq_len(nrow(pies))) {
    node <- pies[i, ]
    fig <- fig + annotation_custom(pie_grob(c(node$q1, node$q2, node$q3), r_mm = pie_radius_mm),
                                   xmin = node$x_in - 0.5, xmax = node$x_in + 0.5,
                                   ymin = node$y - 1, ymax = node$y + 1)
  }
}

## ---- break mark and scale bar of the right phylogram

if (right_phylogram) {
  outgroup_tip <- right_nodes |> filter(label == outgroup)
  parent_x     <- right_nodes$x_in[right_nodes$node == outgroup_tip$parent]
  fig <- fig + break_mark((parent_x + outgroup_tip$x_in) / 2, outgroup_tip$y, 1, 1 / tree_tip_h)

  bar_length <- scale_length / right_depth * right_width
  bar_text   <- paste(scale_length, "substitutions/site")
  if (key_below) {
    bar_end <- total_width
    bar_y   <- n_tips + 0.65
    bar_label <- annotate("text", x = bar_end - bar_length - 0.05, y = bar_y, label = bar_text,
                          hjust = 1, vjust = 0.5, size = key_pt / .pt, colour = ink)
  } else {
    bar_end <- total_width - 0.25
    bar_y   <- 1.45
    bar_label <- annotate("text", x = bar_end, y = bar_y, label = bar_text,
                          hjust = 1, vjust = -0.9, size = node_pt / .pt, colour = ink)
  }
  fig <- fig +
    annotate("segment", x = bar_end - bar_length, xend = bar_end, y = bar_y, yend = bar_y,
             colour = ink, linewidth = 0.45) +
    bar_label
}

## ---- output

fig_width  <- total_width + 0.06 + 8 / 72
extra_rows <- title_y - n_tips - 1 + (if (key_below) 0.9 else 0)
fig_height <- tree_height(n_tips + 1) + extra_rows * tree_tip_h
save_fig(fig, prefix, fig_width, fig_height)
saveRDS(list(plot = fig, width = fig_width, height = fig_height), paste0(prefix, ".rds"))

pretty_clade <- function(clade) paste(tree_tip_label(strsplit(clade, ",")[[1]]), collapse = ", ")
bind_rows(left_nodes  |> filter(discordant) |> transmute(tree = titles[1], clade, support),
          right_nodes |> filter(discordant) |> transmute(tree = titles[2], clade, support)) |>
  mutate(clade = vapply(clade, pretty_clade, "")) |>
  write_tsv(paste0(prefix, ".discordant.tsv"))

splits_differing <- dist.topo(unroot(left), unroot(right), method = "PH85")[1]
splits_total     <- 2 * (n_tips - 3)
tibble(splits_differing, splits_total, normalised_RF = round(splits_differing / splits_total, 4)) |>
  write_tsv(paste0(prefix, ".rf.tsv"))
