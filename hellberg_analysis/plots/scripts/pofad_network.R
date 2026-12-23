#!/usr/bin/env Rscript
# NeighborNet of the POFAD distances, points coloured by species, only the new assembly labelled.
# usage: pofad_network.R <layout prefix of network_layout.R> <pofad_individuals.tsv> <out prefix> [rotation in degrees]
#                        [legend corner: topleft, topright or bottomright] [legend columns]
#        without arguments: the standard files of the pipeline run, with network_layout.R
# env: porites-sp-indo-ms
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "../../../shared/scripts/setup.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  pofad  <- "hellberg/results/Porites_sp_v1_2/06_pofad/all_loci/all_loci"
  prefix <- "plots/pofad_network/pofad_network_all"
  figure_args(file.path(pofad, "pofad_standardized.tsv"), prefix = prefix)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("plots/scripts/network_layout.R", file.path(pofad, "pofad_standardized.tsv"), prefix))
  if (status != 0) stop("network_layout.R failed")
  args <- c(prefix, file.path(pofad, "pofad_individuals.tsv"), prefix)
}
layout_prefix    <- args[1]
individuals_file <- args[2]
prefix           <- args[3]
angle          <- if (length(args) > 3) as.numeric(args[4]) * pi / 180 else 0
legend_corner  <- if (length(args) > 4) args[5] else "topleft"
legend_columns <- if (length(args) > 5) as.integer(args[6]) else 1

fig_width <- 5
legend_position <- list(topleft = c(0, 1.02), topright = c(1, 1.02), bottomright = c(0.97, 0.04))[[legend_corner]]
legend_anchor   <- list(topleft = c(0, 1), topright = c(1, 1), bottomright = c(1, 0))[[legend_corner]]

col_species <- c(annae = "#CC79A7", brighami = "#8C564B", compressa = "#009E73", duerdeni = "#A3A31F",
                 evermanni = "#D55E00", lichen = "#8A8A8A", lobata = "#0072B2", lutea = "#E69F00",
                 monticulosa = "#B2182B", randalli = "#4D4D4D", rus = "#2EC4D6")
outgroup_shapes <- c(lichen = 1, randalli = 5)   # hollow; all others filled circles

## ---- network, rotated

nodes <- read_tsv(paste0(layout_prefix, ".nodes.tsv"), show_col_types = FALSE, na = character()) |>
  mutate(x0 = x, y0 = y,
         x = x0 * cos(angle) - y0 * sin(angle),
         y = x0 * sin(angle) + y0 * cos(angle))
edges <- read_tsv(paste0(layout_prefix, ".edges.tsv"), show_col_types = FALSE) |>
  transmute(x = nodes$x[from], y = nodes$y[from], xend = nodes$x[to], yend = nodes$y[to])

x_range <- range(nodes$x)
y_range <- range(nodes$y)
span    <- max(diff(x_range), diff(y_range))

## ---- tips and their species, the new assembly last

individuals <- read_tsv(individuals_file, col_types = cols(.default = "c"))
species_of  <- setNames(individuals$species, individuals$individual)

tips <- nodes |>
  filter(tip != "") |>
  mutate(species = ifelse(tip == new_genome, "new", species_of[tip])) |>
  arrange(species == "new")
stopifnot(all(tips$species %in% c(names(col_species), "new")))

shown_species  <- sort(setdiff(tips$species, "new"))
species_levels <- c(shown_species, "new")
species_labels  <- setNames(c(paste0("P. ", shown_species), new_genome_label), species_levels)
species_colours <- c(col_species, new = col_new)[species_levels]
species_shapes  <- setNames(coalesce(outgroup_shapes[species_levels], 16), species_levels)
tips <- mutate(tips, species = factor(species, species_levels))
new_tip <- filter(tips, species == "new")

## ---- scale bar: a round length near a tenth of the span

bar_lengths <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
bar_length  <- bar_lengths[findInterval(span / 10, c(0, 0.015, 0.035, 0.075, 0.15, 0.35))]
bar_x <- x_range[1]
bar_y <- y_range[1] - 0.02 * span

## ---- figure

fig <- ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend), colour = ink_muted, linewidth = 0.2) +
  geom_point(data = tips, aes(x, y, colour = species, shape = species, size = species == "new"), stroke = 0.6) +
  annotate("text", x = new_tip$x + 0.025 * span, y = new_tip$y, hjust = 0, vjust = 0.5,
           label = tip_expr(new_genome_label, TRUE), parse = TRUE, colour = col_new, size = new_pt / .pt,
           family = fig_font) +
  annotate("segment", x = bar_x, xend = bar_x + bar_length, y = bar_y, yend = bar_y, colour = ink, linewidth = 0.4) +
  annotate("text", x = bar_x + bar_length / 2, y = bar_y - 0.015 * span, label = format(bar_length), vjust = 1,
           size = 7 / .pt, colour = ink, family = fig_font) +
  scale_colour_manual(values = species_colours, labels = label_expr(species_labels), breaks = shown_species,
                      name = NULL) +
  scale_shape_manual(values = species_shapes, labels = label_expr(species_labels), breaks = shown_species,
                     name = NULL) +
  scale_size_manual(values = c(`FALSE` = 1.1, `TRUE` = 2), guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 1.5), ncol = legend_columns, byrow = TRUE)) +
  coord_fixed(clip = "off") +
  theme_void(base_family = fig_font) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(4, 4, 4, 4),
        legend.position = "inside",
        legend.position.inside = legend_position,
        legend.justification = legend_anchor,
        legend.text = element_text(size = 7, colour = ink, margin = margin(l = 1)),
        legend.key.size = unit(7.5, "pt"),
        legend.key.spacing.y = unit(0, "pt"),
        legend.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0))

## ---- output

aspect <- (diff(y_range) + 0.06 * span) / diff(x_range)
attr(fig, "aspect") <- aspect   # height / width, for the composites
saveRDS(fig, paste0(prefix, ".rds"))
save_fig(fig, prefix, fig_width, fig_width * aspect)
cat(sprintf("pofad_network: %d individuals, span %.3f, scale bar %s; %.2f x %.2f in\n",
            nrow(tips), span, format(bar_length), fig_width, fig_width * aspect))
