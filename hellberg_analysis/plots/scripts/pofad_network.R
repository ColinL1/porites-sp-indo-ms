# pofad_network.R: NeighborNet of POFAD distances between individuals (Hellberg et al. 2016 nuclear loci and the new
# assembly), from the layout of network_layout.R. Points coloured by species; individuals are not named (only the
# new assembly is labelled); legend of the other species inside the plot (in an empty corner); scale bar of the distance.
# usage: Rscript pofad_network.R <layout prefix> pofad_individuals.tsv out_prefix [angle] [legend corner] [legend columns]
#   angle: rotation of the layout in degrees, counter-clockwise (default 0; composite_3d: -40);
#   legend corner: topleft (default), topright or bottomright (composite_3d, 2 columns, below the long branches)
#   writes <out_prefix>.png/.pdf and <out_prefix>.rds (the ggplot; attr "aspect" = height / width of the network)
# env: conda env r_env_DESeq2
args <- commandArgs(trailingOnly = TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))))
source(file.path(here, "..", "..", "..", "shared", "scripts", "setup.R"))
lay <- args[1]; ind_file <- args[2]; out <- args[3]
angle <- if (length(args) > 3) as.numeric(args[4]) * pi / 180 else 0
corner <- if (length(args) > 4) args[5] else "topleft"
leg_cols <- if (length(args) > 5) as.integer(args[6]) else 1
# legend anchor (fractions of the panel) and justification per corner
leg_at <- list(topleft = c(0, 1.02), topright = c(1, 1.02), bottomright = c(0.97, 0.04))[[corner]]
leg_just <- list(topleft = c(0, 1), topright = c(1, 1), bottomright = c(1, 0))[[corner]]

nodes <- read_tsv(paste0(lay, ".nodes.tsv"), show_col_types = FALSE, na = character())
# rotation (an unrooted network has no fixed orientation)
nodes <- mutate(nodes, x0 = x, x = x0 * cos(angle) - y * sin(angle), y = x0 * sin(angle) + y * cos(angle))
edges <- read_tsv(paste0(lay, ".edges.tsv"), show_col_types = FALSE)
ind <- read_tsv(ind_file, show_col_types = FALSE, col_types = cols(.default = "c"))
sp <- setNames(ind$species, ind$individual)

# species colours: one distinct hue each (no purple: the new assembly's accent); the outgroups P. lichen and
# P. randalli as hollow symbols (circle, diamond) in greys
col_species <- c(annae = "#CC79A7", brighami = "#8C564B", compressa = "#009E73", duerdeni = "#A3A31F",
                 evermanni = "#D55E00", lichen = "#8A8A8A", lobata = "#0072B2", lutea = "#E69F00",
                 monticulosa = "#B2182B", randalli = "#4D4D4D", rus = "#2EC4D6")
shape_species <- c(lichen = 1, randalli = 5)       # all others filled circles (16)
tips <- nodes |> filter(tip != "") |>
  mutate(species = ifelse(tip == new_genome, "new", sp[tip]),
         label = ifelse(species == "new", new_genome_label, paste0("P. ", species)))
stopifnot(all(tips$species %in% c(names(col_species), "new")))
lv <- c(sort(unique(tips$species[tips$species != "new"])), "new")
labs_sp <- setNames(c(paste0("P. ", lv[-length(lv)]), new_genome_label), lv)
cols <- c(col_species, new = col_new)[lv]
shapes <- setNames(ifelse(lv %in% names(shape_species), shape_species[lv], 16), lv)
tips <- tips |> mutate(species = factor(species, lv)) |> arrange(species == "new")   # new assembly drawn last

seg <- edges |> transmute(x = nodes$x[from], y = nodes$y[from], xend = nodes$x[to], yend = nodes$y[to])
newp <- filter(tips, species == "new")
rx <- range(nodes$x); ry <- range(nodes$y); span <- max(diff(rx), diff(ry))

# scale bar: a round length near a tenth of the span, bottom left
bar <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5)[findInterval(span / 10, c(0, 0.015, 0.035, 0.075, 0.15, 0.35))]
bx <- rx[1]; by <- ry[1] - 0.02 * span

p <- ggplot() +
  geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), colour = ink_muted, linewidth = 0.2) +
  geom_point(data = tips, aes(x, y, colour = species, shape = species, size = species == "new"), stroke = 0.6) +
  annotate("text", x = newp$x + 0.025 * span, y = newp$y, hjust = 0, vjust = 0.5,
           label = tip_expr(new_genome_label, TRUE), parse = TRUE, colour = col_new, size = new_pt / .pt,
           family = fig_font) +
  annotate("segment", x = bx, xend = bx + bar, y = by, yend = by, colour = ink, linewidth = 0.4) +
  annotate("text", x = bx + bar / 2, y = by - 0.015 * span, label = format(bar), vjust = 1,
           size = 7 / .pt, colour = ink, family = fig_font) +
  scale_colour_manual(values = cols, labels = label_expr(labs_sp), breaks = setdiff(lv, "new"), name = NULL) +
  scale_shape_manual(values = shapes, labels = label_expr(labs_sp), breaks = setdiff(lv, "new"), name = NULL) +
  scale_size_manual(values = c(`FALSE` = 1.1, `TRUE` = 2), guide = "none") +
  coord_fixed(clip = "off") +
  theme_void(base_family = fig_font) +
  theme(legend.text = element_text(size = 7, colour = ink, margin = margin(l = 1)), legend.key.size = unit(7.5, "pt"),
        legend.key.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(0, "pt"), plot.background = element_rect(fill = "white", colour = NA),
        legend.position = "inside", legend.position.inside = leg_at, legend.justification = leg_just,
        plot.margin = margin(4, 4, 4, 4)) +
  guides(colour = guide_legend(override.aes = list(size = 1.5), ncol = leg_cols, byrow = TRUE))

attr(p, "aspect") <- (diff(ry) + 0.06 * span) / diff(rx)
saveRDS(p, paste0(out, ".rds"))
w <- 5; save_fig(p, out, w, w * attr(p, "aspect"))
cat(sprintf("pofad_network: %d individuals, span %.3f, scale bar %s; %.2f x %.2f in\n",
            nrow(tips), span, format(bar), w, w * attr(p, "aspect")))
