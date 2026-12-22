#!/usr/bin/env Rscript
# Fig. 1b (2026-12-16, author request): the author's original BA3-SNPs result (25 strongest directional
# edges, 18_contemporary_migration/results/pooled_five_chains/figures/ba3_curved_map_edges.tsv, plotted by
# scripts/71_plot_ba3_pooled_migration.py) redrawn in the Fig. 3a map style (scripts/177): theme_bw with grid, land
# as one filled ETOPO1 layer (no coastline lines over it), labelled points. Edge colour = source species,
# width = posterior median m, dashed = R-hat > 1.05 (as in the original map). Arg 1: edge table (optional).
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(terra); library(ggrepel)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2"); setwd(R)
args <- commandArgs(TRUE)
ef <- if (length(args)) args[1] else "18_contemporary_migration/results/pooled_five_chains/figures/ba3_curved_map_edges.tsv"
SPC <- c(PAM = "#D55E00", PAP = "#009E73", PSA = "#7B2CBF")
SPL <- c(PAM = expression(italic("P. amabilis")), PAP = expression(italic("P. aphrodite")), PSA = expression(italic("P. sanderiana")))
pm <- fread("../phalaenopsis_mac20260730/full_170samples_popmap.csv", encoding = "UTF-8"); setnames(pm, 1, "id")
mp <- fread("18_contemporary_migration/final_18_population_classification.tsv")
inv <- fread("18_contemporary_migration/figures/ba3_18_population_polygon_inventory.tsv")
loc <- pm[, .(lon = first(longitude), lat = first(latitude), n = .N), by = pop]
loc <- merge(loc, mp[, .(pop = original_population, unit = primary_ba3_population)], by = "pop")
cen <- loc[, .(lon = weighted.mean(lon, n), lat = weighted.mean(lat, n)), by = unit]
cen <- merge(cen, inv[, .(unit = primary_ba3_population, sp = polygon_species)], by = "unit")
cen[, lab := gsub("_", "–", sub("PALam", "PAL", sub("PALap", "PALp", unit)))]
scale_bar <- local({ source(file.path(R, "scripts/180_map_helpers.R"), local = TRUE); scale_bar })  # 2026-12-21 km scale bar helper
e <- fread(ef)
e <- merge(e, cen[, .(source = unit, x = lon, y = lat, sp = sp)], by = "source")
e <- merge(e, cen[, .(recipient = unit, xend = lon, yend = lat)], by = "recipient")
# 2026-12-16: dash by the same convergence rule as the text and Fig. S5 (rank-normalized split R-hat <= 1.05 and
# bulk ESS >= 200, results/all_ld_6596, 1M burn-in); the classic R-hat column of the edge file is no longer used.
cv <- fread("18_contemporary_migration/results/all_ld_6596/pooled_migration_matrix_long.tsv")[, .(parameter, rhat_rank_split, ess_bulk, converged)]
e <- merge(e, cv, by = "parameter"); stopifnot(nrow(e) == nrow(fread(ef)))
e[, conv := factor(ifelse(converged, "Converged", "Not converged"), c("Converged", "Not converged"))]
setorder(e, median)
r <- rast("27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc"); r <- crop(r, ext(104, 150, -20, 25.5)); r <- aggregate(r, 3, mean)
land <- as.data.frame(r >= 0, xy = TRUE); names(land)[3] <- "v"; land <- land[land$v, ]
p <- ggplot() +
  geom_raster(data = land, aes(x, y), fill = "grey55") +  # present land as in Fig. 3a
  geom_curve(data = e, aes(x, y, xend = xend, yend = yend, colour = sp, linewidth = median, linetype = conv),
             curvature = -0.2, arrow = arrow(length = unit(1.4, "mm"), type = "closed"), lineend = "round", alpha = .9) +
  geom_point(data = cen, aes(lon, lat, shape = sp, fill = sp), colour = "black", size = 2, stroke = .3) +
  geom_label_repel(data = cen, aes(lon, lat, label = lab, colour = sp), size = 2.1, min.segment.length = 0,
                   label.padding = unit(0.08, "lines"), box.padding = 0.3, force = 2, seed = 2, max.overlaps = Inf, segment.size = .3, show.legend = FALSE) +
  scale_colour_manual(values = SPC, labels = SPL, name = "Species", guide = "none") +
  scale_fill_manual(values = SPC, labels = SPL, name = "Species", guide = guide_legend(order = 1)) +
  scale_shape_manual(values = c(PAM = 21, PAP = 24, PSA = 22), labels = SPL, name = "Species", guide = guide_legend(order = 1)) +
  scale_linewidth(range = c(.25, 1.3), breaks = c(.02, .06, .10), name = expression(bold("Migration")~bolditalic(m)),
                  guide = guide_legend(order = 2, override.aes = list(colour = "grey20"))) +
  scale_linetype_manual(values = c("Converged" = "solid", "Not converged" = "22"), name = "Convergence",
                        guide = guide_legend(order = 3, keywidth = unit(18, "pt"), override.aes = list(colour = "grey20", linewidth = .6))) +
  scale_bar(1000, 148, 21.5, text_pt = 9.2, tick = 0.6, gap = 0.75, lw = 0.6, family = "", bg = "white") +  # 2026-12-21 scale bar (>= 6 pt in print), open sea top right
  coord_quickmap(xlim = c(104, 150), ylim = c(-20, 25.5), expand = FALSE) + labs(x = NULL, y = NULL) +
  scale_x_continuous(breaks = seq(110, 140, 10)) + theme_bw(9) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left", legend.text = element_text(size = 7),
        legend.title = element_text(size = 7, face = "bold"), legend.margin = margin(1, 0, 1, 0),
        legend.spacing.y = unit(3, "pt"), legend.key.size = unit(9, "pt"), legend.key.spacing.x = unit(8, "pt"))
out <- "display_sources/source_data/Fig1b_ba3_fig3style"
ggsave(paste0(out, ".pdf"), p, width = 120, height = 140, units = "mm", device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = 120, height = 140, units = "mm", dpi = 400, bg = "white")
