#!/usr/bin/env Rscript
# Figures for the ecoevolity shared-divergence analysis (cf. Oaks, Siler & Brown 2019, Figs 1, 3-5).
#  Map figure (a overview, b Philippines): nine population pairs over present land and the LGM (-120 m) exposed shelf (ETOPO1)
#  Results figure: a  prior vs posterior probability of the number of divergence events, five prior settings
#                  b  posterior divergence times (tau, substitutions/site) per pair, main prior
#                  c  posterior probability that two pairs share a divergence (co-assignment), main prior
#  S  divergence times under all five prior settings (supplementary)
# Inputs: 28_ecoevolity/{population_pairs.tsv,runs,summary}, 27_habitat_vs_landbridge/population_groups.tsv,
#         27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc.  Output: 28_ecoevolity/figures/.
suppressPackageStartupMessages({library(ggplot2); library(terra); library(patchwork); library(ggridges); library(data.table); library(ggrepel)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
args <- commandArgs(trailingOnly = TRUE)   # optional: ecoevolity dir (default 28_ecoevolity), output dir
E <- if (length(args) >= 1) args[1] else file.path(R, "28_ecoevolity")
O <- if (length(args) >= 2) args[2] else file.path(E, "figures"); dir.create(O, showWarnings = FALSE, recursive = TRUE)
BURN <- 101
pairs <- fread(file.path(E, "population_pairs.tsv"))
pops <- fread(file.path(R, "27_habitat_vs_landbridge/population_groups.tsv"))
pairs[, gap_type := ifelse(lgm_land_bridge == "yes", "LGM land bridge", "Persistent sea gap")]
COL <- c("LGM land bridge" = "#B2182B", "Persistent sea gap" = "#2166AC")  # 2026-12-16: not the species hues
lev <- c(pairs[lgm_land_bridge == "yes", pair], pairs[lgm_land_bridge != "yes", pair])
cfg_lab <- c(main = "Main prior", dpmean = "DP: mean 5 events", dpone = "DP: 50% on 1 event",
             time0005 = "Time: mean 0.0005", time01 = "Time: mean 0.01")

## ---- a: map
r <- rast(file.path(R, "27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc"))
r <- crop(r, ext(104, 150, -20, 25.5)); r <- aggregate(r, 3, mean)
cls <- classify(r, rbind(c(-Inf, -120, 0), c(-120, 0, 1), c(0, Inf, 2)), right = TRUE)
df <- as.data.frame(cls, xy = TRUE); names(df)[3] <- "z"; df <- df[df$z > 0, ]
df$z <- factor(df$z, 1:2, c("Exposed at LGM (-120 m)", "Present land"))
seg <- merge(pairs, pops[, .(pop, lat, lon)], by.x = "pop1", by.y = "pop")
seg <- merge(seg, pops[, .(pop, lat2 = lat, lon2 = lon)], by.x = "pop2", by.y = "pop")
pts <- rbind(seg[, .(pop = pop1, lon, lat, species, gap_type)], seg[, .(pop = pop2, lon = lon2, lat = lat2, species, gap_type)])
seg[, `:=`(mx = (lon + lon2) / 2, my = (lat + lat2) / 2)]
map_panel <- function(xlim, ylim, label = TRUE, base = 9) {
  ggplot() + geom_raster(data = df[df$x >= xlim[1] & df$x <= xlim[2] & df$y >= ylim[1] & df$y <= ylim[2], ],
                         aes(x, y, fill = z)) +
    scale_fill_manual(values = c("Exposed at LGM (-120 m)" = "grey85", "Present land" = "grey55"), name = "Land", guide = guide_legend(order = 1)) +
    geom_segment(data = seg, aes(lon, lat, xend = lon2, yend = lat2, colour = gap_type), linewidth = 0.9) +
    geom_point(data = pts, aes(lon, lat, shape = species, colour = gap_type), size = 2, fill = "white", stroke = 0.9) +
    {if (label) geom_label_repel(data = seg[mx >= xlim[1] & mx <= xlim[2] & my >= ylim[1] & my <= ylim[2]],
                                 aes(mx, my, label = pair, colour = gap_type), size = 2.3, min.segment.length = 0,
                                 label.padding = unit(0.1, "lines"), box.padding = 0.35, seed = 1, show.legend = FALSE)} +
    scale_colour_manual(values = COL, name = "Pair", guide = guide_legend(order = 2)) +
    scale_shape_manual(values = c(PAM = 21, PAP = 24, "PAP/PSA" = 22), labels = c(PAM = expression(italic("P. amabilis")),
                                                                  PAP = expression(italic("P. aphrodite")), "PAP/PSA" = expression(paste(italic("P. aphrodite"), "/", italic("P. sanderiana")))), name = "Species", guide = guide_legend(order = 3)) +
    coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) + labs(x = NULL, y = NULL) + theme_bw(base)
}
PH <- list(x = c(116.5, 124.5), y = c(5, 23.2))
scale_bar <- local({ source(file.path(R, "scripts/180_map_helpers.R"), local = TRUE); scale_bar })  # 2026-12-21 km scale bar helper
pa_main <- map_panel(c(104, 150), c(-20, 25.5), label = FALSE) +
  annotate("rect", xmin = PH$x[1], xmax = PH$x[2], ymin = PH$y[1], ymax = PH$y[2], fill = NA, colour = "black", linewidth = 0.4) +
  geom_label_repel(data = seg[!(mx >= PH$x[1] & mx <= PH$x[2] & my >= PH$y[1] & my <= PH$y[2])],
                   aes(mx, my, label = pair, colour = gap_type), size = 2.3, min.segment.length = 0,
                   label.padding = unit(0.1, "lines"), seed = 1, show.legend = FALSE) +
  scale_x_continuous(breaks = seq(110, 140, 10)) +
  scale_bar(1000, 148, 21.5, text_pt = 8, tick = 0.6, gap = 0.75, lw = 0.5, family = "", bg = "white") +  # 2026-12-21 scale bar, open sea top right
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left", legend.text = element_text(size = 7),
        legend.title = element_text(size = 7, face = "bold"), legend.margin = margin(1, 0, 1, 0),
        legend.spacing.y = unit(3, "pt"), legend.key.size = unit(9, "pt"), legend.key.spacing.x = unit(8, "pt"))
pa_zoom <- map_panel(PH$x, PH$y, label = TRUE) + scale_x_continuous(breaks = c(118, 120, 122, 124)) +
  scale_bar(250, 124.2, 22.2, text_pt = 8, tick = 0.15, gap = 0.2, lw = 0.5, family = "", bg = "white") +  # 2026-12-21 scale bar, open sea top right
  theme(legend.position = "none")
pmap <- (pa_main | pa_zoom) + plot_layout(widths = c(1.9, 1)) + plot_annotation(tag_levels = "a")

## ---- b: number of events
k <- fread(file.path(E, "summary/number_of_events.tsv"))
kl <- melt(k, id.vars = c("config", "n_events"), measure.vars = c("prior", "posterior"), variable.name = "dist", value.name = "p")
kl[, config := factor(cfg_lab[config], cfg_lab)]
# main figure: main prior only (other priors -> supplementary figure)
pb <- ggplot(kl[config == "Main prior"], aes(factor(n_events), p, fill = dist)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = c(prior = "grey70", posterior = "grey20"), labels = c("Prior", "Posterior"), name = NULL) +
  labs(x = "Number of events", y = "Probability") + theme_bw(9) +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.background = element_blank(),
        panel.grid.minor = element_blank(), legend.key.size = unit(8, "pt"))
pbS <- ggplot(kl, aes(factor(n_events), p, fill = dist)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~config, nrow = 1) +
  scale_fill_manual(values = c(prior = "grey70", posterior = "grey20"), labels = c("Prior", "Posterior"), name = NULL) +
  labs(x = "Number of divergence events", y = "Probability") + theme_bw(9) +
  theme(legend.position = "top", strip.text = element_text(size = 7, margin = margin(1, 0, 1, 0)), panel.grid.minor = element_blank(),
        legend.key.size = unit(8, "pt"))

## ---- c / S: divergence times
read_cfg <- function(cfg) {
  fs <- Sys.glob(file.path(E, "runs", cfg, sprintf("chain*-%s-state-run-1.log", cfg)))
  d <- rbindlist(lapply(fs, function(f) fread(f)[-(1:BURN)]))
  rbindlist(lapply(seq_len(nrow(pairs)), function(i)
    data.table(config = cfg, pair = pairs$pair[i], gap_type = pairs$gap_type[i],
               tau = d[[paste0("root_height_", pairs$pop1[i])]] * 1000)))
}
tt <- rbindlist(lapply(names(cfg_lab), read_cfg)); tt[, pair := factor(pair, rev(lev))]
tt[, config := factor(cfg_lab[config], cfg_lab)]
pc <- ggplot(tt[config == "Main prior"], aes(tau, pair, fill = gap_type)) +
  geom_density_ridges(scale = 1.6, rel_min_height = 0.005, colour = "grey20", linewidth = 0.2, alpha = 0.85) +
  scale_fill_manual(values = COL, name = NULL) +
  labs(x = expression(paste(tau, " (subst. per site ", "\u00d7", 10^{-3}, ")")), y = NULL) +
  theme_bw(9) + theme(legend.position = "none", panel.grid.minor = element_blank())
pS <- ggplot(tt, aes(tau, pair, fill = gap_type)) +
  geom_density_ridges(scale = 1.6, rel_min_height = 0.005, colour = "grey20", linewidth = 0.2, alpha = 0.85) +
  facet_wrap(~config, nrow = 1) + scale_fill_manual(values = COL, name = NULL) +
  labs(x = expression(paste(tau, " (substitutions per site ", "\u00d7", 10^{-3}, ")")), y = NULL) +
  theme_bw(9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

## ---- d: co-assignment
M <- as.matrix(fread(file.path(E, "summary/coassignment_main.tsv")), rownames = 1)
cm <- as.data.table(as.table(M)); setnames(cm, c("a", "b", "p"))
cm[, a := factor(a, lev)][, b := factor(b, rev(lev))]
pd <- ggplot(cm, aes(a, b, fill = p)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(a == rev(lev)[as.integer(b)] | p < 0.05, "", sprintf("%.2f", p))), size = 1.7,
            colour = ifelse(cm$p > 0.5, "white", "black")) +
  scale_fill_gradient(low = "white", high = "grey15", limits = c(0, 1), name = "P(shared)") +
  labs(x = NULL, y = NULL) + coord_equal() + theme_bw(9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
        axis.text = element_text(colour = ifelse(lev %in% pairs[lgm_land_bridge == "yes", pair], COL[1], COL[2])))
# colour y-axis labels in the reversed order
pd <- pd + theme(axis.text.y = element_text(colour = rev(ifelse(lev %in% pairs[lgm_land_bridge == "yes", pair], COL[1], COL[2]))),
                 axis.text.x = element_text(angle = 45, hjust = 1, colour = ifelse(lev %in% pairs[lgm_land_bridge == "yes", pair], COL[1], COL[2])))

fig <- (pb | pc | pd) + plot_layout(widths = c(1, 1.1, 1.25)) + plot_annotation(tag_levels = "a")
figS <- (pbS / pS) + plot_layout(heights = c(1, 1.3)) + plot_annotation(tag_levels = "a")
for (ext in c("pdf", "png")) {
  ggsave(file.path(O, paste0("ecoevolity_pairs_map.", ext)), pmap, width = 7.2, height = 5.2, dpi = 400)
  ggsave(file.path(O, paste0("ecoevolity_shared_divergence.", ext)), fig, width = 7.5, height = 3.0, dpi = 400)
  ggsave(file.path(O, paste0("ecoevolity_times_all_priors.", ext)), figS, width = 9, height = 6.2, dpi = 400)
}
cat("written to", O, "\n")
