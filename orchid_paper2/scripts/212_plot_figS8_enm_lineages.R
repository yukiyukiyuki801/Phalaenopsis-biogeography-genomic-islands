#!/usr/bin/env Rscript
# Fig. S8 (copy of scripts/184 writing to figures_supp_v2/FigS8, panel letters as 9.6-pt bold tags): MaxEnt suitability per lineage (PAM; PAP + PSA): present, mid-Holocene (GCM mean),
# LGM (GCM mean, -120 m shoreline), LIG, and MESS for the LGM (mean of CCSM4, MIROC-ESM, MPI-ESM-P).
# Inputs: enm_v2_maxent/{pam,pap_psa}/suit_{current,mh_gcm_mean,lgm_gcm_mean,lig}.tif, mess_lgm_{cc,me,mr}.tif
#         (scripts/167); ETOPO1 land masks as in scripts/169; populations 27_habitat_vs_landbridge/population_groups.tsv.
# Run on a compute node: srun --partition=ycga_long --mem=32G Rscript scripts/212_plot_figS8_enm_lineages.R
suppressPackageStartupMessages({library(terra); library(sf); library(data.table); library(ggplot2); library(patchwork)})
root <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
out  <- file.path(root, "display_sources/figures_supp_v2")
source(file.path(root, "scripts/180_map_helpers.R"))
TAGTH <- theme(plot.tag = element_text(face = "bold", size = 9.6, family = "Helvetica", hjust = 0, vjust = 1), plot.tag.position = c(0.005, 0.995),
               plot.title = element_text(hjust = 0.5), plot.background = element_rect(fill = "white", colour = NA))
lin <- list(pam = list(lab = "P. amabilis", sp = "PAM"), pap_psa = list(lab = "P. aphrodite + P. sanderiana", sp = c("PAP", "PSA")))
per <- list(c("suit_current.tif", "Present", FALSE), c("suit_mh_gcm_mean.tif", "Mid-Holocene", FALSE),
            c("suit_lgm_gcm_mean.tif", "LGM", TRUE), c("suit_lig.tif", "Last Interglacial", FALSE))
mess_scale <- scale_fill_gradient2(low = "#B2182B", mid = "#F7F7F7", high = "#2166AC", midpoint = 0, limits = c(-50, 50),
                                   oob = scales::squish, name = "LGM MESS",
                                   guide = guide_colourbar(barwidth = unit(25, "mm"), barheight = unit(2.5, "mm"), title.vjust = .9))
letters_used <- letters; k <- 0; panels <- list(); stats <- list()
for (l in names(lin)) {
  d <- file.path(root, "enm_v2_maxent", l)
  for (p in per) {
    k <- k + 1
    pl <- suit_map(file.path(d, p[1]), "", lgm = as.logical(p[3]), show_legend = FALSE, species = lin[[l]]$sp, psize = .8, fact = 3)
    panels[[k]] <- pl + labs(title = p[2], tag = letters[k]) + TAGTH
  }
  k <- k + 1
  ms <- rast(file.path(d, c("mess_lgm_cc.tif", "mess_lgm_me.tif", "mess_lgm_mr.tif")))
  ms <- crop(ms, ext(MAP_EXT)); ms[is.infinite(ms)] <- NA
  e <- etopo_on(ms[[1]]); land <- e >= -120
  msm <- mask(mean(ms, na.rm = TRUE), land, maskvalues = FALSE)
  anyneg <- mask(min(ms, na.rm = TRUE) < 0, land, maskvalues = FALSE)
  stats[[l]] <- data.table(lineage = l, pct_lgm_land_mess_mean_neg = 100 * global(msm < 0, "mean", na.rm = TRUE)[[1]],
                           pct_lgm_land_any_gcm_neg = 100 * global(anyneg, "mean", na.rm = TRUE)[[1]])
  dd <- as.data.table(as.data.frame(aggregate(msm, 3, mean, na.rm = TRUE), xy = TRUE, na.rm = TRUE)); names(dd)[3] <- "v"
  panels[[k]] <- base_map(dd, "", lgm = TRUE, mess_scale, show_legend = FALSE, species = lin[[l]]$sp, psize = .8) +
    labs(title = "LGM MESS", tag = letters[k]) + TAGTH
}
# 2026-12-21: km scale bar in panel a only; all ten maps share one extent. Open sea, top right.
panels[[1]] <- panels[[1]] + scale_bar(1000, 148, 20, text_pt = 6.5, gap = 1.5)
row_lab <- function(t) wrap_elements(full = grid::textGrob(t, rot = 90, gp = grid::gpar(fontsize = 7, fontface = "italic", fontfamily = "Helvetica")))
dummy <- data.table(x = 120, y = 0, v = 0)
leg_sp   <- get_legend_grob(base_map(dummy, "", FALSE, scale_fill_gradient(guide = "none"), TRUE))
leg_suit <- get_legend_grob(base_map(dummy, "", FALSE, suit_scale(25), TRUE, points = FALSE) + theme(legend.title.position = "top"))
leg_mess <- get_legend_grob(base_map(dummy, "", TRUE, mess_scale, TRUE, points = FALSE) + theme(legend.title.position = "top"))
fig <- wrap_plots(c(list(row_lab(lin$pam$lab)), panels[1:5], list(row_lab(lin$pap_psa$lab)), panels[6:10]),
                  nrow = 2, widths = c(.08, 1, 1, 1, 1, 1)) /
  (wrap_elements(full = leg_sp) | wrap_elements(full = leg_suit) | wrap_elements(full = leg_mess) + plot_layout(widths = c(1.2, 1, 1))) +
  plot_layout(heights = c(1, .14))
fig <- fig & theme(plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(out, "FigS8.pdf"), fig, width = 17, height = 9.2, units = "cm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "FigS8.png"), fig, width = 17, height = 9.2, units = "cm", dpi = 400, bg = "white")
st <- rbindlist(stats); print(st); fwrite(st, file.path(out, "qa", "FigS8_mess_summary.tsv"), sep = "\t")
