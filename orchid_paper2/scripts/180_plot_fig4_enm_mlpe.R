#!/usr/bin/env Rscript
# Fig. 4: habitat suitability through time (MaxEnt, all populations) and isolation-by-resistance support.
# a-d: enm_v2_maxent/all/suit_{current,mh_gcm_mean,lgm_gcm_mean,lig}.tif (scripts/167), masked to land at
#      present sea level (a, b, d) or the -120 m LGM shoreline (c) from ETOPO1
#      (27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc), as in scripts/169.
# e:   27_habitat_vs_landbridge/mlpe/mlpe_{all,pam,pap_psa}.tsv (scripts/170, job 17559225): dAICc of the best
#      variant per surface class; point size = summed resampling top-model frequency of the class.
# commonality_{all,pam,pap_psa}.tsv is copied to Fig4_commonality_all_sets.tsv for Table S8 (not plotted).
# Population points: 27_habitat_vs_landbridge/population_groups.tsv; palette 24_rad_beast_orc_nuclear/postprocess_config/palette.tsv
# Run on a compute node: srun --partition=ycga_long --mem=32G Rscript scripts/180_plot_fig4_enm_mlpe.R
suppressPackageStartupMessages({library(terra); library(sf); library(data.table); library(ggplot2); library(patchwork)})
root <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
out  <- file.path(root, "display_sources/figures")
source(file.path(root, "scripts/180_map_helpers.R"))

## ---- maps a-d ----
enm <- file.path(root, "enm_v2_maxent/all")
periods <- list(current = list(f = "suit_current.tif", lab = "Present", lgm = FALSE),
                mh  = list(f = "suit_mh_gcm_mean.tif", lab = "Mid-Holocene", lgm = FALSE),
                lgm = list(f = "suit_lgm_gcm_mean.tif", lab = "LGM (−120 m shoreline)", lgm = TRUE),
                lig = list(f = "suit_lig.tif", lab = "Last Interglacial", lgm = FALSE))
maps <- lapply(periods, function(p) suit_map(file.path(enm, p$f), p$lab, lgm = p$lgm, show_legend = FALSE, psize = 0.9))
leg_map <- suit_map(file.path(enm, periods$current$f), "", lgm = FALSE, show_legend = TRUE)
# 2026-12-21: km scale bar in panel a only; a-d share one extent. Open sea, top right.
maps$current <- maps$current + scale_bar(1000, 148, 20, text_pt = 6.5, gap = 1.5)
leg <- cowplot_free_legend(leg_map)

## ---- e: MLPE ----
sets <- c(all = "All populations (n = 29)", pam = "PAM (n = 11)", pap_psa = "PAP + PSA (n = 18)")
set_expr <- c(all = "'All populations (n = 29)'", pam = "'PAM (n = 11)'", pap_psa = "'PAP + PSA (n = 18)'")
cls_of <- function(m) {
  fifelse(m == "ibd", "IBD",
  fifelse(m == "same_island", "Same island",
  fifelse(m == "same_paic", "Same PAIC",
  fifelse(grepl("^coast_present", m), "Present coastline",
  fifelse(grepl("^suit_current", m), "Present suitability",
  fifelse(grepl("^suit_mh", m), "MH suitability",
  fifelse(grepl("^suit_lig", m), "LIG suitability",
  fifelse(grepl("^coast_lgm_sea[0-9]+$", m), "LGM coastline",
  fifelse(grepl("^suit_lgm_(exp|lin)", m), "LGM suitability (GCM mean)",
  fifelse(grepl("^suit_lgm_(cc|me|mr)_", m), "LGM suitability (single GCM)",
  fifelse(grepl("^ibd\\+same_", m), "IBD + same island/PAIC",
  fifelse(grepl("^ibd\\+", m), "IBD + resistance surface",
  fifelse(grepl("^coast_lgm.*\\+suit_lgm", m), "LGM coastline + LGM suitability", NA_character_)))))))))))))
}
cls_order <- c("IBD", "Same island", "Same PAIC", "IBD + same island/PAIC", "Present coastline", "Present suitability",
               "MH suitability", "LIG suitability", "LGM coastline", "LGM suitability (GCM mean)",
               "LGM suitability (single GCM)", "LGM coastline + LGM suitability", "IBD + resistance surface")
grp <- c("IBD" = "Distance/grouping", "Same island" = "Distance/grouping", "Same PAIC" = "Distance/grouping",
         "IBD + same island/PAIC" = "Distance/grouping", "Present coastline" = "Present / interglacial",
         "Present suitability" = "Present / interglacial", "MH suitability" = "Present / interglacial",
         "LIG suitability" = "Present / interglacial", "LGM coastline" = "LGM", "LGM suitability (GCM mean)" = "LGM",
         "LGM suitability (single GCM)" = "LGM", "LGM coastline + LGM suitability" = "LGM",
         "IBD + resistance surface" = "Two-predictor")
ml <- rbindlist(lapply(names(sets), function(s) fread(file.path(root, "27_habitat_vs_landbridge/mlpe", paste0("mlpe_", s, ".tsv")))[, set := s]))
ml[, cls := cls_of(model)]
stopifnot(!anyNA(ml$cls))
best <- ml[order(dAICc), .SD[1], by = .(set, cls)]
freq <- ml[, .(top_freq = sum(boot_top_freq)), by = .(set, cls)]
best <- merge(best, freq, by = c("set", "cls"))
fwrite(best[order(set, dAICc), .(set, cls, best_model = model, AICc, dAICc, beta, top_freq)], file.path(out, "Fig4e_mlpe_class_summary.tsv"), sep = "\t")
best[, `:=`(cls_f = factor(cls, rev(cls_order)), set_f = factor(set, names(sets), set_expr[names(sets)]),
            grp_f = factor(grp[cls], c("Distance/grouping", "Present / interglacial", "LGM", "Two-predictor")))]
grp_col <- c("Distance/grouping" = "#BDBDBD", "Present / interglacial" = "#9ECAE1", "LGM" = "#2171B5", "Two-predictor" = "#252525")  # 2026-12-16: avoid species hues (orange/green/purple)
cap <- 30
best[, x := pmin(dAICc, cap)]
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 9), legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
        axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3))
pe <- ggplot(best, aes(x, cls_f)) +
  annotate("rect", xmin = -Inf, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_segment(aes(x = 0, xend = x, yend = cls_f), colour = "grey75", linewidth = .25) +
  geom_point(aes(size = top_freq, fill = grp_f), shape = 21, stroke = .25) +
  geom_text(data = best[dAICc > cap], aes(label = sprintf("%.0f", dAICc)), hjust = -.4, size = 1.8) +
  scale_size(range = c(.7, 3.6), breaks = c(0, .2, .4, .6, .8), limits = c(0, 1), name = "Resampling\ntop-model freq.") +
  scale_fill_manual(values = grp_col, name = NULL) +
  scale_x_continuous(limits = c(0, cap + 4), breaks = c(0, 10, 20, 30)) +
  facet_wrap(~set_f, nrow = 1, labeller = label_parsed) +
  labs(x = expression(Delta*AICc~"(best variant per class)"), y = NULL) +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 2.2)), size = guide_legend(order = 2)) +
  th + theme(legend.position = "right", panel.spacing = unit(3, "mm"))

## ---- commonality (reported in Table S8, not plotted) ----
cm <- rbindlist(lapply(names(sets), function(s) fread(file.path(root, "27_habitat_vs_landbridge/mlpe", paste0("commonality_", s, ".tsv")))[, set := s]))
fwrite(cm, file.path(out, "Fig4_commonality_all_sets.tsv"), sep = "\t")

## ---- assemble ----
tagm <- function(p, t) p + labs(tag = t) + theme(plot.tag.position = c(0, 1), plot.tag = element_text(face = "bold", size = 7.5, hjust = 0, vjust = 1))
ttl <- function(p, t, lab) p + labs(title = bquote(bold(.(t))~~.(lab)))
mapblock <- wrap_plots(ttl(maps$current, "a", periods$current$lab), ttl(maps$mh, "b", periods$mh$lab),
                       ttl(maps$lgm, "c", periods$lgm$lab), ttl(maps$lig, "d", periods$lig$lab), nrow = 1)
fig <- wrap_elements(full = mapblock) / leg / wrap_elements(full = tagm(pe, "e")) + plot_layout(heights = c(1.05, .09, 1.55))
ggsave(file.path(out, "Fig4.pdf"), fig, width = 17, height = 13.3, units = "cm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "Fig4.png"), fig, width = 17, height = 13.3, units = "cm", dpi = 350, bg = "white")
print(best[order(set, dAICc), .(set, cls, model, dAICc = round(dAICc, 2), top_freq)])
print(cm)
