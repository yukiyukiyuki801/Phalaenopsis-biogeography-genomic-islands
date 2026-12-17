#!/usr/bin/env Rscript
# Fig. S7: timing sensitivity.
#   a  LR04 benthic d18O with glacial (even MIS) stages and MCC node median ages (Givnish, Zhang)
#   b  fraction of nodes in glacial stages over 100 posterior trees vs age-local circular-shift null
#   c  power of the glacial test
#   d  ecoevolity: prior vs posterior number of divergence events under five prior settings
#   e  ecoevolity: posterior divergence times (tau) per population pair under the five priors
# a-c: same inputs and drawing code as scripts/183 (29_newtree_reruns/climate; jobs 17569355, scripts/175).
# d-e: same inputs and drawing code as scripts/177 (summary/number_of_events.tsv; runs/<cfg>/chain*-<cfg>-state-run-1.log,
#      burn-in 101 samples per chain), restyled for one 17-cm page.
# Usage: Rscript scripts/205_plot_figS7_timing_sensitivity.R <ecoevolity_dir> [output_stem]
#   placeholder (2026-12-16): <ecoevolity_dir> = 28_ecoevolity/superseded_v3_geographic_pairs, stem FigS7_PLACEHOLDER_ecoevolity
#   final: Rscript scripts/205_plot_figS7_timing_sensitivity.R 28_ecoevolity FigS7   (after the 10-pair run and scripts/176)
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
suppressPackageStartupMessages(library(ggridges))
args <- commandArgs(trailingOnly = TRUE)
E <- if (length(args) >= 1) args[1] else file.path(ROOT, "28_ecoevolity")
if (!grepl("^/", E)) E <- file.path(ROOT, E)
stem <- if (length(args) >= 2) args[2] else "FigS7"
th <- th_supp()

## ---------------- a-c (glacial timing; as scripts/183) ----------------
cd <- file.path(ROOT, "29_newtree_reruns/climate")
tb <- function(f) fread(file.path(cd, "node_climate_v2/tables", f))
grid <- tb("climate_grid_classified_v2.tsv")[age_kyr <= 3200]
mcc  <- tb("mcc_nodes_collapsed_classes_v2.tsv")
obs  <- tb("primary_observed_by_posterior_tree_v2.tsv")[group == "All nodes" & category == "Glacial"]
pt   <- tb("primary_glacial_test_v2.tsv")
pw   <- fread(file.path(cd, "power/glacial_test_power_newtree.tsv"))
cal_lab <- c(givnish = "Givnish calibration", zhang = "Zhang calibration")
ccol <- c(givnish = "#0072B2", zhang = "grey25")   # no orange/green/purple: reserved for species

r <- rle(grid$lr04_mis); ends <- cumsum(r$lengths); starts <- c(1, head(ends, -1) + 1)
gl <- data.table(xmin = grid$age_kyr[starts], xmax = grid$age_kyr[ends], cls = r$values)[cls == "Glacial"]
yr <- range(grid$d18Obenth)
mcc[, y := fifelse(calibration == "givnish", yr[1] - .12 * diff(yr), yr[1] - .26 * diff(yr))]
pa <- ggplot() +
  geom_rect(data = gl, aes(xmin = xmin / 1000, xmax = xmax / 1000, ymin = -Inf, ymax = Inf, fill = "Glacial stage (even MIS)"), alpha = .25) +
  scale_fill_manual(values = "#56B4E9", name = NULL) +
  geom_line(data = grid, aes(age_kyr / 1000, d18Obenth), linewidth = .25, colour = "grey20") +
  geom_segment(data = mcc, aes(x = median_age_kyr / 1000, xend = median_age_kyr / 1000, y = y - .045 * diff(yr), yend = y + .045 * diff(yr),
                                 colour = calibration), linewidth = .35) +
  scale_colour_manual(values = ccol, labels = c(givnish = "Givnish MCC node ages", zhang = "Zhang MCC node ages"), name = NULL) +
  scale_x_reverse(expand = expansion(mult = c(.005, .005))) + scale_y_reverse() +
  labs(x = "Age (Ma)", y = expression("LR04"~delta^textstyle("18")*O~"(‰)")) +
  guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2)) +
  th + theme(legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, 1, 0),
             legend.key.width = unit(3, "mm"))

obs[, cal := factor(calibration, names(cal_lab), cal_lab)]
pt[, cal := factor(calibration, names(cal_lab), cal_lab)]
pt[, lab := sprintf("italic(p) == '%.2f'", p_enriched_one_sided)]
pb <- ggplot(obs, aes(cal, observed_fraction)) +
  geom_violin(aes(fill = calibration), colour = NA, alpha = .35, width = .8) +
  geom_boxplot(width = .12, outlier.size = .3, linewidth = .3, fill = "white") +
  geom_errorbar(data = pt, aes(x = cal, ymin = null_q025, ymax = null_q975), inherit.aes = FALSE,
                width = .08, colour = "black", linewidth = .4, position = position_nudge(x = .3)) +
  geom_point(data = pt, aes(cal, null_mean_fraction), inherit.aes = FALSE, shape = 18, size = 2, position = position_nudge(x = .3)) +
  geom_text(data = pt, aes(cal, 0.86, label = lab), inherit.aes = FALSE, size = 6.5 * PT, parse = TRUE) +
  annotate("text", x = 0.45, y = 1.0, hjust = 0, vjust = 1, size = TXT6, lineheight = .9,
           label = "Violin/box: observed (100 posterior trees)\nDiamond/bar: age-local null mean, 95% interval") +
  scale_fill_manual(values = ccol, guide = "none") +
  scale_y_continuous(limits = c(0.18, 1.0), labels = function(x) x * 100) +
  labs(x = NULL, y = "Nodes in glacial stages (%)") + th

pw[, cal := factor(calibration, names(cal_lab), cal_lab)]
pw[, mode_f := factor(mode, c("no_error", "posterior_error"), c("Exact node ages", "Posterior dating error"))]
pc <- ggplot(pw, aes(q_moved_to_glacial, power_or_fpr, colour = calibration, linetype = mode_f, shape = mode_f)) +
  geom_hline(yintercept = .05, linewidth = .25, colour = "grey60", linetype = 3) +
  geom_line(linewidth = .4) + geom_point(size = 1.2) +
  scale_colour_manual(values = ccol, labels = cal_lab, name = NULL) +
  scale_linetype_manual(values = c(1, 2), name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Fraction of nodes moved into glacial stages", y = expression("Power ("*italic(p)*" < 0.05)")) +
  th + theme(legend.position = "inside", legend.position.inside = c(.99, .5), legend.justification = c(1, .5),
             legend.background = element_blank(), legend.spacing.y = unit(0, "mm"), legend.key.height = unit(2.6, "mm"))

## ---------------- d-e (ecoevolity prior sensitivity; as scripts/177) ----------------
BURN <- 101
pairs <- fread(file.path(E, "population_pairs.tsv"))
pairs[, gap_type := ifelse(lgm_land_bridge == "yes", "LGM land bridge", "Persistent sea gap")]
COL <- c("LGM land bridge" = "#B2182B", "Persistent sea gap" = "#2166AC")   # 2026-12-16: match Fig. 3 (scripts/177)
lev <- c(pairs[lgm_land_bridge == "yes", pair], pairs[lgm_land_bridge != "yes", pair])
cfg_lab <- c(main = "Main prior", dpmean = "DP: mean 5 events", dpone = "DP: 50% on 1 event",
             time0005 = "Time: mean 0.0005", time01 = "Time: mean 0.01")
k <- fread(file.path(E, "summary/number_of_events.tsv"))
kl <- melt(k, id.vars = c("config", "n_events"), measure.vars = c("prior", "posterior"), variable.name = "dist", value.name = "p")
kl[, config := factor(cfg_lab[config], cfg_lab)]
pd <- ggplot(kl, aes(factor(n_events), p, fill = dist)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  facet_wrap(~config, nrow = 1) +
  scale_fill_manual(values = c(prior = "grey70", posterior = "grey20"), labels = c("Prior", "Posterior"), name = NULL) +
  scale_x_discrete(breaks = function(b) b[as.integer(b) %% 2 == 1]) +
  scale_y_continuous(expand = expansion(mult = c(0, .05))) +
  labs(x = "Number of divergence events", y = "Probability") +
  th + theme(legend.position = "inside", legend.position.inside = c(0.005, 1), legend.justification = c(0, 1),
             legend.background = element_blank(), panel.spacing.x = unit(2, "mm"))

read_cfg <- function(cfg) {
  fs <- Sys.glob(file.path(E, "runs", cfg, sprintf("chain*-%s-state-run-1.log", cfg)))
  d <- rbindlist(lapply(fs, function(f) fread(f)[-(1:BURN)]))
  rbindlist(lapply(seq_len(nrow(pairs)), function(i)
    data.table(config = cfg, pair = pairs$pair[i], gap_type = pairs$gap_type[i],
               tau = d[[paste0("root_height_", pairs$pop1[i])]] * 1000)))
}
tt <- rbindlist(lapply(names(cfg_lab), read_cfg)); tt[, pair := factor(pair, rev(lev))]
tt[, config := factor(cfg_lab[config], cfg_lab)]
pe <- ggplot(tt, aes(tau, pair, fill = gap_type)) +
  geom_density_ridges(scale = 1.6, rel_min_height = 0.005, colour = "grey20", linewidth = 0.2, alpha = 0.85) +
  facet_wrap(~config, nrow = 1) + scale_fill_manual(values = COL, name = NULL) +
  scale_y_discrete(expand = expansion(add = c(0.3, 1.4))) +
  labs(x = expression(tau~"(substitutions per site"~"×"~10^textstyle("−3")*")"), y = NULL) +
  th + theme(legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, 2, 0),
             panel.grid.major.x = element_line(linewidth = .2, colour = "grey90"), panel.spacing.x = unit(2, "mm"))

fig <- pa / (pb | pc) / pd / pe +
  plot_layout(heights = c(3.2, 4.6, 3.3, 5.6)) + plot_annotation(tag_levels = "a")
save_supp(fig, stem, 17, 21.5, align = FALSE)
cat("ecoevolity dir:", E, "\n")
