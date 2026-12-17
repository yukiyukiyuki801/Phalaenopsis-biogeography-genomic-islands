#!/usr/bin/env Rscript
# Fig. S2: compact convergence summary of the nuclear ORC BEAST 2 analyses
# (4 chains x 2 calibrations), replacing the 20-panel trace/density sheet.
#  a  rank-normalised bulk and tail ESS (pooled chains) and the smallest single-chain bulk ESS per parameter
#  b  rank-normalised split R-hat per parameter
#  c  agreement of majority-rule clades between chain pairs (Jaccard index)
#  d  posterior clade frequencies, Givnish vs Zhang calibration (pooled chains)
# Inputs : 24_rad_beast_orc_nuclear/final_summary/{givnish,zhang}_scalar_diagnostics.tsv,
#          tree_summaries/orc_nuclear_topology_agreement_by_chain.tsv, tree_summaries/orc_nuclear_clade_frequencies.tsv
# Output : display_sources/figures_supp_v2/FigS2.{pdf,png}
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUT <- file.path(R, "display_sources/figures_supp_v2")
SK <- "/home/ps2327/.claude/skills/nature-figure/scripts"; PY <- "/home/ps2327/miniconda3/bin/python3"
source(file.path(SK, "panel_alignment.R")); source(file.path(OUT, "source/align_patch.R"))
S <- file.path(R, "24_rad_beast_orc_nuclear/final_summary")
CAL <- c(givnish = "Givnish", zhang = "Zhang")
CALCOL <- c(Givnish = "#3B3B3B", Zhang = "#4C9CC4")
LAB <- c(posterior = "Posterior", likelihood = "Likelihood", prior = "Prior", treeLikelihood = "Tree likelihood",
         clockRate = "Clock rate", ucldStdev = "UCLD s.d.", kappa = "HKY kappa", gammaShape = "Gamma shape",
         proportionInvariant = "Prop. invariant", ORCRateStat.mean = "Branch-rate mean",
         ORCRateStat.variance = "Branch-rate variance", ORCRateStat.coefficientOfVariation = "Branch-rate CV",
         birthRate = "Birth rate", treeHeight = "Tree height", `mrca.age(ingroupTaxa)` = "Ingroup crown age")

d <- rbindlist(lapply(names(CAL), function(k) {
  x <- fread(file.path(S, paste0(k, "_scalar_diagnostics.tsv")))
  x[constant == FALSE][, calibration := CAL[[k]]]
}))
stopifnot(all(d$parameter %in% names(LAB)))   # monophyletic(ingroupTaxa) is constant (=1) and excluded
d[, par := factor(LAB[parameter], rev(LAB))]
ess <- melt(d, id.vars = c("par", "calibration"), measure.vars = c("ess_bulk", "ess_tail", "min_chain_ess_bulk"),
            variable.name = "metric", value.name = "ess")
ess[, metric := factor(metric, c("ess_bulk", "ess_tail", "min_chain_ess_bulk"),
                       c("Bulk ESS (pooled)", "Tail ESS (pooled)", "Min. bulk ESS (single chain)"))]

th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.text = element_text(size = 6.5, colour = "black"), axis.title = element_text(size = 7),
        axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.5),
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = .25), plot.margin = margin(3, 4, 3, 3))
dodge <- position_dodge(width = .55)
pa <- ggplot(ess, aes(ess, par, colour = calibration, shape = metric)) +
  geom_vline(xintercept = 200, linetype = 2, linewidth = .3, colour = "#B2182B") +
  geom_point(size = 1.3, position = dodge, stroke = .45) +
  scale_x_log10(limits = c(180, 6e4), breaks = c(200, 1000, 1e4, 5e4), labels = c("200", "1,000", "10,000", "50,000")) +
  scale_colour_manual(values = CALCOL, name = "Calibration") +
  scale_shape_manual(values = c(16, 1, 4), name = NULL) +
  labs(x = "Effective sample size (log scale)", y = NULL) + th +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.box.just = "center",
        legend.background = element_blank(), legend.key = element_blank())
pb <- ggplot(d, aes(rhat_rank, par, colour = calibration)) +
  geom_vline(xintercept = 1.01, linetype = 2, linewidth = .3, colour = "#B2182B") +
  geom_point(size = 1.3, position = position_dodge(width = .55)) +
  scale_colour_manual(values = CALCOL, guide = "none") +
  scale_x_continuous(limits = c(.999, 1.011), breaks = c(1, 1.005, 1.01), labels = c("1.000", "1.005", "1.010")) +
  labs(x = expression("Rank-normalised " * hat(italic(R))), y = NULL) + th +
  theme(axis.text.y = element_blank())

# c: chain-pair Jaccard of majority-rule clade sets, both calibrations (upper triangle)
j <- fread(file.path(S, "tree_summaries/orc_nuclear_topology_agreement_by_chain.tsv"))
j[, calibration := factor(CAL[scenario], CAL)]
pc <- ggplot(j, aes(factor(chain_b), factor(chain_a), fill = majority_clade_jaccard)) +
  geom_tile(colour = "white", linewidth = .5) +
  geom_text(aes(label = sprintf("%.2f", majority_clade_jaccard)), size = 6.5 / .pt,
            colour = ifelse(j$majority_clade_jaccard > .9, "white", "black")) +
  scale_fill_gradient(low = "#C6DBEF", high = "#08519C", limits = c(.75, 1), name = "Jaccard") +
  facet_wrap(~calibration, nrow = 1) + coord_equal() +
  labs(x = "Chain", y = "Chain") + th +
  theme(panel.grid.major.y = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "plain"), legend.position = "right",
        legend.key.height = unit(3.5, "mm"), legend.key.width = unit(2.2, "mm"), legend.background = element_blank())

# d: clade posterior frequencies under the two calibrations
cf <- fread(file.path(S, "tree_summaries/orc_nuclear_clade_frequencies.tsv"))
r <- cor(cf$givnish_frequency, cf$zhang_frequency)
pd <- ggplot(cf, aes(givnish_frequency, zhang_frequency)) +
  geom_abline(slope = 1, intercept = 0, linewidth = .3, colour = "grey60", linetype = 2) +
  geom_point(size = .9, alpha = .6, colour = "#08519C", stroke = 0) +
  annotate("text", x = 0, y = 1, hjust = 0, vjust = 1, size = 6.5 / .pt,
           label = sprintf("%d clades; r = %.3f", nrow(cf), r)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) + coord_equal() +
  labs(x = "Clade frequency, Givnish", y = "Clade frequency, Zhang") + th +
  theme(panel.grid.major.y = element_blank())

top <- (pa | pb) + plot_layout(widths = c(2.6, 1))
p <- (top / (pc | pd + plot_layout()) ) + plot_layout(heights = c(1.45, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9.6, face = "bold", family = "Helvetica"),
        plot.background = element_rect(fill = "white", colour = NA))
p[[2]] <- p[[2]] + plot_layout(widths = c(1.9, 1))
W <- 17 / 2.54; H <- 13 / 2.54
stem <- file.path(OUT, "FigS2")
ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = pdf, bg = "white", useDingbats = FALSE)
ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = 400, bg = "white")
fwrite(ess, file.path(OUT, "source/FigS2a_ess.tsv"), sep = "\t")
cat("wrote", stem, "\n")
