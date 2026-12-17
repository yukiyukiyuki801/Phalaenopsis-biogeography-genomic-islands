#!/usr/bin/env Rscript
# Fig. S12: simulated null class counts and detection power of the balancing-like class.
#   a  observed loci per FST-dXY signature class vs 95% intervals (tick = median) of the neutral (homogeneous)
#      and barrier/linked-selection (heterogeneous) nulls, at 25/10/5% classifier thresholds
#      (side table written by scripts/181: source_data/figure_side_tables/FigS17_class_null_summary.tsv)
#   b  fraction of simulated balanced loci called balancing-like by distance from the selected site, timing and
#      threshold; dashed line and band = background false-positive rate, mean and 95% replicate range
#      (side tables written by scripts/186: FigS18_power_summary.tsv, FigS18_fpr_summary.tsv)
# Drawing follows scripts/181 (Fig. S17) and scripts/186 (Fig. S18), restyled for one page.
# Usage: Rscript scripts/210_plot_figS12_null_power.R
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
th <- th_supp() + theme(panel.border = element_rect(fill = NA, linewidth = .3), axis.line = element_blank(),
                        strip.text = element_text(size = 7), panel.spacing = unit(1.5, "mm"))
sd <- file.path(ROOT, "display_sources/source_data/figure_side_tables")
pairs <- c("PAM-PAP", "PAM-PSA", "PAP-PSA")
pair_lab <- c("PAM-PAP" = "italic('P. amabilis')~'–'~italic('P. aphrodite')",
              "PAM-PSA" = "italic('P. amabilis')~'–'~italic('P. sanderiana')",
              "PAP-PSA" = "italic('P. aphrodite')~'–'~italic('P. sanderiana')")
classes <- c("divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection")
class_short <- c(divergence_with_gene_flow = "DGF", allopatric_selection = "Allopatric",
                 recurrent_selection = "Recurrent", balancing_selection = "Balancing-\nlike")

## ---------------- a ----------------
ns <- fread(file.path(sd, "FigS17_class_null_summary.tsv"))
ns[, pair_f := factor(pair, pairs, pair_lab[pairs])]
ns[, cls_f := factor(cls, classes, class_short[classes])]
ns[, null_f := factor(null, c("homogeneous", "heterogeneous"), c("Neutral (homogeneous) null", "Barrier/linked-selection (heterogeneous) null"))]
ns[, tail_f := factor(sprintf("%d%% threshold", round(tail * 100)), c("25% threshold", "10% threshold", "5% threshold"))]
pd <- position_dodge(width = .62)
obs <- unique(ns[, .(pair_f, tail_f, cls_f, obs)])
pa <- ggplot(ns, aes(cls_f, group = null_f)) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = null_f), linewidth = 2, alpha = .75, position = pd) +
  geom_errorbar(aes(ymin = med, ymax = med), colour = "grey10", width = .28, linewidth = .4, position = pd) +
  geom_point(data = obs, aes(cls_f, obs, shape = "Observed"), inherit.aes = FALSE, fill = "black", size = 1.6) +
  scale_shape_manual(values = c(Observed = 23), name = NULL) +
  scale_colour_manual(values = c("#9ECAE1", "#08519C"), name = "Null 95% interval (tick = median):") +
  scale_y_continuous(breaks = scales::breaks_pretty(4), expand = expansion(mult = c(.04, .06))) +
  facet_grid(tail_f ~ pair_f, labeller = labeller(pair_f = label_parsed), scales = "free_y") +
  labs(x = NULL, y = "Loci per class") +
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2, override.aes = list(linewidth = 2.5))) +
  th + theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -2, 0),
             legend.title = element_text(size = 6.5), axis.text.x = element_text(size = 6.3, lineheight = .85))

## ---------------- b ----------------
pw <- fread(file.path(sd, "FigS18_power_summary.tsv")); fp <- fread(file.path(sd, "FigS18_fpr_summary.tsv"))
lab_t <- function(x) factor(sprintf("%g%%", x * 100), c("25%", "10%", "5%"))
pw[, `:=`(tail_f = lab_t(tail), pair_f = factor(pair, pairs, pair_lab[pairs]),
          timing_f = factor(timing, c("ancient", "atsplit"), c("Selection predates split", "Selection from split")),
          dist_f = factor(distance / 1000, c(0, 1, 5, 20), c("0 (inside)", "1", "5", "20")))]
fp2 <- rbindlist(lapply(c("ancient", "atsplit"), function(t) copy(fp)[, timing := t]))
fp2[, `:=`(tail_f = lab_t(tail), pair_f = factor(pair, pairs, pair_lab[pairs]),
           timing_f = factor(timing, c("ancient", "atsplit"), c("Selection predates split", "Selection from split")))]
tcol <- c("25%" = "black", "10%" = "#0072B2", "5%" = "#56B4E9")
pdb <- position_dodge(width = .5)
pb <- ggplot(pw, aes(dist_f, power, colour = tail_f, group = tail_f)) +
  geom_rect(data = fp2, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = tail_f), inherit.aes = FALSE, alpha = .12) +
  geom_hline(data = fp2, aes(yintercept = fpr, colour = tail_f), linetype = 2, linewidth = .3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = pdb, linewidth = .35, alpha = .6) +
  geom_line(position = pdb, linewidth = .4) + geom_point(position = pdb, size = 1.2) +
  scale_colour_manual(values = tcol, name = "Classifier threshold:") + scale_fill_manual(values = tcol, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .04))) +
  facet_grid(timing_f ~ pair_f, labeller = labeller(pair_f = label_parsed)) +
  labs(x = "Distance of RAD locus from selected site (kb)", y = "Fraction called balancing-like") +
  th + theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -2, 0),
             legend.title = element_text(size = 6.5), strip.text.x = element_blank())   # pair columns as in a

fig <- pa / pb + plot_layout(heights = c(3, 2)) + plot_annotation(tag_levels = "a")
save_supp(fig, "FigS12", 17, 19.5, align = FALSE)
