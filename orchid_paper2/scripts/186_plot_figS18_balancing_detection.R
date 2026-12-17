#!/usr/bin/env Rscript
# Fig. S18: detection power for SLiM balanced loci and background false-positive rate,
# by classifier threshold, distance from the selected site and timing of selection.
# Inputs: 25_robustness/balancing_detection_snvonly/<pair>_detection_bgcal.tsv
#   (scripts/160_balancing_detection.py --bg-calibration, job 17492606; background = calibrated
#    mu-CV msprime loci under the plain moments model; k = 15 balanced loci per replicate; 300 replicates).
# Usage: Rscript scripts/186_plot_figS18_balancing_detection.R
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
root <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
out  <- file.path(root, "display_sources/figures")
pairs <- c("PAM-PAP", "PAM-PSA", "PAP-PSA")
pair_lab <- c("PAM-PAP" = "italic('P. amabilis')~'–'~italic('P. aphrodite')",
              "PAM-PSA" = "italic('P. amabilis')~'–'~italic('P. sanderiana')",
              "PAP-PSA" = "italic('P. aphrodite')~'–'~italic('P. sanderiana')")
d <- rbindlist(lapply(pairs, function(p)
  fread(file.path(root, "25_robustness/balancing_detection_snvonly", paste0(p, "_detection_bgcal.tsv")))[, pair := p]))
d[, c("s", "timing") := tstrsplit(scenario, "_")]
d[, s := as.numeric(sub("^s", "", s))]
d[, fpr := fp_background_balancing / n_background]
# power: selected scenarios (s > 0), pooled over s (power did not vary with s); mean and 95% replicate range
pw <- d[s > 0, .(power = mean(power_balancing), lo = quantile(power_balancing, .025), hi = quantile(power_balancing, .975)),
        by = .(pair, timing, distance, tail)]
fp <- d[, .(fpr = mean(fpr), lo = quantile(fpr, .025), hi = quantile(fpr, .975)), by = .(pair, tail)]
pw_s <- d[, .(power = mean(power_balancing)), by = .(pair, s, timing, distance, tail)]
fwrite(pw, file.path(out, "FigS18_power_summary.tsv"), sep = "\t")
fwrite(fp, file.path(out, "FigS18_fpr_summary.tsv"), sep = "\t")
fwrite(pw_s, file.path(out, "FigS18_power_by_s.tsv"), sep = "\t")

lab_t <- function(x) factor(sprintf("%g%%", x * 100), c("25%", "10%", "5%"))
pw[, `:=`(tail_f = lab_t(tail), pair_f = factor(pair, pairs, pair_lab[pairs]),
          timing_f = factor(timing, c("ancient", "atsplit"), c("Selection predates split", "Selection from split")),
          dist_f = factor(distance / 1000, c(0, 1, 5, 20), c("0\n(inside)", "1", "5", "20")))]
fp2 <- rbindlist(lapply(c("ancient", "atsplit"), function(t) copy(fp)[, timing := t]))
fp2[, `:=`(tail_f = lab_t(tail), pair_f = factor(pair, pairs, pair_lab[pairs]),
           timing_f = factor(timing, c("ancient", "atsplit"), c("Selection predates split", "Selection from split")))]
tcol <- c("25%" = "#0072B2", "10%" = "#E69F00", "5%" = "#CC79A7")
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7),
        panel.border = element_rect(fill = NA, linewidth = .3), axis.line = element_blank(),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7))
pd <- position_dodge(width = .5)
p <- ggplot(pw, aes(dist_f, power, colour = tail_f, group = tail_f)) +
  geom_rect(data = fp2, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = tail_f), inherit.aes = FALSE, alpha = .12) +
  geom_hline(data = fp2, aes(yintercept = fpr, colour = tail_f), linetype = 2, linewidth = .3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = pd, linewidth = .35, alpha = .6) +
  geom_line(position = pd, linewidth = .4) +
  geom_point(position = pd, size = 1.4) +
  scale_colour_manual(values = tcol, name = "Classifier threshold") +
  scale_fill_manual(values = tcol, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .04))) +
  facet_grid(timing_f ~ pair_f, labeller = labeller(pair_f = label_parsed)) +
  labs(x = "Distance of RAD locus from selected site (kb)", y = "Fraction called balancing-like") +
  th + theme(legend.position = "top")
ggsave(file.path(out, "FigS18.pdf"), p, width = 17, height = 10, units = "cm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "FigS18.png"), p, width = 17, height = 10, units = "cm", dpi = 400, bg = "white")
print(pw[order(pair, timing, tail, distance), .(pair, timing, distance, tail, power = round(power, 3), lo, hi)])
print(fp[order(pair, tail)])
print(dcast(pw_s[distance == 0 & timing == "ancient" & tail == .25], pair ~ s, value.var = "power"))
