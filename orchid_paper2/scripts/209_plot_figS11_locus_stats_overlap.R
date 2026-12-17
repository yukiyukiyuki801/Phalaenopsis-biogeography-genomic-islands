#!/usr/bin/env Rscript
# Fig. S11: RAD-locus statistics and recurrence of outlier loci across comparisons.
#   a-d  per-locus Hudson FST, dXY (pairwise) and species-specific pi, Tajima's D (violin + box), nuclear loci
#        (results/rad_locus_statistics_snvonly/rad_locus_statistics.tsv; same data and long format as scripts/43b)
#   e-i  observed number of loci shared by outlier sets (upper/lower 5%) vs 49,999 label permutations
#        (results/rad_locus_statistics_snvonly/pair_species_outlier_overlap_permutation_summary.tsv; scripts/52b):
#        bar = observed, dot = null mean, dashed line = upper 95% of the null; orange = above the 95% interval.
# Venn diagrams of the previous Fig. S21 are dropped. Usage: Rscript scripts/209_plot_figS11_locus_stats_overlap.R
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
th <- th_supp()
indir <- file.path(ROOT, "results/rad_locus_statistics_snvonly")

## ---------------- a-d ----------------
st <- fread(file.path(indir, "rad_locus_statistics.tsv"), na.strings = "NA")[chrom != "NC_017609.1"]
pl <- c("PAM-PAP", "PAM-PSA", "PAP-PSA")
sp2 <- function(p, k) sapply(strsplit(p, "-"), `[`, k)
long <- rbind(
  st[, .(pair, metric = "FST", series = "Pair statistic", value = hudson_fst)],
  st[, .(pair, metric = "dXY", series = "Pair statistic", value = dxy)],
  st[, .(pair, metric = "pi", series = sp2(pair, 1), value = pi_group1)],
  st[, .(pair, metric = "pi", series = sp2(pair, 2), value = pi_group2)],
  st[, .(pair, metric = "D", series = sp2(pair, 1), value = tajima_d_group1)],
  st[, .(pair, metric = "D", series = sp2(pair, 2), value = tajima_d_group2)])[!is.na(value)]
long[, pair := factor(pair, pl, sub("-", "–\n", pl))]
long[, series := factor(series, c("Pair statistic", "PAM", "PAP", "PSA"))]
fillv <- c("Pair statistic" = "grey60", SPC); colv <- c("Pair statistic" = "grey25", SPC)
ylab <- list(FST = expression("Hudson"~italic(F)[textstyle("ST")]), dXY = expression(italic(d)[textstyle("XY")]),
             pi = expression(pi), D = expression("Tajima's"~italic(D)))
vp <- function(m, legend = FALSE) {
  ggplot(long[metric == m], aes(pair, value, fill = series, colour = series, group = interaction(pair, series))) +
    geom_violin(position = position_dodge(width = .85), scale = "width", trim = TRUE, linewidth = .25, alpha = .55, width = .8) +
    geom_boxplot(position = position_dodge(width = .85), width = .16, outlier.shape = NA, linewidth = .25, alpha = .8) +
    scale_fill_manual(values = fillv, breaks = c("PAM", "PAP", "PSA"), name = NULL) +
    scale_colour_manual(values = colv, breaks = c("PAM", "PAP", "PSA"), name = NULL) +
    guides(fill = if (legend) guide_legend() else "none", colour = if (legend) guide_legend() else "none") +
    labs(x = NULL, y = ylab[[m]]) + th +
    theme(axis.text.x = element_text(size = 6.3, lineheight = .85))
}
rowA <- (vp("FST") | vp("dXY") | vp("pi", TRUE) | vp("D")) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "right", legend.margin = margin(-4, 0, 0, 0))

## ---------------- e-i ----------------
ov <- fread(file.path(indir, "pair_species_outlier_overlap_permutation_summary.tsv"))
ov[, lab := gsub("-", "–", overlap)]
ov[, lab := sub(" & ", " &\n", lab)]
ov[set_unit == "pair", lab := sub("All three", "All three\npairs", lab)]
ov[set_unit == "species", lab := sub("All three", "All three\nspecies", lab)]
ov[, sig := above_95pct_null_interval == "True" | above_95pct_null_interval == TRUE]
ov[, ptxt := fifelse(p_enriched_one_sided < 0.001, "italic(p) < 0.001", sprintf("italic(p) == '%.3f'", p_enriched_one_sided))]
mt <- c("High FST", "High dXY", "Low pi", "Low Tajima's D", "High Tajima's D")
ttl <- list("High FST" = expression("High"~italic(F)[textstyle("ST")]), "High dXY" = expression("High"~italic(d)[textstyle("XY")]),
            "Low pi" = expression("Low"~pi), "Low Tajima's D" = expression("Low Tajima's"~italic(D)),
            "High Tajima's D" = expression("High Tajima's"~italic(D)))
bp <- function(m, ylabels, show = FALSE) {
  z <- ov[metric == m]; z[, lab := factor(lab, rev(lab))]; z[, sig := factor(as.character(sig), c("TRUE", "FALSE"))]
  xmax <- max(z$observed_loci, z$null_q975_loci) * 1.9
  ggplot(z, aes(y = lab)) +
    geom_col(aes(x = observed_loci, fill = sig), width = .7) +
    geom_errorbar(aes(xmin = null_q975_loci, xmax = null_q975_loci, linetype = "Null upper 95%"), width = .8, colour = "#D62728", linewidth = .5) +
    geom_point(aes(x = null_mean_loci, shape = "Null mean"), colour = "grey20", size = 1) +
    geom_text(aes(x = pmax(observed_loci, null_q975_loci) + xmax * .03, label = ptxt), parse = TRUE, hjust = 0, size = TXT6) +
    scale_fill_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "grey75"), breaks = c("TRUE", "FALSE"),
                      labels = c("Observed, above null 95% interval", "Observed, within null"), name = NULL, drop = FALSE) +
    scale_linetype_manual(values = c("Null upper 95%" = "22"), name = NULL) +
    scale_shape_manual(values = c("Null mean" = 16), name = NULL) +
    scale_x_continuous(limits = c(0, xmax), expand = expansion(mult = c(0, 0)), breaks = scales::breaks_pretty(3)) +
    guides(fill = if (show) guide_legend(order = 1) else "none", shape = if (show) guide_legend(order = 2) else "none",
           linetype = if (show) guide_legend(order = 3) else "none") +
    labs(x = "Shared loci", y = NULL, title = ttl[[m]]) + th +
    theme(plot.title = element_text(size = 7, hjust = .5, margin = margin(0, 0, 1, 0)),
          axis.text.y = if (ylabels) element_text(size = 6.3, lineheight = .85) else element_blank(),
          axis.ticks.y = if (ylabels) element_line(linewidth = .3) else element_blank())
}
rowB <- (bp(mt[1], TRUE, TRUE) | bp(mt[2], FALSE) | bp(mt[3], TRUE) | bp(mt[4], FALSE) | bp(mt[5], FALSE)) +
  plot_layout(widths = rep(1, 5), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0), legend.spacing.x = unit(1, "mm"))

fig <- rowA / rowB + plot_layout(heights = c(1.25, 1)) + plot_annotation(tag_levels = "a")
save_supp(fig, "FigS11", 17, 12.5, align = FALSE)
fwrite(ov[, .(metric, overlap, observed_loci, null_mean_loci, null_q975_loci, p_enriched_one_sided, q_BH_all_20_tests, sig)],
       file.path(QAV2, "FigS11_overlap_values.tsv"), sep = "\t")
