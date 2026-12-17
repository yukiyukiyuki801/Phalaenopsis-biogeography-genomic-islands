#!/usr/bin/env Rscript
# Fig. 5: locus FST-dXY signature classes and observed vs simulated class counts
# under the barrier/linked-selection (heterogeneous) null, 25% threshold.
# Also writes Fig. S17 (homogeneous and heterogeneous nulls, 25/10/5% thresholds).
# Inputs
#   results/rad_locus_statistics_snvonly/rad_locus_statistics.tsv  (single-base locus table)
#   25_robustness/class_null_snvonly/<pair>_{homogeneous,heterogeneous}_rho1_asc_mucvauto*_{null,observed}.tsv
#     final runs: homogeneous = job 17492603 (plain moments model, --ascertain, calibrated mu-CV);
#     heterogeneous = job 17550205 (--ascertain --no-growth, SC_2N2m refined constant-size model).
# Classifier reproduced from scripts/158_simulate_class_null_thresholds.py::classify (= 45b, central25).
# Usage: Rscript scripts/181_plot_fig5_classes_null.R
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
root <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
out  <- file.path(root, "display_sources/figures")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
nulldir <- file.path(root, "25_robustness/class_null_snvonly")
PLASTID <- "NC_017609.1"
pairs <- c("PAM-PAP", "PAM-PSA", "PAP-PSA")
pair_lab <- c("PAM-PAP" = "italic('P. amabilis')~'–'~italic('P. aphrodite')",
              "PAM-PSA" = "italic('P. amabilis')~'–'~italic('P. sanderiana')",
              "PAP-PSA" = "italic('P. aphrodite')~'–'~italic('P. sanderiana')")
classes <- c("divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection")
class_lab <- c(divergence_with_gene_flow = "Divergence with gene flow", allopatric_selection = "Allopatric selection",
               recurrent_selection = "Recurrent selection", balancing_selection = "Balancing-like",
               unclassified = "Unclassified")
class_short <- c(divergence_with_gene_flow = "DGF", allopatric_selection = "Allopatric",
                 recurrent_selection = "Recurrent", balancing_selection = "Balancing-like")
# Okabe-Ito
class_col <- c(divergence_with_gene_flow = "#E69F00", allopatric_selection = "#0072B2",
               recurrent_selection = "#CC79A7", balancing_selection = "#8C510A", unclassified = "grey78")  # 2026-12-16: brown, not PAP green

qn <- function(v, p) { x <- sort(v); x[max(1, ceiling(p * length(x)))] }
classify <- function(d, t) {
  fl <- qn(d$fst, t); fh <- qn(d$fst, 1 - t); dl <- qn(d$dxy, t); dh <- qn(d$dxy, 1 - t)
  alo <- qn(d$dxy, .5 - t / 2); ahi <- qn(d$dxy, .5 + t / 2)
  p1 <- c(qn(d$pi1, t), qn(d$pi1, 1 - t)); p2 <- c(qn(d$pi2, t), qn(d$pi2, 1 - t))
  one <- function(F, D, pi, pl, ph) {
    ifelse(F >= fh & D >= dh & pi <= pl, classes[1],
    ifelse(F >= fh & D > alo & D < ahi & pi <= pl, classes[2],
    ifelse(F >= fh & D <= dl & pi <= pl, classes[3],
    ifelse(F <= fl & D >= dh & pi >= ph, classes[4], "unclassified"))))
  }
  c1 <- one(d$fst, d$dxy, d$pi1, p1[1], p1[2]); c2 <- one(d$fst, d$dxy, d$pi2, p2[1], p2[2])
  list(cls = ifelse(c1 != "unclassified", c1, c2), thr = c(fl = fl, fh = fh, dl = dl, dh = dh, alo = alo, ahi = ahi))
}

## ---- observed loci ----
lt <- fread(file.path(root, "results/rad_locus_statistics_snvonly/rad_locus_statistics.tsv"), na.strings = c("NA", ""))
lt <- lt[chrom != PLASTID & !is.na(hudson_fst) & !is.na(dxy) & !is.na(pi_group1) & !is.na(pi_group2)]
lt[, `:=`(fst = hudson_fst, pi1 = pi_group1, pi2 = pi_group2)]
thr_list <- list()
for (p in pairs) {
  r <- classify(lt[pair == p], 0.25); lt[pair == p, cls := r$cls]
  thr_list[[p]] <- data.table(pair = p, t(r$thr))
}
thr <- rbindlist(thr_list)
obs_counts <- lt[, .N, by = .(pair, cls)]
fwrite(dcast(obs_counts, pair ~ cls, value.var = "N", fill = 0), file.path(out, "Fig5_observed_class_counts_check.tsv"), sep = "\t")

## ---- null files ----
pick <- function(p, mode) {
  f <- list.files(nulldir, sprintf("^%s_%s_rho1_asc_mucvauto[0-9.]+_null\\.tsv$", p, mode), full.names = TRUE)
  stopifnot(length(f) == 1); f
}
read_null <- function(p, mode) {
  fn <- pick(p, mode); fo <- sub("_null\\.tsv$", "_observed.tsv", fn)
  nl <- fread(fn, skip = 1); ob <- fread(fo)
  nl <- melt(nl[, c("replicate", "tail", classes), with = FALSE], id.vars = c("replicate", "tail"), variable.name = "cls", value.name = "n")
  ob <- melt(ob[, c("tail", classes), with = FALSE], id.vars = "tail", variable.name = "cls", value.name = "obs")
  s <- nl[, .(med = median(n), lo = quantile(n, .025, type = 7), hi = quantile(n, .975, type = 7),
              p_ge = NA_real_), by = .(tail, cls)]
  s <- merge(s, ob, by = c("tail", "cls"))
  # one-sided empirical P(sim >= obs) and P(sim <= obs)
  pp <- merge(nl, ob, by = c("tail", "cls"))[, .(p_ge = (sum(n >= obs) + 1) / (.N + 1), p_le = (sum(n <= obs) + 1) / (.N + 1)), by = .(tail, cls)]
  s[, p_ge := NULL]; s <- merge(s, pp, by = c("tail", "cls"))
  s[, `:=`(pair = p, null = mode, file = basename(fn))]
  s
}
ns <- rbindlist(lapply(pairs, function(p) rbindlist(lapply(c("homogeneous", "heterogeneous"), function(m) read_null(p, m)))))
ns[, pos := fifelse(obs > hi, "above", fifelse(obs < lo, "below", "within"))]
fwrite(ns[order(null, tail, pair, cls)], file.path(out, "FigS17_class_null_summary.tsv"), sep = "\t")

## check observed classifier reproduces 158 observed counts at 25%
chk <- merge(ns[null == "heterogeneous" & tail == 0.25, .(pair, cls, obs)],
             obs_counts[, .(pair, cls, N)], by = c("pair", "cls"), all.x = TRUE)
chk[is.na(N), N := 0]
if (any(chk$obs != chk$N)) { print(chk); stop("classifier does not reproduce observed counts") }

## ---- theme ----
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 9), legend.key.size = unit(3, "mm"),
        axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3))

## ---- Fig 5a ----
lt[, pair_f := factor(pair, pairs, pair_lab[pairs])]
thr[, pair_f := factor(pair, pairs, pair_lab[pairs])]
lt[, cls_f := factor(cls, c(classes, "unclassified"), class_lab[c(classes, "unclassified")])]
ncls <- lt[, .(n = .N, k = sum(cls != "unclassified")), by = pair_f]
pa <- ggplot(lt, aes(dxy, fst)) +
  geom_hline(data = thr, aes(yintercept = fl), linetype = 2, linewidth = .25, colour = "grey45") +
  geom_hline(data = thr, aes(yintercept = fh), linetype = 2, linewidth = .25, colour = "grey45") +
  geom_vline(data = thr, aes(xintercept = dl), linetype = 2, linewidth = .25, colour = "grey45") +
  geom_vline(data = thr, aes(xintercept = dh), linetype = 2, linewidth = .25, colour = "grey45") +
  geom_vline(data = thr, aes(xintercept = alo), linetype = 3, linewidth = .25, colour = "grey45") +
  geom_vline(data = thr, aes(xintercept = ahi), linetype = 3, linewidth = .25, colour = "grey45") +
  geom_point(data = lt[cls == "unclassified"], aes(colour = cls_f), size = .5, alpha = .6, stroke = 0) +
  geom_point(data = lt[cls != "unclassified"], aes(colour = cls_f), size = 1.1, alpha = .95, stroke = 0) +
  geom_text(data = ncls, aes(label = sprintf("%d loci", n)), x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 2.2, inherit.aes = FALSE) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  scale_colour_manual(values = setNames(class_col, class_lab[names(class_col)]), name = NULL, drop = FALSE) +
  facet_wrap(~pair_f, labeller = label_parsed) +
  labs(x = expression(italic(d)[XY]~"(per site, log scale)"), y = expression("Hudson"~italic(F)[ST])) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), nrow = 1)) +
  th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

## ---- Fig 5b / S17 point-range panels ----
cls_pos <- setNames(seq_along(classes), classes)
prep <- function(d) {
  d <- copy(d); d[, pair_f := factor(pair, pairs, pair_lab[pairs])]
  d[, cls_f := factor(cls, classes, class_short[classes])]
  d[, null_f := factor(null, c("homogeneous", "heterogeneous"), c("Neutral (homogeneous) null", "Barrier/linked-selection (heterogeneous) null"))]
  d
}
hb <- prep(ns[null == "heterogeneous" & tail == 0.25])
hb[, pos_f := factor(pos, c("above", "within", "below"), c("Observed above null 95% interval", "Observed within null 95% interval", "Observed below null 95% interval"))]
# dummy off-scale point so the "above" key is drawn when no class lies above the interval
dummy <- hb[1][, `:=`(obs = -1e3, pos_f = factor("Observed above null 95% interval", levels(hb$pos_f)))]
ymax <- max(hb$hi, hb$obs) * 1.05
pb <- ggplot(hb, aes(cls_f)) +
  geom_point(data = dummy, aes(y = obs, shape = pos_f), fill = "grey80") +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = "Null 95% interval"), linewidth = 2.2, alpha = .55) +
  geom_point(aes(y = med, colour = "Null median"), shape = 95, size = 4) +
  geom_point(aes(y = obs, fill = cls, shape = pos_f), size = 2, stroke = .35, colour = "black") +
  scale_colour_manual(values = c("Null 95% interval" = "grey55", "Null median" = "grey20"), name = NULL) +
  scale_fill_manual(values = class_col[classes], guide = "none") +
  scale_shape_manual(values = c(23, 21, 25), name = NULL, drop = FALSE) +
  facet_wrap(~pair_f, labeller = label_parsed) +
  coord_cartesian(ylim = c(0, ymax)) +
  labs(x = NULL, y = "Loci per class (25% threshold)") +
  guides(shape = guide_legend(order = 2, override.aes = list(fill = "grey80")),
         colour = guide_legend(order = 1, override.aes = list(shape = c(NA, 95), linewidth = c(2.2, 0), size = c(NA, 4)))) +
  th + theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0), axis.text.x = element_text(angle = 30, hjust = 1))

fig5 <- pa / pb + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(out, "Fig5.pdf"), fig5, width = 17, height = 13, units = "cm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "Fig5.png"), fig5, width = 17, height = 13, units = "cm", dpi = 400, bg = "white")

## ---- Fig S17 ----
s17 <- prep(ns)
s17[, tail_f := factor(sprintf("%d%% threshold", round(tail * 100)), c("25% threshold", "10% threshold", "5% threshold"))]
pd <- position_dodge(width = .6)
ps17 <- ggplot(s17, aes(cls_f, group = null_f)) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = null_f), linewidth = 1.6, alpha = .7, position = pd) +
  geom_point(aes(y = med), colour = "grey10", shape = 95, size = 3, position = pd) +
  geom_point(data = unique(s17[, .(pair_f, tail_f, cls_f, obs)]), aes(cls_f, obs, shape = "Observed"), inherit.aes = FALSE,
             fill = "black", size = 1.5) +
  scale_shape_manual(values = c(Observed = 23), name = NULL) +
  scale_colour_manual(values = c("#56B4E9", "#D55E00"), name = "Null 95% interval (tick = median)") +
  facet_grid(tail_f ~ pair_f, labeller = labeller(pair_f = label_parsed), scales = "free_y") +
  labs(x = NULL, y = "Loci per class") +
  th + theme(legend.position = "top", legend.title = element_text(size = 7), axis.text.x = element_text(angle = 30, hjust = 1),
             panel.border = element_rect(fill = NA, linewidth = .3))
ggsave(file.path(out, "FigS17.pdf"), ps17, width = 17, height = 13, units = "cm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "FigS17.png"), ps17, width = 17, height = 13, units = "cm", dpi = 400, bg = "white")
cat("null files used:\n"); print(unique(ns[, .(pair, null, file)]))
print(ns[tail == 0.25, .(null, pair, cls, obs, med, lo, hi, pos, p_ge, p_le)][order(null, pair, cls)])
print(ns[tail != 0.25, .(null, tail, pair, cls, obs, med, lo, hi, pos)][order(null, tail, pair, cls)])
