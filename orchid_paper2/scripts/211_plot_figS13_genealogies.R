#!/usr/bin/env Rscript
# Fig. S13: local genealogies of PAP-PSA candidate loci.
#   a-b  reference-normalised mean pairwise depth and PAP-PSA nearest-neighbour mixing per signature class
#        (same data, exclusions and n-stratified permutation tests as scripts/113b, v3_snvonly inputs:
#         19_local_genealogy/results_v3_stratified_snvonly/{all650_locus_metrics_used,genealogy_class_tests_stratified}.tsv)
#   c-g  representative collapsed phased RAD genealogies, one per class (loci selected by scripts/112b --tag v3_snvonly;
#        trees 19_local_genealogy/representative_collapsed_phased_trees_v3_snvonly/*.treefile, node table
#        results_v3_snvonly_representative_trees/). Same geometry as the 112b "diagonal" rendering: tips aligned at
#        the present, root placed at the locus's reference-normalised mean pairwise depth, internal nodes at their
#        proportional ML depth, straight parent-child links; drawn vertically on one shared depth axis.
# Class colours = Fig. 5 / Fig. S12 (scripts/181); species colours = author palette (scripts/204).
# Usage: Rscript scripts/211_plot_figS13_genealogies.R
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
suppressPackageStartupMessages(library(ape))
th <- th_supp()
G <- file.path(ROOT, "19_local_genealogy")

## ---------------- a-b (scripts/113b) ----------------
dat <- fread(file.path(G, "results_v3_stratified_snvonly/all650_locus_metrics_used.tsv"), na.strings = c("NA", "NaN", ""))
tests <- fread(file.path(G, "results_v3_stratified_snvonly/genealogy_class_tests_stratified.tsv"), na.strings = c("NA", "NaN", ""))
primary <- "all_650_phase_free_stratified_by_n"
lv <- c("balancing_selection", "recurrent_selection", "allopatric_selection", "divergence_with_gene_flow", "unclassified")
lab <- c(balancing_selection = "Balancing-\nlike", recurrent_selection = "Recurrent-\nlike",
         allopatric_selection = "Allopatric-\nlike", divergence_with_gene_flow = "Divergence-\nlike", unclassified = "Unclassified")
mc <- c("relative_mean_depth_median", "nearest_neighbor_mixing_median")
mn <- c("Reference-normalised mean pairwise depth", "PAP–PSA nearest-neighbour mixing")
long <- melt(dat, id.vars = c("locus_id", "model_class", "n_per_species", "depth_ratio_unstable"), measure.vars = mc,
             variable.name = "metric_code", value.name = "value", variable.factor = FALSE)
long <- long[is.finite(value) & model_class %chin% lv]
long <- long[!(metric_code == mc[1] & depth_ratio_unstable %in% TRUE)]
fmt_p <- function(x, s) if (x < 0.001) sprintf("italic(%s) < 0.001", s) else sprintf("italic(%s) == '%.3f'", s, x)
vio <- function(k) {
  z <- long[metric_code == mc[k]]
  cnt <- z[, .(N = .N, N7 = sum(n_per_species == 7)), by = model_class]
  cnt[, xl := sprintf("%s\n%d %s\n(%d at n = 7)", lab[model_class], N, ifelse(N == 1, "locus", "loci"), N7)]
  z <- merge(z, cnt[, .(model_class, xl)], by = "model_class")
  z[, xl := factor(xl, cnt[match(lv, model_class), xl])]
  tt <- tests[analysis == primary & metric == mc[k] & comparison == "balancing_vs_unclassified"]
  stopifnot(nrow(tt) == 1)
  vd <- z[, if (.N >= 2) .SD, by = model_class]; sd1 <- z[, if (.N == 1) .SD, by = model_class]
  yr <- range(z$value)
  ggplot(z, aes(xl, value, fill = model_class, colour = model_class)) + geom_blank() +
    geom_violin(data = vd, scale = "width", trim = TRUE, linewidth = .25, alpha = .55) +
    geom_boxplot(data = vd, width = .16, outlier.shape = NA, linewidth = .25, alpha = .8) +
    geom_point(data = sd1, shape = 21, size = 1.8, stroke = .3, colour = "grey20") +
    annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = 1.2, size = TXT6, label = "Balancing-like vs unclassified (n-stratified)") +
    annotate("text", x = Inf, y = Inf, hjust = 1.02, vjust = 2.5, size = TXT6, parse = TRUE,
             label = sprintf("%s*','~~BH~%s", fmt_p(tt$p_one_sided, "p"), fmt_p(tt$q_BH_within_analysis, "q"))) +
    scale_fill_manual(values = CLASS_COL, guide = "none") + scale_colour_manual(values = CLASS_COL, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(.03, .22))) +
    labs(x = NULL, y = mn[k]) + th + theme(axis.text.x = element_text(size = 6.2, lineheight = .85))
}
pa <- vio(1); pb <- vio(2)

## ---------------- c-g (scripts/112b geometry) ----------------
loci <- fread(file.path(G, "results_v3_snvonly_representative_trees/representative_rad_tree_loci.tsv"))
nodes <- fread(file.path(G, "results_v3_snvonly_representative_trees/representative_collapsed_haplotype_nodes.tsv"))
loci <- loci[match(lv, model_class)]
short <- c(balancing_selection = "Balancing-like", recurrent_selection = "Recurrent-like",
           allopatric_selection = "Allopatric-like", divergence_with_gene_flow = "Divergence-like",
           unclassified = "Unclassified")
TIPC <- c(PAP = SPC[["PAP"]], PSA = SPC[["PSA"]], shared = "black")
TIPL <- c(PAP = "PAP only", PSA = "PSA only", shared = "Identical PAP + PSA")
ymax <- max(loci$relative_mean_depth_median) * 1.04
treep <- function(k) {
  L <- loci[k]
  tcol <- "black"
  tr <- read.tree(file.path(G, "representative_collapsed_phased_trees_v3_snvonly", paste0(L$locus_id, ".collapsed_identical.treefile")))
  tr <- drop.tip(tr, "REF_P_equestris")
  tr <- reorder(tr, "cladewise")
  tr$edge.length[is.na(tr$edge.length)] <- 0
  nt <- Ntip(tr); nn <- nt + tr$Nnode
  # height above the tips (max path to a descendant tip), as 112b descendant_height_diagonal
  h <- numeric(nn); po <- reorder(tr, "postorder")$edge; bl <- reorder(tr, "postorder")$edge.length
  for (e in seq_len(nrow(po))) h[po[e, 1]] <- max(h[po[e, 1]], h[po[e, 2]] + bl[e])
  root <- nt + 1; sy <- L$relative_mean_depth_median * h / h[root]
  tip_order <- tr$edge[tr$edge[, 2] <= nt, 2]
  x <- numeric(nn); x[tip_order] <- seq_along(tip_order)
  xs <- function(n) if (n <= nt) x[n] else { ch <- tr$edge[tr$edge[, 1] == n, 2]; v <- sapply(ch, xs); x[n] <<- (min(v) + max(v)) / 2; x[n] }
  xs(root)
  seg <- data.table(x = x[tr$edge[, 1]], y = sy[tr$edge[, 1]], xend = x[tr$edge[, 2]], yend = sy[tr$edge[, 2]])
  tips <- data.table(node = tr$tip.label, x = x[seq_len(nt)], y = 0)
  tips <- merge(tips, nodes[locus_id == L$locus_id, .(node, n_haplotypes, composition)], by = "node")
  stopifnot(nrow(tips) == nt, sum(tips$n_haplotypes) == L$phased_haplotypes)
  ggplot() +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), linewidth = .25, colour = "grey35") +
    geom_point(data = tips[order(-n_haplotypes)], aes(x, y, fill = composition, size = n_haplotypes), shape = 21, stroke = .15, colour = "white") +
    scale_fill_manual(values = TIPC, labels = TIPL, name = NULL, drop = FALSE, limits = names(TIPC)) +
    scale_size(range = c(.6, 3.4), limits = c(1, 75), breaks = c(1, 10, 50), name = "Haplotypes") +
    scale_y_continuous(limits = c(-0.015, ymax), expand = c(0, 0)) +
    scale_x_continuous(expand = expansion(add = 1.2)) +
    labs(x = NULL, y = if (k == 1) "Reference-normalised depth" else NULL,
         title = short[[L$model_class]],
         subtitle = sprintf("%s\n%d nodes, %d haplotypes", L$locus_id, L$unique_haplotype_nodes, L$phased_haplotypes)) +
    guides(fill = if (k == 1) guide_legend(order = 1, override.aes = list(size = 2.2, colour = NA)) else "none",
           size = if (k == 1) guide_legend(order = 2) else "none") +
    th + theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
               axis.line.y = if (k == 1) element_line(linewidth = .3) else element_blank(),
               axis.text.y = if (k == 1) element_text(size = 6.5) else element_blank(),
               axis.ticks.y = if (k == 1) element_line(linewidth = .3) else element_blank(),
               panel.grid.major.y = element_line(linewidth = .2, colour = "grey90"),
               plot.title = element_text(size = 6.6, face = "plain", colour = tcol,
                                         margin = margin(0, 0, 0, 9)),
               plot.subtitle = element_text(size = 6.2, colour = "grey30", lineheight = .95, margin = margin(0, 0, 2, 9)),
               plot.title.position = "plot")
}
trees <- lapply(seq_len(nrow(loci)), treep)
rowT <- wrap_plots(trees, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(-3, 0, 0, 0), legend.spacing.x = unit(4, "mm"))
fig <- (pa | pb) / rowT + plot_layout(heights = c(1, 1.05)) + plot_annotation(tag_levels = "a")
save_supp(fig, "FigS13", 17, 15, align = FALSE)
