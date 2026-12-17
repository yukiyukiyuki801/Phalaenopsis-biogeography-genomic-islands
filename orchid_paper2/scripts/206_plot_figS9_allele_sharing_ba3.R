#!/usr/bin/env Rscript
# Fig. S9: historical allele sharing (Dsuite) and BA3-SNPs convergence diagnostics.
#   a  Dsuite f-branch fb(C) on the ORC nuclear MCC guide tree, 20 populations with n >= 3
#      (same construction as scripts/196; inputs 29_newtree_reruns/dsuite/{tree_min3_orc.nwk,min3_orc_fbranch.txt})
#   b  geography test: f4-ratio vs log distance ratio for trios with P3 from a third species
#      (as scripts/71b panel c; 29_newtree_reruns/dsuite/geo/geo_min3_orc_{per_trio,strata-species}.tsv)
#   c  BA3 LogProb traces of the five chains, burn-in shaded (as scripts/74b panel a)
#   d  rank-normalised split R-hat vs bulk ESS for the 306 migration directions (74b panel b)
#   e  per-chain posterior medians for the 12 largest pooled medians (74b panel c)
#      (18_contemporary_migration/runs/all_ld_6596, results/all_ld_6596; 25_robustness/fix07/ba3_supplement)
# Species colours: author palette of 2026-12-16 (scripts/204). Usage: Rscript scripts/206_plot_figS9_allele_sharing_ba3.R
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
suppressPackageStartupMessages(library(ape))
setwd(ROOT)
th <- th_supp()

## ---------------- a: f-branch (scripts/196 construction) ----------------
D <- "29_newtree_reruns/dsuite/"
tr <- drop.tip(read.tree(paste0(D, "tree_min3_orc.nwk")), "Outgroup")
fb <- fread(paste0(D, "min3_orc_fbranch.txt"), na.strings = c("nan", "NaN"))
pops <- read.delim("results/neighbornet/population_metadata.tsv")
spp <- setNames(pops$species, pops$pop); spp["PAL"] <- "PAM"; spp["PALp"] <- "PAP"
stopifnot(all(tr$tip.label %in% names(spp)))
ntip <- Ntip(tr); root <- ntip + 1
kids <- function(n) tr$edge[tr$edge[, 1] == n, 2]
desc <- function(n) if (n <= ntip) tr$tip.label[n] else unlist(lapply(kids(n), desc))
rows <- list(); r <- 0
walk <- function(n, depth, parent) {
  if (n != root) { r <<- r + 1; rows[[length(rows) + 1]] <<- data.frame(node = n, parent = parent, depth = depth, row = r) }
  for (k in kids(n)) walk(k, depth + 1, n)
}
walk(root, 0, NA)
L <- do.call(rbind, rows)
L$desc <- sapply(L$node, function(n) paste(sort(desc(n)), collapse = ","))
L$tip <- L$node <= ntip
L$label <- ifelse(L$tip, tr$tip.label[pmin(L$node, ntip)], "")
maxd <- max(L$depth); L$x <- L$depth
fb$key <- sapply(strsplit(fb$branch_descendants, ","), function(v) paste(sort(v), collapse = ","))
L$branch <- fb$branch[match(L$desc, fb$key)]
stopifnot(!any(is.na(L$branch)))
prow <- function(p) if (p == root) 0.5 else L$row[L$node == p]
pdep <- function(p) if (p == root) 0 else L$depth[L$node == p]
seg_h <- data.frame(x = sapply(L$parent, pdep), xend = L$x, y = L$row, yend = L$row)
seg_v <- do.call(rbind, lapply(unique(L$parent), function(p) {
  ch <- L$row[L$parent == p]; data.frame(x = pdep(p), xend = pdep(p), y = prow(p), yend = max(ch))
}))
tipx <- maxd + 0.6
seg_tipline <- data.frame(x = L$x[L$tip], xend = tipx - 0.1, y = L$row[L$tip], yend = L$row[L$tip])
P3 <- L$label[L$tip][order(L$row[L$tip])]
M <- melt(fb[, c("branch", P3), with = FALSE], id.vars = "branch", variable.name = "P3", value.name = "fb")
M$row <- L$row[match(M$branch, L$branch)]
x0 <- tipx + 2.6
M$x <- x0 + match(as.character(M$P3), P3) - 1
M$state <- ifelse(is.na(M$fb), "na", ifelse(M$fb == 0, "zero", "pos"))
fmax <- max(M$fb, na.rm = TRUE)
lab_tip <- L[L$tip, ]; lab_tip$col <- SPC[spp[lab_tip$label]]
colhead <- data.frame(x = x0 + seq_along(P3) - 1, lab = P3, col = SPC[spp[P3]])
nr <- max(L$row)
pa <- ggplot() +
  geom_tile(data = M[M$state == "na", ], aes(x, row), fill = "grey88", width = 0.96, height = 0.92) +
  geom_tile(data = M[M$state != "na", ], aes(x, row, fill = fb), width = 0.96, height = 0.92, colour = "grey80", linewidth = 0.1) +
  scale_fill_gradient(low = "#FFFFFF", high = "#3F007D", limits = c(0, fmax), name = expression(italic(f)[textstyle("b")]*"(C)"),
                      breaks = c(0, 0.2, 0.4, 0.6)) +
  geom_segment(data = seg_h, aes(x, y, xend = xend, yend = yend), linewidth = 0.3) +
  geom_segment(data = seg_v, aes(x, y, xend = xend, yend = yend), linewidth = 0.3) +
  geom_segment(data = seg_tipline, aes(x, y, xend = xend, yend = yend), linewidth = 0.2, linetype = "dotted", colour = "grey50") +
  geom_text(data = lab_tip, aes(tipx, row, label = label), colour = lab_tip$col, hjust = 0, size = 6.2 * PT, fontface = "bold") +
  geom_text(data = colhead, aes(x, nr + 1.0, label = lab), colour = colhead$col, angle = 90, hjust = 1, size = 6.2 * PT, fontface = "bold") +
  annotate("text", x = x0 + length(P3) / 2 - 0.5, y = nr + 4.6, label = "Population C", size = 7 * PT) +
  annotate("text", x = 0, y = -0.3, label = "Branch b", size = 7 * PT, hjust = 0) +
  scale_y_reverse(expand = expansion(add = c(0.2, 0.2)), limits = c(nr + 5.0, -0.8)) +
  scale_x_continuous(expand = expansion(add = c(0.2, 0.2))) +
  labs(x = NULL, y = NULL) +
  th + theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
             legend.position = "inside", legend.position.inside = c(0.0, 0.0), legend.justification = c(0, 0),
             legend.direction = "horizontal", legend.title.position = "top",
             legend.key.width = unit(4, "mm"), legend.key.height = unit(2, "mm"))

## ---------------- b: geography test (scripts/71b panel c) ----------------
t3 <- fread("29_newtree_reruns/dsuite/geo/geo_min3_orc_per_trio.tsv")[P3_other_species == 1]
geo <- fread("29_newtree_reruns/dsuite/geo/geo_min3_orc_strata-species.tsv")[subset == "P3_other_species"]
t3[, pair := fifelse(sig_FDR05 == 1, paste(pmin(sp2, sp3), pmax(sp2, sp3), sep = "-"), "q ≥ 0.05")]
t3[, pair := factor(pair, c("q ≥ 0.05", names(PAIRC)))]
pairlab <- c("q ≥ 0.05" = "Not significant", "PAM-PAP" = "PAM–PAP", "PAM-PSA" = "PAM–PSA", "PAP-PSA" = "PAP–PSA")
pb <- ggplot(t3, aes(log_d13_over_d23, f4_ratio, colour = pair, size = pair)) +
  geom_vline(xintercept = 0, linewidth = .3, linetype = 3) +
  geom_point(data = t3[sig_FDR05 == 0], stroke = 0) + geom_point(data = t3[sig_FDR05 == 1], stroke = 0) +
  scale_colour_manual(values = c("q ≥ 0.05" = "grey75", PAIRC), labels = pairlab, name = NULL, drop = FALSE,
                      breaks = c(names(PAIRC), "q ≥ 0.05")) +
  scale_size_manual(values = c("q ≥ 0.05" = .5, "PAM-PAP" = .9, "PAM-PSA" = .9, "PAP-PSA" = .9), guide = "none") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.2, size = TXT6, parse = TRUE,
           label = sprintf("'Spearman'~italic(rho)=='%.2f'*'; permutation'~italic(p)=='%.3f'", geo$spearman_rho, geo$`p_rho(one-sided)`)) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 2.6, size = TXT6,
           label = sprintf("%d trios, P3 from a third species", geo$n_trios)) +
  scale_y_continuous(expand = expansion(mult = c(.02, .38)), breaks = seq(0, 0.6, 0.1)) +
  labs(x = expression("log["*italic(d)*"(P1,P3) / "*italic(d)*"(P2,P3)]   (> 0: P2 closer to P3)"), y = expression(italic(f)[textstyle("4")]*"-ratio (P2 excess with P3)")) +
  guides(colour = guide_legend(override.aes = list(size = 1.4), ncol = 1)) +
  th + theme(legend.position = "inside", legend.position.inside = c(1, 0.9), legend.justification = c(1, 1),
             legend.background = element_blank(), legend.key.height = unit(2.6, "mm"), legend.title = element_text(size = 6.5))

## ---------------- c-e: BA3 diagnostics (scripts/74b) ----------------
run <- "18_contemporary_migration/runs/all_ld_6596"; aud <- "18_contemporary_migration/results/all_ld_6596"
BURN <- 1e6; RH <- 1.05; ESS <- 200
CHC <- c("#000000", "#0072B2", "#56B4E9", "#999999", "#8C510A")   # chains; species hues avoided
trc <- rbindlist(lapply(1:5, function(c) fread(file.path(run, sprintf("chain_%d/orchid_18pop_all_ld_pruned.trace.txt", c)),
                                              select = c("State", "LogProb"))[, chain := paste("Run", c)]))
lp <- fread(file.path(aud, "convergence_diagnostics.tsv"))[parameter == "LogProb"]
pc <- ggplot(trc, aes(State / 1e6, LogProb / 1e3, colour = chain)) +
  annotate("rect", xmin = 0, xmax = BURN / 1e6, ymin = -Inf, ymax = Inf, fill = "grey88") +
  annotate("text", x = BURN / 2e6, y = -270, angle = 90, label = "burn-in", size = TXT6, colour = "grey35") +
  geom_line(linewidth = .3) +
  annotate("text", x = 0, y = Inf, hjust = -0.02, vjust = 1.2, size = TXT6, parse = TRUE,
           label = sprintf("'LogProb rank-split'~hat(italic(R))=='%.2f'*'; bulk ESS = %.0f'", lp$rhat_rank_split, lp$ess_bulk)) +
  scale_colour_manual(values = setNames(CHC, paste("Run", 1:5)), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, .04))) +
  scale_y_continuous(expand = expansion(mult = c(.02, .14))) +
  labs(x = "MCMC iteration (millions)", y = expression("Log posterior ("*"×"*10^textstyle("3")*")")) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(linewidth = .8))) +
  th + theme(legend.position = "inside", legend.position.inside = c(1, 0.02), legend.justification = c(1, 0),
             legend.background = element_blank(), legend.key.width = unit(3, "mm"))

dirs <- fread("25_robustness/fix07/ba3_supplement/Table_S_BA3_directions.tsv")
dirs[, pass := rhat_rank_split <= RH & ess_bulk >= ESS]
stopifnot(nrow(dirs) == 306)
dirs[, status := factor(fifelse(pass, sprintf("Pass (%d)", sum(pass)), sprintf("Fail (%d)", sum(!pass))))]
pd <- ggplot(dirs, aes(ess_bulk, rhat_rank_split, colour = status)) +
  geom_hline(yintercept = RH, linewidth = .3, linetype = 2) + geom_vline(xintercept = ESS, linewidth = .3, linetype = 2) +
  geom_point(size = .9, stroke = 0) +
  scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_colour_manual(values = setNames(c("#CC0000", "grey55"), c(sprintf("Fail (%d)", sum(!dirs$pass)), sprintf("Pass (%d)", sum(dirs$pass)))), name = NULL) +
  labs(x = "Bulk ESS (5 runs)", y = expression("Rank-normalised split"~hat(italic(R)))) +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  th + theme(legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 1),
             legend.background = element_blank())

chs <- fread(file.path(aud, "chain_specific_migration_summaries.tsv"))
top <- dirs[order(-median)][1:12]
top[, lab := sprintf("%s → %s", source, recipient)]
top[, lab := factor(lab, rev(lab))]
cm <- merge(chs[, .(source, recipient, chain, cmed = median)], top[, .(source, recipient, lab)], by = c("source", "recipient"))
rng <- cm[, .(lo = min(cmed), hi = max(cmed)), by = lab]
pe <- ggplot() +
  geom_segment(data = rng, aes(x = lo, xend = hi, y = lab, yend = lab), colour = "grey75", linewidth = .5) +
  geom_point(data = cm, aes(cmed, lab, colour = paste("Run", chain)), size = 1, stroke = 0) +
  geom_errorbar(data = top, aes(xmin = median, xmax = median, y = lab), width = .6, linewidth = .5, orientation = "y") +
  scale_colour_manual(values = setNames(CHC, paste("Run", 1:5)), guide = "none") +
  scale_x_continuous(breaks = c(0, 0.05, 0.1)) +
  labs(x = "Median m per run (bar: pooled)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 6.2, colour = rev(ifelse(top$pass, "grey10", "#CC0000"))))

fig <- (pa | pb) / (pc | pd | pe) +
  plot_layout(heights = c(1.45, 1)) + plot_annotation(tag_levels = "a")
fig[[1]] <- fig[[1]] + plot_layout(widths = c(1.45, 1))
fig[[2]] <- fig[[2]] + plot_layout(widths = c(1.35, 0.85, 1.05))
save_supp(fig, "FigS9", 17, 16.5, align = FALSE)
cat("fbranch rows", nr, "positive cells", sum(M$state == "pos"), "max", fmax, "\n")
cat("BA3 pass", sum(dirs$pass), "fail", sum(!dirs$pass), "\n")
