#!/usr/bin/env Rscript
# Fig. 1b: Dsuite f-branch statistic on the new ORC nuclear MCC (Givnish) guide tree,
# 20 populations with n >= 3 (Dsuite Fbranch -p 0.01; Malinsky et al. 2018, 2021).
# Layout follows Dsuite's dtools.py f-branch plot: each tree branch (tips and internal
# branches) has one row; columns are the P3 populations in tip order. Grey cells = not testable
# for that branch on this topology; white = 0 (no significant excess); colour = fb(C).
# Input : 29_newtree_reruns/dsuite/min3_orc_fbranch.txt, tree_min3_orc.nwk
# Output: display_sources/source_data/Fig1b_fbranch.{pdf,png}
suppressPackageStartupMessages({library(ape); library(ggplot2); library(data.table)})
setwd("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2")
D <- "29_newtree_reruns/dsuite/"
OUT <- "display_sources/source_data/Fig1b_fbranch"

tr <- read.tree(paste0(D, "tree_min3_orc.nwk"))
tr <- drop.tip(tr, "Outgroup")
fb <- fread(paste0(D, "min3_orc_fbranch.txt"), na.strings = c("nan", "NaN"))
pops <- read.delim("results/neighbornet/population_metadata.tsv")
pal <- c(PAM = "#0072B2", PAP = "#D55E00", PSA = "#009E73")
spp <- setNames(pops$species, pops$pop); spp["PAL"] <- "PAM"; spp["PALp"] <- "PAP"
stopifnot(all(tr$tip.label %in% names(spp)))

# ---- expanded cladogram: preorder, internal node row placed above its subtree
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
maxd <- max(L$depth)
L$x <- L$depth
# Dsuite branch ids by descendant set
fb$key <- sapply(strsplit(fb$branch_descendants, ","), function(v) paste(sort(v), collapse = ","))
L$branch <- fb$branch[match(L$desc, fb$key)]
stopifnot(!any(is.na(L$branch)))

# tree segments (row axis reversed later so row 1 is at the top)
prow <- function(p) if (p == root) 0.5 else L$row[L$node == p]
pdep <- function(p) if (p == root) 0 else L$depth[L$node == p]
seg_h <- data.frame(x = sapply(L$parent, pdep), xend = L$x, y = L$row, yend = L$row)
seg_v <- do.call(rbind, lapply(unique(L$parent), function(p) {
  ch <- L$row[L$parent == p]; data.frame(x = pdep(p), xend = pdep(p), y = prow(p), yend = max(ch))
}))
tipx <- maxd + 0.6
seg_tipline <- data.frame(x = L$x[L$tip], xend = tipx - 0.1, y = L$row[L$tip], yend = L$row[L$tip])

# ---- heatmap cells
P3 <- tr$tip.label[order(L$row[L$tip][match(seq_len(ntip), L$node[L$tip])])]
P3 <- L$label[L$tip][order(L$row[L$tip])]
M <- melt(fb[, c("branch", P3), with = FALSE], id.vars = "branch", variable.name = "P3", value.name = "fb")
M$row <- L$row[match(M$branch, L$branch)]
x0 <- tipx + 1.6                      # heatmap left edge (after tip labels)
M$x <- x0 + match(as.character(M$P3), P3) - 1
M$state <- ifelse(is.na(M$fb), "na", ifelse(M$fb == 0, "zero", "pos"))
fmax <- max(M$fb, na.rm = TRUE)

lab_tip <- L[L$tip, ]
lab_tip$col <- pal[spp[lab_tip$label]]
colhead <- data.frame(x = x0 + seq_along(P3) - 1, lab = P3, col = pal[spp[P3]])
nr <- max(L$row)

g <- ggplot() +
  geom_tile(data = M[M$state == "na", ], aes(x, row), fill = "grey88", width = 0.96, height = 0.92) +
  geom_tile(data = M[M$state != "na", ], aes(x, row, fill = fb), width = 0.96, height = 0.92, colour = "grey80", linewidth = 0.1) +
  scale_fill_gradient(low = "#FFFFFF", high = "#3F007D", limits = c(0, fmax), name = expression(italic(f)[b](C)),
                      breaks = c(0, 0.2, 0.4, 0.6)) +
  geom_segment(data = seg_h, aes(x, y, xend = xend, yend = yend), linewidth = 0.35) +
  geom_segment(data = seg_v, aes(x, y, xend = xend, yend = yend), linewidth = 0.35) +
  geom_segment(data = seg_tipline, aes(x, y, xend = xend, yend = yend), linewidth = 0.2, linetype = "dotted", colour = "grey50") +
  geom_text(data = lab_tip, aes(tipx, row, label = label), colour = lab_tip$col, hjust = 0, size = 2.1, fontface = "bold") +
  geom_text(data = colhead, aes(x, nr + 1.1, label = lab), colour = colhead$col, angle = 90, hjust = 1, size = 2.1, fontface = "bold") +
  scale_y_reverse(expand = expansion(add = c(0.6, 0.6)), limits = c(nr + 4.2, 0)) +
  scale_x_continuous(expand = expansion(add = c(0.3, 0.4))) +
  labs(x = NULL, y = NULL) +
  annotate("text", x = x0 + length(P3) / 2 - 0.5, y = nr + 3.9, label = "Population C", size = 2.3) +
  annotate("text", x = -0.2, y = 0, label = "Branch b", size = 2.3, hjust = 0) +
  theme_void(base_size = 6.5) +
  theme(legend.position = "right", legend.key.height = unit(5, "mm"), legend.key.width = unit(2.5, "mm"),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6))

w <- 120 / 25.4; h <- 105 / 25.4
grDevices::cairo_pdf(paste0(OUT, ".pdf"), width = w, height = h); print(g); invisible(dev.off())
ragg::agg_png(paste0(OUT, ".png"), width = w, height = h, units = "in", res = 400); print(g); invisible(dev.off())
fwrite(M[, c("branch", "P3", "fb")], paste0(OUT, "_values.tsv"), sep = "\t")
cat("rows", nr, "cells", nrow(M), "testable", sum(M$state != "na"), "positive", sum(M$state == "pos"), "max", fmax, "\n")
