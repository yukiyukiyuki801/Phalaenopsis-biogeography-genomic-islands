#!/usr/bin/env Rscript
# Plastid BEAST vs nuclear BEAST topology comparison (version b of 163: both trees from the identical
# BEAST 2 ORC/HKY+G+I setup, scripts 150/164; support = posterior probability).
# Inputs: 26_rad_beast_orc_plastid/final_summary/<cal>_mcc_medianheights.tree (plastid, 8 loci)
#         24_rad_beast_orc_nuclear/final_summary/<cal>_mcc_medianheights.tree (nuclear)
# Outputs (29_newtree_reruns/plastid_vs_nuclear/): beast_plastid_vs_nuclear_tanglegram_<cal>.{pdf,png},
#   beast_plastid_vs_nuclear_clade_conflict_<cal>.tsv, beast_plastid_vs_nuclear_distances.tsv
#   RF distances on fully resolved MCC trees and after collapsing nodes with PP < 0.5 (unsupported
#   resolution in a near-star plastid tree otherwise inflates RF).
# Usage: Rscript scripts/163b_plot_plastid_nuclear_beast_tanglegram.R [givnish|zhang]
suppressPackageStartupMessages({library(ape); library(phytools); library(phangorn)})

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(k, d = NULL) { i <- match(k, args); if (is.na(i)) d else args[i + 1] }
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
cal <- if (length(args)) args[1] else "givnish"
O <- file.path(R, "29_newtree_reruns/plastid_vs_nuclear"); dir.create(O, recursive = TRUE, showWarnings = FALSE)

lin <- read.delim(file.path(R, "24_rad_beast_orc_nuclear/postprocess_config/population_lineages.tsv"))
pal <- read.delim(file.path(R, "24_rad_beast_orc_nuclear/postprocess_config/palette.tsv"), comment.char = "")
col_of <- setNames(pal$colour[match(lin$lineage, pal$lineage)], lin$taxon)

prep <- function(tr) {
  peq <- which(tr$tip.label == "PEQ")
  already <- is.rooted(tr) && peq %in% tr$edge[tr$edge[, 1] == Ntip(tr) + 1, 2]
  # re-rooting moves node labels (supports) unless edgelabel = TRUE; skip it when PEQ is already the root outgroup
  if (!already) tr <- root(tr, outgroup = "PEQ", resolve.root = TRUE, edgelabel = TRUE)
  ladderize(tr, right = FALSE)
}
# plotting copy: collapse branches IQ-TREE left at its minimum length (1e-6; no
# supporting substitution) into polytomies, then draw as a cladogram with aligned tips
as_clado <- function(tr, collapse_zero = TRUE) {
  if (collapse_zero && !is.null(tr$edge.length)) {
    lab <- tr$node.label
    tr <- di2multi(tr, tol = 1e-5)
  }
  compute.brlen(tr, method = "Grafen", power = 0.6)
}
# support per internal node -> list(strong, moderate) logical vectors
ml_support <- function(tr) {
  lab <- tr$node.label; lab[is.na(lab) | lab == ""] <- "NA/NA"
  sp <- do.call(rbind, strsplit(lab, "/"))
  sh <- suppressWarnings(as.numeric(sp[, 1])); uf <- suppressWarnings(as.numeric(sp[, 2]))
  list(value = uf, strong = !is.na(uf) & uf >= 95 & sh >= 80,
       moderate = !is.na(uf) & uf >= 80 & !(uf >= 95 & sh >= 80))
}
pp_support <- function(tr) {
  pp <- suppressWarnings(as.numeric(tr$node.label))
  list(value = pp * 100, strong = !is.na(pp) & pp >= 0.95, moderate = !is.na(pp) & pp >= 0.80 & pp < 0.95)
}
read_mcc <- function(p) {
  # BEAST/TreeAnnotator nexus: keep posterior as node label
  txt <- paste(readLines(p), collapse = "\n")
  tr <- read.nexus(p)
  if (is.null(tr$node.label)) {
    nwk <- sub(".*?tree [^=]*=\\s*(\\[&[^]]*\\])?\\s*", "", regmatches(txt, regexpr("tree [^;]*;", txt)))
    nwk <- gsub("\\)\\[&[^]]*?posterior=([0-9.eE-]+)[^]]*\\]", ")\\1", nwk, perl = TRUE)
    nwk <- gsub("\\[&[^]]*\\]", "", nwk)
    tr2 <- read.tree(text = nwk)
    tb <- regmatches(txt, regexpr("(?is)translate\\s+(.*?);", txt, perl = TRUE))
    if (length(tb)) {
      m <- regmatches(tb, gregexpr("(\\d+)\\s+([^,;\\s]+)", tb, perl = TRUE))[[1]]
      kv <- do.call(rbind, strsplit(trimws(m), "\\s+"))
      map <- setNames(kv[, 2], kv[, 1]); hit <- tr2$tip.label %in% names(map)
      tr2$tip.label[hit] <- map[tr2$tip.label[hit]]
    }
    tr <- tr2
  }
  tr
}

collapse_pp <- function(tr, min_pp = 0.5) {
  pp <- suppressWarnings(as.numeric(tr$node.label)); pp[is.na(pp)] <- 1
  tr$edge.length <- rep(1, nrow(tr$edge))
  low <- which(pp < min_pp) + Ntip(tr)
  tr$edge.length[tr$edge[, 2] %in% low] <- 0
  di2multi(tr, tol = 1e-8)
}
cp  <- prep(read_mcc(file.path(R, "26_rad_beast_orc_plastid/final_summary", paste0(cal, "_mcc_medianheights.tree"))))
nuc <- prep(read_mcc(file.path(R, "24_rad_beast_orc_nuclear/final_summary", paste0(cal, "_mcc_medianheights.tree"))))
A <- "Plastid (BEAST MCC)"; B <- "Nuclear (BEAST MCC)"
clades <- function(tr) {
  pp <- prop.part(tr); n <- Ntip(tr)
  keep <- sapply(pp, length) > 1 & sapply(pp, length) < n - 1
  list(sets = lapply(pp, function(i) sort(tr$tip.label[i])), keep = keep)
}
conflict_rows <- function(a, an, b, bn) {
  ca <- clades(a); cb <- clades(b); sb <- sapply(cb$sets, paste, collapse = ","); s <- pp_support(a); out <- NULL
  for (k in which(ca$keep)) {
    key <- paste(ca$sets[[k]], collapse = ",")
    out <- rbind(out, data.frame(tree = an, clade = key, n_tips = length(ca$sets[[k]]), posterior_pct = s$value[k],
                                 strong = s$strong[k], present_in = bn, found = key %in% sb))
  }
  out
}
tab <- rbind(conflict_rows(cp, A, nuc, B), conflict_rows(nuc, B, cp, A))
write.table(tab[order(tab$tree, tab$found, -tab$posterior_pct), ], file.path(O, paste0("beast_plastid_vs_nuclear_clade_conflict_", cal, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
a <- drop.tip(cp, "PEQ"); b <- drop.tip(nuc, "PEQ"); ac <- collapse_pp(a); bc <- collapse_pp(b)
d <- data.frame(calibration = cal, RF_resolved = RF.dist(a, b), RF_resolved_norm = round(RF.dist(a, b, normalize = TRUE), 3),
                RF_pp50 = RF.dist(ac, bc), RF_pp50_norm = round(RF.dist(ac, bc, normalize = TRUE), 3),
                plastid_nodes_pp50 = ac$Nnode, nuclear_nodes_pp50 = bc$Nnode)
f <- file.path(O, "beast_plastid_vs_nuclear_distances.tsv")
old <- if (file.exists(f)) read.delim(f) else NULL; old <- old[old$calibration != cal, , drop = FALSE]
write.table(rbind(old, d), f, sep = "\t", quote = FALSE, row.names = FALSE)

draw <- function() {
  obj <- cophylo(compute.brlen(collapse_pp(cp), method = "Grafen", power = 0.6),
                 compute.brlen(nuc, method = "Grafen", power = 0.6), rotate = TRUE, print = FALSE)
  plot(obj, fsize = 0.62, lwd = 1.1, link.type = "curved", link.lty = "solid", link.lwd = 1.2,
       link.col = adjustcolor(col_of[obj$assoc[, 1]], 0.75), pts = FALSE)
  for (side in 1:2) {
    tr <- obj$trees[[side]]; w <- c("left", "right")[side]; s <- pp_support(tr)
    tiplabels.cophylo(pch = 21, bg = col_of[tr$tip.label], col = "grey20", cex = 0.9, which = w)
    nn <- seq_len(tr$Nnode)
    if (any(s$strong))   nodelabels.cophylo(node = Ntip(tr) + nn[s$strong],   pch = 16, cex = 0.8, col = "black",  which = w)
    if (any(s$moderate)) nodelabels.cophylo(node = Ntip(tr) + nn[s$moderate], pch = 16, cex = 0.8, col = "grey65", which = w)
  }
  mtext(paste(A, "- PP < 0.5 collapsed"), side = 3, adj = 0.05, line = -0.6, cex = 0.75, font = 2)
  mtext(B, side = 3, adj = 0.95, line = -0.6, cex = 0.75, font = 2)
}
W <- 17 / 2.54; H <- 14 / 2.54
for (dev in c("pdf", "png")) {
  f <- file.path(O, paste0("beast_plastid_vs_nuclear_tanglegram_", cal, ".", dev))
  if (dev == "pdf") pdf(f, width = W, height = H) else png(f, width = W, height = H, units = "in", res = 300)
  par(mar = c(1.2, 0.3, 1.2, 0.3)); draw()
  legend("bottom", horiz = TRUE, bty = "n", cex = 0.68, inset = c(0, -0.02), xpd = NA,
         pch = c(21, 21, 21, 21, 16, 16), pt.bg = c(pal$colour[1:4], NA, NA), col = c(rep("grey20", 4), "black", "grey65"),
         legend = c(expression(italic("P. amabilis")), expression(italic("P. aphrodite")), expression(italic("P. sanderiana")),
                    expression(italic("P. equestris")), "PP >= 0.95", "PP 0.80-0.94"))
  dev.off()
}
print(d)
