#!/usr/bin/env Rscript
# Fig. S4: two tanglegrams in the same style (author's scripts/163b style: phytools
# cophylo, Grafen-scaled cladograms, curved species-coloured links, tip dots, PP node dots).
#  a  nuclear ORC BEAST MCC, Givnish vs Zhang calibration
#  b  plastid BEAST MCC (PP < 0.5 collapsed) vs nuclear BEAST MCC, Givnish calibration
# Copied from 163b (tree reading / support / collapse functions unchanged); only the page, text size,
# palette and the two-panel layout differ. No tables are written (163b already wrote the RF/conflict tables).
# Species palette (author decision 2026-12-16): PAM #D55E00, PAP #009E73, PSA #7B2CBF; PEQ grey.
# Output: display_sources/figures_supp_v2/FigS4.{pdf,png}
suppressPackageStartupMessages({library(ape); library(phytools)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUT <- file.path(R, "display_sources/figures_supp_v2")
lin <- read.delim(file.path(R, "24_rad_beast_orc_nuclear/postprocess_config/population_lineages.tsv"))
SPC <- c(PAM = "#D55E00", PAP = "#009E73", PSA = "#7B2CBF", PEQ = "#4D4D4D")
col_of <- setNames(SPC[lin$lineage], lin$taxon)

prep <- function(tr) {
  peq <- which(tr$tip.label == "PEQ")
  already <- is.rooted(tr) && peq %in% tr$edge[tr$edge[, 1] == Ntip(tr) + 1, 2]
  if (!already) tr <- root(tr, outgroup = "PEQ", resolve.root = TRUE, edgelabel = TRUE)
  ladderize(tr, right = FALSE)
}
pp_support <- function(tr) {
  pp <- suppressWarnings(as.numeric(tr$node.label))
  list(value = pp * 100, strong = !is.na(pp) & pp >= 0.95, moderate = !is.na(pp) & pp >= 0.80 & pp < 0.95)
}
read_mcc <- function(p) {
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
nuc_g <- prep(read_mcc(file.path(R, "24_rad_beast_orc_nuclear/final_summary/givnish_mcc_medianheights.tree")))
nuc_z <- prep(read_mcc(file.path(R, "24_rad_beast_orc_nuclear/final_summary/zhang_mcc_medianheights.tree")))
cp_g  <- prep(read_mcc(file.path(R, "26_rad_beast_orc_plastid/final_summary/givnish_mcc_medianheights.tree")))

tangle <- function(left, right, lab_left, lab_right, letter) {
  obj <- cophylo(compute.brlen(left, method = "Grafen", power = 0.6),
                 compute.brlen(right, method = "Grafen", power = 0.6), rotate = TRUE, print = FALSE)
  plot(obj, fsize = 1, lwd = 1, link.type = "curved", link.lty = "solid", link.lwd = 1.1,
       link.col = adjustcolor(col_of[obj$assoc[, 1]], 0.75), pts = FALSE, mar = c(.2, .2, 1.3, .2))
  for (side in 1:2) {
    tr <- obj$trees[[side]]; w <- c("left", "right")[side]; s <- pp_support(tr)
    tiplabels.cophylo(pch = 21, bg = col_of[tr$tip.label], col = "grey20", cex = 1, which = w)
    nn <- seq_len(tr$Nnode)
    if (any(s$strong))   nodelabels.cophylo(node = Ntip(tr) + nn[s$strong],   pch = 16, cex = .9, col = "black",  which = w)
    if (any(s$moderate)) nodelabels.cophylo(node = Ntip(tr) + nn[s$moderate], pch = 16, cex = .9, col = "grey65", which = w)
  }
  mtext(lab_left, side = 3, adj = 0.06, line = 0.1, cex = 1)
  mtext(lab_right, side = 3, adj = 0.94, line = 0.1, cex = 1)
  mtext(letter, side = 3, adj = 0, line = 0.1, cex = 9.6 / 7, font = 2)
}
draw <- function() {
  layout(matrix(1:3, ncol = 1), heights = c(1, 1, .07))
  par(cex = 1, family = "Helvetica")
  tangle(nuc_g, nuc_z, "Nuclear MCC, Givnish calibration", "Nuclear MCC, Zhang calibration", "a")
  par(cex = 1)
  tangle(collapse_pp(cp_g), nuc_g, "Plastid MCC (PP < 0.5 collapsed)", "Nuclear MCC", "b")
  par(cex = 1, mar = c(0, 0, 0, 0)); plot.new()
  legend("center", horiz = TRUE, bty = "n", cex = 1, x.intersp = .8, text.width = NA,
         pch = c(21, 21, 21, 21, 16, 16), pt.bg = c(SPC, NA, NA), col = c(rep("grey20", 4), "black", "grey65"),
         legend = c(expression(italic("P. amabilis")), expression(italic("P. aphrodite")), expression(italic("P. sanderiana")),
                    expression(italic("P. equestris")), expression("PP" >= 0.95), "PP 0.80–0.94"))
}
W <- 17 / 2.54; H <- 22.5 / 2.54
pdf(file.path(OUT, "FigS4.pdf"), width = W, height = H, pointsize = 7, family = "Helvetica", useDingbats = FALSE); draw(); dev.off()
png(file.path(OUT, "FigS4.png"), width = W, height = H, units = "in", res = 400, pointsize = 7, type = "cairo"); draw(); dev.off()
cat("wrote FigS4\n")
