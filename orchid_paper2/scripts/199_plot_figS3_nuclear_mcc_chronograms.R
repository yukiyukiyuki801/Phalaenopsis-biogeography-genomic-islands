#!/usr/bin/env Rscript
# Fig. S3: nuclear ORC BEAST MCC chronograms with node-age 95% HPD and posterior
# clade probability in ONE tree per calibration (a Givnish, b Zhang). R re-plot of the author's design
# in scripts/110b_plot_rad_beast_mcc.py (epoch band, MCC branch heights, common-ancestor median node age with
# 95% HPD bar, species-coloured bold tip codes, posterior in purple next to each node) at 17-cm page width.
# Values are read from the 110b node tables (no tree summaries recomputed); the MCC topology/branch heights
# from <cal>_mcc_ca.tree. The posterior tree-cloud figure is not reproduced.
# Species palette (author decision 2026-12-16): PAM #D55E00, PAP #009E73, PSA #7B2CBF; outgroup PEQ grey.
# Output: display_sources/figures_supp_v2/FigS3.{pdf,png}
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table); library(ape)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUT <- file.path(R, "display_sources/figures_supp_v2")
SK <- "/home/ps2327/.claude/skills/nature-figure/scripts"; PY <- "/home/ps2327/miniconda3/bin/python3"
source(file.path(SK, "panel_alignment.R")); source(file.path(OUT, "source/align_patch.R"))
S <- file.path(R, "24_rad_beast_orc_nuclear/final_summary")
SPC <- c(PAM = "#D55E00", PAP = "#009E73", PSA = "#7B2CBF", PEQ = "#4D4D4D")
lin <- fread(file.path(R, "24_rad_beast_orc_nuclear/postprocess_config/population_lineages.tsv"))
LIN <- setNames(lin$lineage, lin$taxon)
EPOCHS <- data.frame(label = c("Pleistocene", "Pliocene", "Miocene"), start = c(0.0117, 2.58, 5.333),
                     end = c(2.58, 5.333, 23.03), col = c("#CFE8F3", "#F6C28B", "#F4A6A6"))
XMAX <- 6.0   # common axis; oldest HPD bound 5.80 Ma (Zhang root)

panel <- function(cal) {
  tr <- read.nexus(file.path(S, paste0(cal, "_mcc_ca.tree")))
  tb <- fread(file.path(S, sprintf("figures/orc_nuclear_%s_node_ages_support_hpd.tsv", cal)))
  nt <- Ntip(tr); H <- max(node.depth.edgelength(tr))
  age <- H - node.depth.edgelength(tr)
  # tip order as stored in the MCC file (as in 110b), top to bottom
  ord <- tr$edge[tr$edge[, 2] <= nt, 2]
  y <- numeric(nt + tr$Nnode); y[ord] <- rev(seq_len(nt))
  setY <- function(n) { if (n <= nt) return(y[n]); ch <- tr$edge[tr$edge[, 1] == n, 2]; y[n] <<- mean(sapply(ch, setY)); y[n] }
  setY(nt + 1)
  seg <- rbindlist(lapply((nt + 1):(nt + tr$Nnode), function(n) {
    ch <- tr$edge[tr$edge[, 1] == n, 2]
    rbind(data.table(x = age[n], xend = age[n], y = min(y[ch]), yend = max(y[ch])),
          data.table(x = age[n], xend = age[ch], y = y[ch], yend = y[ch]))
  }))
  desc <- sapply((nt + 1):(nt + tr$Nnode), function(n) paste(sort(extract.clade(tr, n)$tip.label), collapse = ","))
  nd <- data.table(node = (nt + 1):(nt + tr$Nnode), descendants = desc, x = age[(nt + 1):(nt + tr$Nnode)],
                   y = y[(nt + 1):(nt + tr$Nnode)])
  nd <- merge(nd, tb[, .(descendants, posterior, median_age, hpd95_low, hpd95_high)], by = "descendants", all.x = TRUE)
  stopifnot(!anyNA(nd$median_age), nrow(nd) == nrow(tb))
  nd[, pp := ifelse(posterior >= .995, "1", sub("^0", "", sprintf("%.2f", posterior)))]
  # posterior label placement: first candidate box that crosses no branch segment and no other label
  # (above-left of the node as in 110b; then below-left, above-right, below-right). Box size from the 6-pt
  # glyph size on the final panel (about 0.033 Ma and 0.078 y-units per pt).
  ppx <- .033; ppy <- .078
  cand <- c(list(c(.03, .18, 1, 0), c(.03, -.18, 1, 1), c(-.03, .18, 0, 0), c(-.03, -.18, 0, 1)),
            unlist(lapply(c(.2, .4, .6), function(dx) list(c(.03 + dx, .18, 1, 0), c(.03 + dx, -.18, 1, 1),
                                                            c(-.03 - dx, .18, 0, 0), c(-.03 - dx, -.18, 0, 1))), recursive = FALSE))
  crosses <- function(b) {
    lo <- pmin(seg$x, seg$xend); hi <- pmax(seg$x, seg$xend); ylo <- pmin(seg$y, seg$yend); yhi <- pmax(seg$y, seg$yend)
    # HPD bars are thick strokes: treat them as boxes of +-0.15 y-units
    bar <- any(nd$hpd95_low <= b[2] & nd$hpd95_high >= b[1] & nd$y - .15 <= b[4] & nd$y + .15 >= b[3])
    any(lo <= b[2] & hi >= b[1] & ylo <= b[4] & yhi >= b[3]) || bar
  }
  boxes <- list()
  nd[, `:=`(lx = NA_real_, ly = NA_real_, hj = NA_real_, vj = NA_real_)]
  for (k in order(-nd$y)) {
    w <- nchar(nd$pp[k]) * 3.4 * ppx; h <- 4.6 * ppy
    for (cc in cand) {
      ax <- nd$x[k] + cc[1]; ay <- nd$y[k] + cc[2]
      # x axis is reversed: hjust = 1 puts the box on the older side (larger x)
      bx <- if (cc[3] == 1) c(ax, ax + w) else c(ax - w, ax)
      by <- if (cc[4] == 0) c(ay, ay + h) else c(ay - h, ay)
      b <- c(bx, by)
      clash <- crosses(b) || any(vapply(boxes, function(o) o[1] <= b[2] && o[2] >= b[1] && o[3] <= b[4] && o[4] >= b[3], TRUE))
      if (!clash || identical(cc, cand[[length(cand)]])) {
        if (clash) message("posterior label for node ", nd$node[k], " could not be placed without overlap")
        nd[k, `:=`(lx = ax, ly = ay, hj = cc[3], vj = cc[4])]; boxes[[length(boxes) + 1]] <- b; break
      }
    }
  }
  tips <- data.table(tip = tr$tip.label, y = y[seq_len(nt)])
  tips[, col := SPC[LIN[tip]]]
  stopifnot(!anyNA(tips$col))
  band_y <- nt + .9; band_h <- .9
  ggplot() +
    geom_rect(data = EPOCHS, aes(xmin = start, xmax = pmin(end, XMAX), ymin = band_y, ymax = band_y + band_h),
              fill = EPOCHS$col, colour = "white", linewidth = .3) +
    geom_text(data = EPOCHS[pmin(EPOCHS$end, XMAX) - EPOCHS$start > 1, ], aes(x = (start + pmin(end, XMAX)) / 2, y = band_y + band_h / 2, label = label),
              size = 6.5 / .pt, fontface = "bold") +
    geom_segment(data = nd, aes(x = hpd95_low, xend = hpd95_high, y = y, yend = y), colour = "#4C9CC4",
                 alpha = .40, linewidth = 1.5, lineend = "butt") +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), linewidth = .3, colour = "#222222",
                 lineend = "square") +
    geom_point(data = nd, aes(median_age, y), size = .55, colour = "#155D7A") +
    geom_text(data = nd, aes(x = lx, y = ly, label = pp, hjust = hj, vjust = vj), size = 6 / .pt,
              colour = "#333333") +
    geom_text(data = tips, aes(x = -.07, y = y, label = tip), colour = tips$col, hjust = 0, size = 6.5 / .pt,
              fontface = "bold") +
    scale_x_reverse(limits = c(XMAX, -.62), breaks = 6:0, expand = c(0, 0)) +
    scale_y_continuous(limits = c(.4, band_y + band_h + .05), expand = c(0, 0)) +
    labs(x = "Time before present (Ma)", y = NULL) +
    theme_classic(base_size = 7, base_family = "Helvetica") +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          axis.line.x = element_line(linewidth = .3), axis.ticks.x = element_line(linewidth = .3),
          axis.text.x = element_text(size = 7, colour = "black"), axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 3, 2, 2))
}
# shared compact key (species colours) drawn as a caption-like strip under both panels
key <- ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +
  annotate("point", x = c(.005, .115, .235), y = .5, shape = 15, size = 2.2, colour = SPC[c("PAM", "PAP", "PSA")]) +
  annotate("text", x = c(.017, .127, .247), y = .5, hjust = 0, size = 7 / .pt, fontface = "italic",
           label = c("P. amabilis", "P. aphrodite", "P. sanderiana"), family = "Helvetica") +
  annotate("text", x = .375, y = .5, hjust = 0, size = 7 / .pt, family = "Helvetica",
           label = "Blue bar, 95% HPD; dot, median node age; grey number, posterior probability")
p <- ((panel("givnish") | panel("zhang")) / key) + plot_layout(heights = c(1, .025)) +
  plot_annotation(tag_levels = list(c("a", "b", ""))) &
  theme(plot.tag = element_text(size = 9.6, face = "bold", family = "Helvetica"),
        plot.background = element_rect(fill = "white", colour = NA))
W <- 17 / 2.54; H <- 16.5 / 2.54
stem <- file.path(OUT, "FigS3")
ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = pdf, bg = "white", useDingbats = FALSE)
ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = 400, bg = "white")
cat("wrote", stem, "\n")
