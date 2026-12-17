#!/usr/bin/env Rscript
# Fig. S1: single-copy orthologue MCMCTree chronograms, Givnish (a) and Zhang (b)
# calibration sets. Re-plot at journal size (17 cm) of the author's design in
# scripts/85_plot_single_copy_dated_tree.py (geological period band, median node age, 95% CI bar,
# "median [low-high]" node labels, italic species tips) from its node-age tables; no MCMC is re-read.
# Inputs : 15_ortholog_phylogenomics/single_copy_dating/plots/single_copy_mcmctree_<cal>_multipoint_node_ages.tsv
# Output : display_sources/figures_supp_v2/FigS1.{pdf,png}
# Usage  : Rscript scripts/197_plot_figS1_mcmctree_chronograms.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table)})
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUT <- file.path(R, "display_sources/figures_supp_v2")
SK <- "/home/ps2327/.claude/skills/nature-figure/scripts"
source(file.path(SK, "panel_alignment.R"))
PY <- "/home/ps2327/miniconda3/bin/python3"
source(file.path(OUT, "source/align_patch.R"))  # null-unit measurement fix for the skill helper

# fixed input topology of scripts/85 (MCMCTree node ids)
TIPS <- c("RICE", "ASPA", "APO", "VPLA", "PGUA", "DCAT", "DNOB", "PEQ", "PAP", "PAM")
TIP_LABEL <- c(RICE = "Oryza sativa", ASPA = "Asparagus officinalis", APO = "Apostasia shenzhenica",
               VPLA = "Vanilla planifolia", PGUA = "Platanthera guangdongensis", DCAT = "Dendrobium catenatum",
               DNOB = "Dendrobium nobile", PEQ = "Phalaenopsis equestris", PAP = "Phalaenopsis aphrodite",
               PAM = "Phalaenopsis amabilis")
CHILDREN <- list(n11 = c("RICE", "n12"), n12 = c("ASPA", "n13"), n13 = c("APO", "n14"), n14 = c("VPLA", "n15"),
                 n15 = c("PGUA", "n16"), n16 = c("n17", "n18"), n17 = c("DCAT", "DNOB"), n18 = c("n19", "PEQ"),
                 n19 = c("PAP", "PAM"))
PERIODS <- data.frame(label = c("Quaternary", "Neogene", "Paleogene", "Cretaceous", "Jurassic"),
                      start = c(0, 2.58, 23.03, 66, 145), end = c(2.58, 23.03, 66, 145, 201.4),
                      col = c("#F6E8A6", "#F2B56B", "#E99D8F", "#8FCB82", "#6FC5C8"))
XMAX <- 210  # common time axis for both panels (older HPD bound = 201.3 Ma)
FS <- 6.5 / .pt  # 6.5-pt text in ggplot size units

panel <- function(cal) {
  s <- fread(file.path(R, sprintf("15_ortholog_phylogenomics/single_copy_dating/plots/single_copy_mcmctree_%s_multipoint_node_ages.tsv", cal)))
  y <- setNames(rev(seq_along(TIPS)), TIPS)
  sety <- function(n) { if (!is.na(y[n])) return(y[[n]]); v <- mean(sapply(CHILDREN[[n]], sety)); y[n] <<- v; v }
  sety("n11")
  age <- setNames(c(rep(0, length(TIPS)), s$median_ma), c(TIPS, s$node))
  seg <- rbindlist(lapply(names(CHILDREN), function(n) {
    ch <- CHILDREN[[n]]
    rbind(data.table(x = age[[n]], xend = age[[n]], y = min(y[ch]), yend = max(y[ch])),
          data.table(x = age[[n]], xend = age[ch], y = y[ch], yend = y[ch]))
  }))
  s[, `:=`(y = y[node], lab = sprintf("%.1f [%.1f–%.1f]", median_ma, ci_low_ma, ci_high_ma),
             lab2 = sprintf("%.1f\n[%.1f–%.1f]", median_ma, ci_low_ma, ci_high_ma))]
  band_y <- length(TIPS) + .75; band_h <- .62
  per <- within(PERIODS, { end <- pmin(end, XMAX) })
  tips <- data.table(tip = TIPS, y = y[TIPS], lab = TIP_LABEL[TIPS])
  ggplot() +
    geom_rect(data = per, aes(xmin = start, xmax = end, ymin = band_y, ymax = band_y + band_h), fill = per$col,
              colour = "white", linewidth = .3) +
    geom_text(data = per[per$end - per$start > 15, ], aes(x = (start + end) / 2, y = band_y + band_h / 2, label = label),
              size = FS, fontface = "bold") +
    geom_segment(data = s, aes(x = ci_low_ma, xend = ci_high_ma, y = y, yend = y), colour = "#4C9CC4", alpha = .42,
                 linewidth = 2.2, lineend = "butt") +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), linewidth = .4, lineend = "square") +
    geom_point(data = s, aes(median_ma, y), size = .9, colour = "#155D7A") +
    # labels below-left of each node (older side, under the incoming branch: free space in this ladder tree);
    # two lines for old nodes, one line for the young (< 10 Ma) nodes
    geom_label(data = s[median_ma >= 10], aes(x = median_ma + 1.5, y = y - .15, label = lab2), hjust = 1, vjust = 1,
               lineheight = .9, size = FS, colour = "#155D7A", fill = "white", label.size = 0,
               label.padding = unit(.2, "mm"), family = "Helvetica") +
    geom_label(data = s[median_ma < 10], aes(x = median_ma + 1.5, y = y - .15, label = lab), hjust = 1, vjust = 1,
               size = FS, colour = "#155D7A", fill = "white", label.size = 0, label.padding = unit(.2, "mm"),
               family = "Helvetica") +
    geom_text(data = tips, aes(x = -2.5, y = y, label = lab), hjust = 0, size = 7 / .pt, fontface = "italic") +
    scale_x_reverse(limits = c(XMAX, -62), breaks = seq(200, 0, -50), expand = c(0, 0)) +
    scale_y_continuous(limits = c(.5, band_y + band_h + .05), expand = c(0, 0)) +
    labs(x = "Time before present (Ma)", y = NULL) +
    theme_classic(base_size = 7, base_family = "Helvetica") +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
          axis.line.x = element_line(linewidth = .3), axis.ticks.x = element_line(linewidth = .3),
          axis.text.x = element_text(size = 7, colour = "black"), axis.title.x = element_text(size = 7),
          plot.margin = margin(2, 2, 2, 2))
}
p <- (panel("givnish") / panel("zhang")) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9.6, face = "bold", family = "Helvetica"), plot.tag.position = c(0, 1),
        plot.background = element_rect(fill = "white", colour = NA))
W <- 17 / 2.54; H <- 15.5 / 2.54
stem <- file.path(OUT, "FigS1")
require_patchwork_panel_alignment(p, manifest_path = file.path(OUT, "qa/FigS1.alignment-layout.json"),
  report_path = file.path(OUT, "qa/FigS1.alignment.json"), width_in = W, height_in = H,
  audit_script = file.path(SK, "audit_panel_alignment.py"), python = PY)
ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = pdf, bg = "white", useDingbats = FALSE)
ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = 400, bg = "white")
cat("wrote", stem, "\n")
