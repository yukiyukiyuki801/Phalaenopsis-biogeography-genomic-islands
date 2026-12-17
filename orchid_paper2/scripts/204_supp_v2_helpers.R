# Shared helpers for the supplementary figure set (Figs S7-S13; scripts 205-211).
# Theme: 7-pt Helvetica body, 6-pt minimum glyph at final size (17 cm wide), bold lowercase 8-pt tags.
# save_supp(): exports PDF (cairo) + PNG (ragg, 400 dpi) at the final physical size and, for
# patchwork figures, writes the render-time panel-alignment manifest/report of the nature-figure skill.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(data.table)})
ROOT <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUTV2 <- file.path(ROOT, "display_sources/figures_supp_v2")
QAV2 <- file.path(OUTV2, "qa")
dir.create(QAV2, recursive = TRUE, showWarnings = FALSE)
SKILL <- "/home/ps2327/.claude/skills/nature-figure/scripts"
source(file.path(SKILL, "panel_alignment.R"))

# species palette (author decision 2026-12-16; Fig. 2 / BA3 map): PAM orange, PAP green, PSA purple
SPC <- c(PAM = "#D55E00", PAP = "#009E73", PSA = "#7B2CBF")
# species-pair colours = RGB midpoint of the two species colours
mixcol <- function(a, b) { m <- (grDevices::col2rgb(a) + grDevices::col2rgb(b)) / 2; grDevices::rgb(m[1], m[2], m[3], maxColorValue = 255) }
PAIRC <- c("PAM-PAP" = mixcol(SPC[["PAM"]], SPC[["PAP"]]), "PAM-PSA" = mixcol(SPC[["PAM"]], SPC[["PSA"]]),
           "PAP-PSA" = mixcol(SPC[["PAP"]], SPC[["PSA"]]))
# signature-class colours of Fig. 5 / Fig. S17 (scripts/181)
CLASS_COL <- c(divergence_with_gene_flow = "#E69F00", allopatric_selection = "#0072B2",
               recurrent_selection = "#CC79A7", balancing_selection = "#8C510A", unclassified = "grey78")  # 2026-12-16: brown, not PAP green
PT <- 1 / .pt                     # geom text size for 1 pt
TXT6 <- 6.2 * PT                  # 6.2-pt annotation text

th_supp <- function(base = 7) {
  theme_classic(base_size = base, base_family = "Helvetica") +
    theme(plot.tag = element_text(face = "bold", size = 9.6),   # = scripts/188 LABEL_PT
          plot.tag.position = c(0, 1),
          axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
          axis.text = element_text(size = 6.5, colour = "grey15"), axis.title = element_text(size = 7),
          legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.5),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"),
          strip.text = element_text(size = 6.8, margin = margin(1, 0, 1, 0)),
          plot.margin = margin(2, 3, 2, 3),
          # no stroked outlines on background rectangles (keeps the PDF collision audit clean)
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          legend.background = element_rect(fill = NA, colour = NA), legend.key = element_rect(fill = NA, colour = NA),
          strip.background = element_blank())
}

save_supp <- function(plot, stem, width_cm, height_cm, align = TRUE, ...) {
  w <- width_cm / 2.54; h <- height_cm / 2.54
  if (align && inherits(plot, "patchwork")) {
    res <- try(require_patchwork_panel_alignment(
      plot, manifest_path = file.path(QAV2, paste0(stem, ".alignment-layout.json")),
      report_path = file.path(QAV2, paste0(stem, ".alignment.json")),
      width_in = w, height_in = h, audit_script = file.path(SKILL, "audit_panel_alignment.py"),
      python = "/home/ps2327/miniconda3/bin/python3", strict = FALSE, ...), silent = TRUE)
    if (inherits(res, "try-error")) message("ALIGNMENT: ", conditionMessage(attr(res, "condition")))
  }
  grDevices::cairo_pdf(file.path(OUTV2, paste0(stem, ".pdf")), width = w, height = h, family = "Helvetica")
  print(plot); invisible(dev.off())
  ragg::agg_png(file.path(OUTV2, paste0(stem, ".png")), width = w, height = h, units = "in", res = 400)
  print(plot); invisible(dev.off())
  message("wrote ", stem)
}
theme_set(th_supp())   # patchwork annotation/background inherit the same white, unstroked background
