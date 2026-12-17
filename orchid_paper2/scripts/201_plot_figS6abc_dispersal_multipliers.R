#!/usr/bin/env Rscript
# Fig. S6a-c: BioGeoBEARS dispersal-multiplier matrices, compact re-render of
# scripts/182_plot_figS8_dispersal_multipliers.R (same inputs, colours and cell values). Changes: panel letters
# instead of titled strips (matrix names move to short subtitles), 6.5-pt cell values, legend at the right,
# area-name key dropped (region letters are keyed in the map legend of Fig. S6d-g and in Fig. 2).
# Inputs : 29_newtree_reruns/biogeobears/givnish/inputs/{adj,lgm3,lgm2}_dispersal_multipliers.txt, area_order.tsv
# Output : display_sources/figures_supp_v2/source/FigS6abc_dispersal_multipliers.pdf
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
root <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
inp  <- file.path(root, "29_newtree_reruns/biogeobears/givnish/inputs")
OUT  <- file.path(root, "display_sources/figures_supp_v2")
SK <- "/home/ps2327/.claude/skills/nature-figure/scripts"; PY <- "/home/ps2327/miniconda3/bin/python3"
source(file.path(SK, "panel_alignment.R")); source(file.path(OUT, "source/align_patch.R"))
areas <- fread(file.path(inp, "area_order.tsv"))
read_m <- function(f) {
  x <- readLines(file.path(inp, f)); x <- x[nzchar(x) & x != "END"]
  hd <- strsplit(x[1], "\t")[[1]]
  m <- do.call(rbind, lapply(strsplit(x[-1], "\t"), as.numeric)); dimnames(m) <- list(hd, hd); m
}
sets <- c(adj = "Adjacency (present geography)", lgm3 = "LGM land bridges, three levels", lgm2 = "LGM land bridges, two levels")
cols <- c("0.1" = "#F0F0F0", "0.5" = "#9ECAE1", "1" = "#08519C")
lv <- areas$code
mk <- function(k, first, legend = FALSE) {
  m <- read_m(paste0(k, "_dispersal_multipliers.txt"))
  d <- data.table(from = factor(rep(rownames(m), ncol(m)), rev(lv)), to = factor(rep(colnames(m), each = nrow(m)), lv),
                  w = as.vector(m))
  d[, wf := factor(w, c(0.1, 0.5, 1))]
  ggplot(d, aes(to, from, fill = wf)) +
    geom_tile(colour = "white", linewidth = .35) +
    geom_text(aes(label = format(w, nsmall = 1), colour = w == 1), size = 6 / .pt, family = "Helvetica") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey25"), guide = "none") +
    scale_fill_manual(values = cols, name = "Dispersal\nmultiplier", limits = c("0.1", "0.5", "1"), drop = FALSE) +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    coord_equal() + (if (legend) NULL else guides(fill = "none")) +
    labs(x = NULL, y = if (first) "From area (rows) to area (columns)" else NULL, subtitle = sets[[k]]) +
    theme_minimal(base_size = 7, base_family = "Helvetica") +
    theme(panel.grid = element_blank(), axis.text = element_text(size = 6.5, colour = "black"),
          axis.title.y = element_text(size = 7), plot.subtitle = element_text(size = 7, margin = margin(0, 0, 1, 0)),
          legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5),
          legend.key.size = unit(3, "mm"), plot.margin = margin(1, 3, 1, 1))
}
p <- (mk("adj", TRUE) | mk("lgm3", FALSE, legend = TRUE) | mk("lgm2", FALSE)) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9.6, face = "bold", family = "Helvetica"),
        plot.background = element_rect(fill = "white", colour = NA))
W <- 17 / 2.54; H <- 6.0 / 2.54
stem <- file.path(OUT, "source/FigS6abc_dispersal_multipliers")
# alignment gate not auditable here (collected guide/caption -> patchwork grob without top-level panel cells);
# the three matrices are identical 10x10 coord_equal tiles in one row and are checked visually.
ggsave(paste0(stem, ".pdf"), p, width = W, height = H, device = pdf, bg = "white", useDingbats = FALSE)
ggsave(paste0(stem, ".png"), p, width = W, height = H, dpi = 400, bg = "white")
cat("wrote", stem, "\n")
