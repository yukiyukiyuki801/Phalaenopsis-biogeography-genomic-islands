#!/usr/bin/env Rscript
# Fig. 2c compact colour key (2026-12-16, author request: no space-wasting keys). Single-region colours are
# keyed on the region map (Fig. 2b), so this strip shows only tip-label (species) colours and the multi-region
# range colours present in the pies. Colours from the 106c all24 legend table and the 106c species palette.
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
setwd("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2")
st <- fread("29_newtree_reruns/biogeobears/givnish/all24/figures/newtree_givnish_graph_connected_all24_biogeobears_state_color_legend.tsv")
sp <- fread("19_biogeobears/fix_v2_config/species_palette_figS16.tsv")
mr <- st[state_type != "single region"]
mr[, lab := ifelse(state_code == "other", "Other (< 0.01)", gsub(" ", "", state_code))]
sw <- 0.9  # swatch width in x units
d1 <- data.table(x = c(0, 4.2, 8.6), lab = c("P. amabilis", "P. aphrodite", "P. sanderiana"), col = sp$color[match(c("PAM","PAP","PSA"), sp$species)])
xs <- cumsum(c(0, nchar(mr$lab[-nrow(mr)]) * 0.42 + 1.6))
d2 <- data.table(x = xs, lab = mr$lab, col = mr$color)
g <- ggplot() +
  annotate("text", x = -0.3, y = 2, label = "Tip labels", hjust = 1, size = 2.5, fontface = "bold") +
  geom_text(data = d1, aes(x, 2, label = lab), colour = d1$col, hjust = 0, size = 2.5, fontface = "bold.italic") +
  annotate("text", x = -0.3, y = 1, label = "Multi-region ranges", hjust = 1, size = 2.5, fontface = "bold") +
  geom_tile(data = d2, aes(x + sw / 2, 1), fill = d2$col, width = sw, height = 0.55, colour = "black", linewidth = 0.2) +
  geom_text(data = d2, aes(x + sw + 0.2, 1, label = lab), hjust = 0, size = 2.4) +
  scale_x_continuous(limits = c(-6.2, max(xs) + 5.5), expand = c(0, 0)) + scale_y_continuous(limits = c(0.55, 2.4)) +
  theme_void()
out <- "display_sources/source_data/fig2c_compact_key_v2"
ggsave(paste0(out, ".pdf"), g, width = 17, height = 1.25, units = "cm", device = cairo_pdf)
ggsave(paste0(out, ".png"), g, width = 17, height = 1.25, units = "cm", dpi = 400, bg = "white")
