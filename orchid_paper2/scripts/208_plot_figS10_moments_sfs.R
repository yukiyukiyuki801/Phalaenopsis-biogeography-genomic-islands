#!/usr/bin/env Rscript
# Fig. S10: observed vs best-model (SC_2N2m) folded 2D-SFS and Anscombe residuals per species pair.
# Same arrays as the previous Fig. S15 (scripts/187 `compute`: model SFS rebuilt from the best refined
# parameters, log-likelihood reproduced), exported to TSV by scripts/207. One shared log10 count scale for
# data and model, one residual scale (clipped at +/-6); column headers on the top row only.
# Usage: Rscript scripts/208_plot_figS10_moments_sfs.R
source("/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/204_supp_v2_helpers.R")
th <- th_supp()
d <- fread(file.path(ROOT, "display_sources/source_data/moments_sfs/moments_sfs_SC_2N2m_long.tsv"))
d <- d[masked == 0]
sp <- c(PAM = "P. amabilis", PAP = "P. aphrodite", PSA = "P. sanderiana")
pairs <- c("PAM-PAP", "PAM-PSA", "PAP-PSA")
cmax <- max(d[data > 0, data], d[model > 0, model]); cmin <- 1
panel <- function(pair, what, first_row, first_col) {
  pp <- pair; z <- d[d$pair == pp]; s <- strsplit(pp, "-")[[1]]
  if (what == "resid") { z[, v := pmax(pmin(resid, 6), -6)]; z <- z[is.finite(v)] }
  else { z[, v := get(what)]; z <- z[is.finite(v) & v > 0] }
  g <- ggplot(z, aes(j, i, fill = v)) + geom_tile() +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
    labs(x = bquote(italic(.(sp[s[2]]))~"minor-allele count"),
         y = if (first_col) bquote(italic(.(sp[s[1]]))~"minor-allele count") else NULL,
         title = if (first_row) c(data = "Data", model = "Model (SC_2N2m)", resid = "Anscombe residual")[[what]] else NULL) +
    th + theme(panel.border = element_rect(fill = NA, linewidth = .3), axis.line = element_blank(),
               plot.title = element_text(size = 7, hjust = .5, margin = margin(0, 0, 2, 0)),
               axis.title.x = element_text(size = 6.5), axis.title.y = element_text(size = 6.5))
  if (what == "resid")
    g + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-6, 6),
                             name = "Residual (clipped at ±6)", breaks = c(-6, -3, 0, 3, 6))
  else
    g + scale_fill_viridis_c(trans = "log10", limits = c(cmin, cmax), oob = scales::squish, name = "Sites per SFS cell (data, model; < 1 shown as 1)",
                             breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1,000"))
}
ps <- list()
for (r in seq_along(pairs)) for (w in c("data", "model", "resid"))
  ps[[length(ps) + 1]] <- panel(pairs[r], w, r == 1, w == "data")
fig <- wrap_plots(ps, ncol = 3) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.key.width = unit(9, "mm"), legend.key.height = unit(2.2, "mm"),
        legend.title.position = "top", legend.box.spacing = unit(1, "mm"), legend.spacing.x = unit(10, "mm"))
save_supp(fig, "FigS10", 17, 17.5, align = FALSE)
print(unique(d[, .(pair, ll)]))
