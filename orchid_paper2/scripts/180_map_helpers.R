# Shared map helpers for scripts/180 (Fig. 4) and scripts/184 (Fig. S13). Sourced, not run directly.
# Land masks follow scripts/169: present land = ETOPO1 >= 0 m; LGM land = ETOPO1 >= -120 m.
MAP_EXT <- c(104, 150, -20, 25.5)
.etopo <- NULL
load_etopo <- function() {
  if (is.null(.etopo)) {
    e <- rast(file.path(root, "27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc"))
    .etopo <<- crop(e, ext(MAP_EXT[1] - 1, MAP_EXT[2] + 1, MAP_EXT[3] - 1, MAP_EXT[4] + 1))
  }
  .etopo
}
etopo_on <- function(r) resample(load_etopo(), r, method = "average")
.lines <- NULL
shorelines <- function() {
  if (is.null(.lines)) {
    e <- crop(load_etopo(), ext(MAP_EXT))
    e <- aggregate(e, 2, mean)
    cl <- as.contour(e, levels = c(0, -120))
    s <- st_as_sf(cl); st_crs(s) <- 4326
    .lines <<- s
  }
  .lines
}
pops <- function() {
  g <- fread(file.path(root, "27_habitat_vs_landbridge/population_groups.tsv"))
  g[, sp := factor(species, c("PAM", "PAP", "PSA"))]
  g
}
# author palette for all paper figures (2026-12-16; Fig. 2 / BA3 map)
sp_col <- function() c(PAM = "#D55E00", PAP = "#009E73", PSA = "#7B2CBF")
sp_lab <- c(PAM = expression(italic("P. amabilis")), PAP = expression(italic("P. aphrodite")), PSA = expression(italic("P. sanderiana")))
rast_df <- function(r, lgm, fact = 2) {
  r <- crop(r, ext(MAP_EXT))
  e <- etopo_on(r)
  r <- mask(r, e >= (if (lgm) -120 else 0), maskvalues = FALSE)
  if (fact > 1) r <- aggregate(r, fact, mean, na.rm = TRUE)
  d <- as.data.frame(r, xy = TRUE, na.rm = TRUE); names(d)[3] <- "v"; as.data.table(d)
}
map_theme <- function() theme_void(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 7, hjust = 0, margin = margin(0, 0, 1, 0)),
        plot.tag = element_text(face = "bold", size = 9),
        panel.border = element_rect(fill = NA, colour = "grey40", linewidth = .3),
        panel.background = element_rect(fill = "#DCE6EE", colour = NA),
        legend.key = element_rect(fill = "white", colour = NA), legend.key.size = unit(3, "mm"), legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5))
base_map <- function(d, title, lgm, fill_scale, show_legend, points = TRUE, species = c("PAM", "PAP", "PSA"), psize = 1.3) {
  sl <- shorelines()
  p <- ggplot() + geom_raster(data = d, aes(x, y, fill = v)) + fill_scale
  if (lgm) p <- p + geom_sf(data = sl[sl$level == 0, ], colour = "grey35", linewidth = .12, linetype = "22")
  else p <- p + geom_sf(data = sl[sl$level == 0, ], colour = "grey20", linewidth = .15)
  if (lgm) p <- p + geom_sf(data = sl[sl$level == -120, ], colour = "black", linewidth = .2)
  if (points) {
    keep <- species; g <- pops(); g <- g[as.character(sp) %in% keep]
    # simple filled symbols (author request 2026-12-16): species colour fill, thin black outline
    p <- p + ggnewscale::new_scale_fill() + geom_point(data = g, aes(lon, lat, shape = sp, fill = sp), colour = "black", size = psize, stroke = .2) +
      scale_discrete_manual("fill", values = sp_col(), labels = sp_lab, name = NULL, guide = "none") +
      scale_shape_manual(values = c(PAM = 21, PAP = 24, PSA = 22), labels = sp_lab, name = NULL,
                         guide = guide_legend(override.aes = list(fill = unname(sp_col()[intersect(c("PAM", "PAP", "PSA"), keep)]), size = 2)))
  }
  p + coord_sf(xlim = MAP_EXT[1:2], ylim = MAP_EXT[3:4], expand = FALSE, crs = 4326) +
    labs(title = title) + map_theme() + theme(legend.position = if (show_legend) "bottom" else "none")
}
# white-to-purple suitability scale (author request 2026-12-16); point fill uses a second scale (ggnewscale)
suit_scale <- function(bw = 35) scale_fill_gradient(low = "#FFFFFF", high = "#4A1486", limits = c(0, 1), name = "Suitability (cloglog)",
                                              guide = guide_colourbar(barwidth = unit(bw, "mm"), barheight = unit(2.5, "mm"), title.vjust = .9))
suit_map <- function(f, title, lgm, show_legend, points = TRUE, species = c("PAM", "PAP", "PSA"), psize = 1.3, fact = 2)
  base_map(rast_df(rast(f), lgm, fact), title, lgm, suit_scale(), show_legend, points, species, psize)
get_legend_grob <- function(p) {
  g <- ggplotGrob(p); i <- grep("^guide-box", g$layout$name)
  i <- i[sapply(i, function(k) !inherits(g$grobs[[k]], "zeroGrob"))]
  g$grobs[[i[1]]]
}
cowplot_free_legend <- function(p) wrap_elements(full = get_legend_grob(p))
# 2026-12-21: km scale bar for lon/lat maps; the length in degrees of longitude is
# km / (111.32 cos(lat)) at the latitude where the bar is drawn. x_right = longitude of the bar's right end;
# text_pt = label size in pt; tick = end-tick height in degrees of latitude. Returns ggplot layers (annotate).
# bg: fill of a borderless box behind the label (e.g. "white" on gridded theme_bw maps so grid lines do not cross the text).
scale_bar <- function(km, x_right, lat, text_pt = 6.5, tick = 0.6, colour = "black", lw = 0.45, family = "Helvetica", gap = 0.5, bg = NA) {
  deg <- km / (111.32 * cos(lat * pi / 180)); x0 <- x_right - deg
  list(annotate("segment", x = x0, xend = x_right, y = lat, yend = lat, colour = colour, linewidth = lw, lineend = "butt"),
       annotate("segment", x = c(x0, x_right), xend = c(x0, x_right), y = lat, yend = lat + tick, colour = colour, linewidth = lw, lineend = "butt"),
       if (is.na(bg)) annotate("text", x = (x0 + x_right) / 2, y = lat + gap, label = paste(km, "km"), size = text_pt / .pt,
                family = family, colour = colour, vjust = 0)
       else annotate("label", x = (x0 + x_right) / 2, y = lat + gap, label = paste(km, "km"), size = text_pt / .pt,
                     family = family, colour = colour, vjust = 0, fill = bg, label.size = 0, label.padding = unit(0.05, "lines")))
}
