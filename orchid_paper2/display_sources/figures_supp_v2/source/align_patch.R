# Patch for the nature-figure panel_alignment.R measurement: with the installed patchwork the
# top-level gtable widths/heights include "null" units that convert to 0 pt outside a viewport.
# Null units are given their share of the remaining page space; the skill's writer/audit is reused.
.null_pt <- function(u, total, horiz) {
  ty <- grid::unitType(u); nul <- ty == "null"; pt <- numeric(length(u))
  for (i in which(!nul)) pt[i] <- if (horiz) grid::convertWidth(u[i], "pt", TRUE) else grid::convertHeight(u[i], "pt", TRUE)
  if (any(nul)) { w <- as.numeric(u)[nul]; pt[nul] <- (total - sum(pt)) * w / sum(w) }
  pt
}
local({
  f <- write_patchwork_panel_layout
  txt <- deparse(body(f), width.cutoff = 500L)
  txt <- sub("grid::convertWidth(grob$widths, \"pt\", valueOnly = TRUE)", ".null_pt(grob$widths, width_in * 72, TRUE)", txt, fixed = TRUE)
  txt <- sub("grid::convertHeight(grob$heights, \"pt\", valueOnly = TRUE)", ".null_pt(grob$heights, height_in * 72, FALSE)", txt, fixed = TRUE)
  body(f) <- parse(text = txt)[[1]]
  assign("write_patchwork_panel_layout", f, envir = globalenv())
})
