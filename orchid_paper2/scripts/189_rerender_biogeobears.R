#!/usr/bin/env Rscript
# Re-render the BioGeoBEARS all-24 pie chronogram and state legend at journal size
# (Fig. 2a/c and Fig. S9) WITHOUT refitting anything.
#
# The original figures (106c, 15 x 14 in page, 12-pt base) give ~3.6-pt tip labels when
# reduced to the 17-cm page width. This wrapper runs the unchanged
# scripts/106c_summarize_plot_biogeobears_scenario_lgm.R with --out pointing to a NEW folder
# (inside display_sources/source_data/), and overrides grDevices pdf()/png()
# so that the same drawing code is written on a 7.2 x 6.6-in page (legend 7.2 x 4.6 in) with a 7-pt (legend 8-pt) base font. 106c reads
# the stored fits in <base>/runs and selects the plotted model itself (lowest MCC AICc), so the
# selected model is re-derived and written to <out>/selected_mcc_model.txt for checking.
# Nothing under <base> is written (106c writes only to --out).
#
# Usage: Rscript scripts/189_rerender_biogeobears.R --base=29_newtree_reruns/biogeobears/givnish \
#          --out=display_sources/source_data/biogeobears_givnish_all24 --models=all24 --tag=all24
.orig_pdf <- grDevices::pdf; .orig_png <- grDevices::png
pdf <- function(file, width, height, ...) {
  legend <- grepl("state_color_legend", file)
  .orig_pdf(file, width = 7.2, height = if (legend) 4.6 else 6.6, pointsize = if (legend) 8 else 7,
            useDingbats = FALSE)
}
png <- function(filename, width, height, res, ...) {
  legend <- grepl("state_color_legend", filename)
  .orig_png(filename, width = 7.2 * 300, height = (if (legend) 4.6 else 6.6) * 300, res = 300,
            pointsize = if (legend) 8 else 7)
}
args <- commandArgs(trailingOnly = TRUE)
if (!any(grepl("^--out=", args))) stop("--out is required (must be a new folder)")
out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
base <- sub("^--base=", "", grep("^--base=", args, value = TRUE))
if (normalizePath(out, mustWork = FALSE) == normalizePath(base)) stop("--out must differ from --base")
if (dir.exists(out) && length(list.files(out))) stop("--out exists and is not empty")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "106c_summarize_plot_biogeobears_scenario_lgm.R"), local = TRUE)
