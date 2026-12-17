#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(terra))

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else "/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2"
project <- dirname(root)
clim <- file.path(root, "enm", "climate", "worldclim_2p5m")
occ_dir <- file.path(root, "enm", "occurrences")
var_dir <- file.path(root, "enm", "variable_selection")
derived <- file.path(clim, "derived")
dir.create(occ_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(var_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(derived, recursive = TRUE, showWarnings = FALSE)

set.seed(as.integer(Sys.getenv("ENM_SEED", "20260804")))
cor_cutoff <- as.numeric(Sys.getenv("ENM_COR_CUTOFF", "0.8"))
bio_names <- paste0("bio", 1:19)
# Preference order is used only to decide which member of a correlated pair
# survives. Temperature and precipitation extremes are deliberately evaluated
# before averages and derived/seasonal variables.
priority <- c(
  "bio5", "bio6", "bio13", "bio14", "bio16", "bio17",
  "bio10", "bio11", "bio18", "bio19", "bio7", "bio4", "bio15",
  "bio12", "bio1", "bio2", "bio3", "bio8", "bio9"
)

unzip_dir <- function(d) {
  z <- list.files(d, "[.]zip$", full.names = TRUE, ignore.case = TRUE)
  for (f in z) {
    marker <- paste0(f, ".unzipped")
    if (!file.exists(marker)) {
      unzip(f, exdir = d)
      file.create(marker)
    }
  }
}

normalize <- function(x) {
  nm <- tolower(names(x))
  id <- vapply(nm, function(s) {
    hit <- regmatches(s, regexpr("(bio|bi)[_-]?[0-9]{1,2}", s, perl=TRUE))
    if (!length(hit) || !nchar(hit)) return(NA_integer_)
    as.integer(gsub("[^0-9]", "", hit))
  }, integer(1))
  if (anyNA(id) || !all(1:19 %in% id)) stop("Cannot identify BIO1-19: ", paste(nm, collapse=","))
  names(x) <- paste0("bio", id)
  x[[bio_names]]
}

load_stack <- function(d) {
  unzip_dir(d)
  f <- list.files(d, "[.](tif|bil|asc)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  if (!length(f)) stop("No climate rasters in ", d)
  normalize(rast(f))
}

meta_file <- file.path(project, "phalaenopsis_mac20260730", "full_170samples_popmap.csv")
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
stopifnot(all(c("id", "longitude", "latitude", "pop") %in% names(meta)))
meta$species <- sub("^((PAM|PAP|PSA)).*$", "\\1", meta$id)
meta <- meta[meta$species %in% c("PAM", "PAP", "PSA") & is.finite(meta$longitude) & is.finite(meta$latitude), ]
meta$clade <- ifelse(meta$species == "PAM", "pam", "pap_psa")

# The accessible projection area includes all collection points plus an
# 8-degree buffer, bounded to the biologically relevant Indo-Pacific region.
study_ext <- ext(max(90, min(meta$longitude)-8), min(155, max(meta$longitude)+8),
                 max(-30, min(meta$latitude)-8), min(35, max(meta$latitude)+8))
current <- crop(load_stack(file.path(clim, "current")), study_ext, snap = "out")

align <- function(x) {
  x <- crop(x, ext(current), snap = "out")
  if (!same.crs(x, current)) x <- project(x, current, method = "bilinear")
  if (!compareGeom(x, current, stopOnError = FALSE)) x <- resample(x, current, method = "bilinear")
  normalize(x)
}

# WorldClim v1 normally stores the temperature-derived BIO layers in the same
# native scale (degrees C x10 where applicable). Detect and repair only an
# unambiguous ten-fold mismatch relative to current climate. BIO3 and BIO4 are
# excluded because they are a percentage and SD x100, respectively.
temperature_bio <- c("bio1", "bio2", paste0("bio", 5:11))
robust_magnitude <- function(r) {
  z <- spatSample(abs(r), size=min(50000, ncell(r)), method="random",
                  na.rm=TRUE, values=TRUE, as.df=TRUE)[,1]
  as.numeric(quantile(z, 0.95, na.rm=TRUE))
}
current_magnitude <- setNames(vapply(current[[temperature_bio]], robust_magnitude, numeric(1)),
                              temperature_bio)
scale_actions <- data.frame()
harmonize_units <- function(x, source_label) {
  for (v in temperature_bio) {
    target <- current_magnitude[[v]]
    observed <- robust_magnitude(x[[v]])
    ratio <- observed / target
    factor <- 1
    action <- "none"
    if (is.finite(ratio) && ratio >= 0.075 && ratio <= 0.14) {
      factor <- 10; action <- "multiply_by_10"
    } else if (is.finite(ratio) && ratio >= 7.5 && ratio <= 14) {
      factor <- 0.1; action <- "divide_by_10"
    }
    if (factor != 1) x[[v]] <- x[[v]] * factor
    final_ratio <- robust_magnitude(x[[v]]) / target
    if (!is.finite(final_ratio) || final_ratio < 0.25 || final_ratio > 4) {
      stop(source_label, " ", v, " remains scale-incompatible with current climate: ratio=", final_ratio)
    }
    scale_actions <<- rbind(scale_actions, data.frame(
      source=source_label, variable=v, initial_ratio=ratio,
      conversion=action, final_ratio=final_ratio))
  }
  x
}

gcm_mean <- function(period) {
  dirs <- file.path(clim, period, c("CCSM4", "MIROC-ESM", "MPI-ESM-P"))
  if (!all(dir.exists(dirs))) stop("Missing GCM directories for ", period)
  ss <- Map(function(d, model) harmonize_units(align(load_stack(d)), paste(period, model, sep="_")),
            dirs, basename(dirs))
  out <- rast(lapply(seq_along(bio_names), function(i)
    app(rast(lapply(ss, `[[`, i)), mean, na.rm = TRUE)))
  names(out) <- bio_names
  out
}

mh <- gcm_mean("mh")
lgm <- gcm_mean("lgm")
lig <- harmonize_units(align(load_stack(file.path(clim, "lig"))), "lig")

writeRaster(current, file.path(derived, "current_bio1_19_2p5m.tif"), datatype="FLT4S", overwrite=TRUE)
writeRaster(mh, file.path(derived, "midholocene_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_2p5m.tif"), datatype="FLT4S", overwrite=TRUE)
writeRaster(lgm, file.path(derived, "lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_2p5m.tif"), datatype="FLT4S", overwrite=TRUE)
writeRaster(lig, file.path(derived, "lig_resampled_to_current_2p5m_bio1_19.tif"), datatype="FLT4S", overwrite=TRUE)
write.table(scale_actions, file.path(var_dir, "temperature_unit_harmonization.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# Record comparable ranges for every corresponding layer and fail on invalid
# values. This table is the projection-scale audit used before model fitting.
period_stacks <- list(current=current, midholocene=mh, lgm=lgm, lig=lig)
range_qc <- do.call(rbind, lapply(names(period_stacks), function(period) {
  z <- global(period_stacks[[period]], c("min", "max", "mean"), na.rm=TRUE)
  data.frame(period=period, variable=rownames(z), minimum=z$min,
             maximum=z$max, mean=z$mean, row.names=NULL)
}))
if (any(!is.finite(range_qc$minimum) | !is.finite(range_qc$maximum)))
  stop("Non-finite climate range detected; see preprocessing inputs")
write.table(range_qc, file.path(var_dir, "projection_layer_ranges_and_units.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# One record per climate raster cell, independently within every modeling set.
make_group <- function(group) {
  x <- if (group == "all") meta else if (group == "pam") meta[meta$species == "PAM", ] else meta[meta$species %in% c("PAP", "PSA"), ]
  cell <- cellFromXY(current[[1]], x[, c("longitude", "latitude")])
  x$climate_cell <- cell
  x <- x[!is.na(cell) & !duplicated(cell), ]
  data.frame(SequenceNa=x$id, PopID=x$pop, PopCode=x$pop,
             Long=x$longitude, Lat=x$latitude, clade=group, Occurrence=1L,
             species=x$species, climate_cell=x$climate_cell)
}
groups <- lapply(c("all", "pap_psa", "pam"), make_group)
occ <- do.call(rbind, groups)
write.csv(occ, file.path(occ_dir, "orchid_enm_occurrences_2p5m_cell_thinned.csv"), row.names=FALSE)
write.table(do.call(rbind, lapply(groups, function(x) data.frame(group=unique(x$clade), n=nrow(x)))),
            file.path(occ_dir, "orchid_enm_occurrence_counts.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# Evaluate all BIO1-BIO19 across the accessible current-climate background,
# then greedily retain variables in the extreme-first priority order while
# requiring every retained pair to have |Pearson r| < 0.8.
vals <- spatSample(current[[bio_names]], size=min(100000, ncell(current)), method="random",
                   na.rm=TRUE, values=TRUE, as.df=TRUE)
cm <- cor(vals, method="pearson", use="pairwise.complete.obs")
write.table(cm, file.path(var_dir, "bio1_19_pearson_correlation.tsv"), sep="\t", quote=FALSE)
kept <- character(); rejected <- data.frame()
for (v in priority) {
  if (!length(kept)) { kept <- v; next }
  z <- abs(cm[v, kept])
  if (all(z < cor_cutoff, na.rm=TRUE)) kept <- c(kept, v) else
    rejected <- rbind(rejected, data.frame(variable=v, rejected_due_to=kept[which.max(z)], abs_pearson=max(z)))
}
selection <- data.frame(variable=kept, priority_rank=match(kept, priority),
                        source="BIO1-19; extreme-first; abs Pearson < 0.8")
write.table(selection, file.path(var_dir, "selected_bio_variables_pearson_lt0p8.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(rejected, file.path(var_dir, "rejected_bio_variables_pearson_ge0p8.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

plot_correlation <- function(mat, file, device=c("pdf", "png"), title) {
  device <- match.arg(device)
  if (device == "pdf") pdf(file, width=10, height=9, onefile=FALSE) else
    png(file, width=3000, height=2700, res=300)
  op <- par(mar=c(7,7,3,2)); on.exit({par(op); dev.off()}, add=TRUE)
  n <- nrow(mat); cols <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(201)
  image(seq_len(n), seq_len(n), t(mat[n:1, , drop=FALSE]), zlim=c(-1,1),
        col=cols, axes=FALSE, xlab="", ylab="", main=title)
  axis(1, at=seq_len(n), labels=colnames(mat), las=2, cex.axis=.75)
  axis(2, at=seq_len(n), labels=rev(rownames(mat)), las=2, cex.axis=.75)
  abline(v=seq(.5,n+.5,1), h=seq(.5,n+.5,1), col=adjustcolor("grey60",.35), lwd=.4)
  box()
}
plot_correlation(cm, file.path(var_dir,"bio1_19_pearson_correlation_heatmap.pdf"),
                 "pdf", "BIO1–BIO19 Pearson correlations")
plot_correlation(cm, file.path(var_dir,"bio1_19_pearson_correlation_heatmap.png"),
                 "png", "BIO1–BIO19 Pearson correlations")
selected_cm <- cm[kept, kept, drop=FALSE]
plot_correlation(selected_cm, file.path(var_dir,"selected_bio_pearson_correlation_heatmap.pdf"),
                 "pdf", "Selected predictors: all |Pearson r| < 0.8")
plot_correlation(selected_cm, file.path(var_dir,"selected_bio_pearson_correlation_heatmap.png"),
                 "png", "Selected predictors: all |Pearson r| < 0.8")

qc <- data.frame(period=c("current","midholocene","lgm","lig"),
  source=c("WorldClim1.4","mean(CCSM4,MIROC-ESM,MPI-ESM-P)","mean(CCSM4,MIROC-ESM,MPI-ESM-P)","single WorldClim LIG"),
  resolution_arcmin=2.5, xmin=xmin(current), xmax=xmax(current), ymin=ymin(current), ymax=ymax(current),
  selected_variables=paste(kept,collapse=","))
write.table(qc, file.path(var_dir, "orchid_historical_enm_climate_qc.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
message("Prepared historical ENM; selected variables: ", paste(kept, collapse=", "))
