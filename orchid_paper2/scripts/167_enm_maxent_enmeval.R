#!/usr/bin/env Rscript
# Tuned MaxEnt (maxnet) niche models with ENMeval 2 (Kass et al. 2021), replacing the
# random-forest/MaxEnt/MaxNet ensemble of scripts 60-64 for the habitat-resistance analysis.
# Changes relative to 60-64, and why:
#   * background restricted to an accessible area (M): 500 km buffer around occurrence cells,
#     instead of the whole extent (Indochina, interior Australia), which made the model mostly
#     separate wet tropics from dry/seasonal climates (Barve et al. 2011; Merow et al. 2013);
#   * 10,000 background cells (or all cells of M if fewer) instead of 500;
#   * predictors chosen by |Pearson r| < 0.7 and VIF < 5 within M, starting from the Paper 1 set
#     (BIO5, BIO6, BIO7, BIO14, BIO18, BIO19); BIO7 = BIO5 - BIO6, so the three cannot all be kept;
#   * feature classes (L, LQ, LQH, H) x regularization multipliers (0.5-4) tuned with spatial block
#     cross-validation; the selected model has the lowest mean 10% omission rate, ties broken by
#     the highest mean validation AUC (Radosavljevic & Anderson 2014; Kass et al. 2021);
#   * mid-Holocene and LGM projected separately for CCSM4, MIROC-ESM and MPI-ESM-P, then averaged
#     (mean and SD across GCMs), instead of projecting averaged climate layers;
#   * extrapolation assessed with MESS (Elith et al. 2010) for every projection.
# Usage: Rscript scripts/167_enm_maxent_enmeval.R <group: all|pam|pap_psa> [out_dir]
suppressPackageStartupMessages({library(terra); library(ENMeval); library(maxnet); library(dismo)})
set.seed(20261215)
args <- commandArgs(trailingOnly = TRUE)
grp <- if (length(args)) args[1] else "all"
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
OUT <- if (length(args) > 1) args[2] else file.path(R, "enm_v2_maxent")
od <- file.path(OUT, grp); dir.create(od, recursive = TRUE, showWarnings = FALSE)
C <- file.path(R, "enm/climate/worldclim_2p5m")
terraOptions(memfrac = 0.6)

# ---- climate stacks (WorldClim 1.4, 2.5 arc-min; temperatures in degC x 10 in every period)
cur <- rast(file.path(C, "derived/current_bio1_19_2p5m.tif")); names(cur) <- paste0("bio", 1:19)
tmpl <- cur[[1]]
gcm_stack <- function(period, code) {   # period lgm|mh; code cc|mr|me
  dirs <- c(cc = "CCSM4", mr = "MIROC-ESM", me = "MPI-ESM-P")
  tag <- c(lgm = "lgm", mh = "mid")[period]
  s <- rast(file.path(C, period, dirs[code], paste0(code, tag, "bi", 1:19, ".tif")))
  s <- crop(s, ext(tmpl)); s <- resample(s, tmpl, method = "near"); names(s) <- paste0("bio", 1:19); s
}
lig <- rast(file.path(C, "derived/lig_resampled_to_current_2p5m_bio1_19.tif")); names(lig) <- paste0("bio", 1:19)
proj <- list(lgm_cc = gcm_stack("lgm", "cc"), lgm_mr = gcm_stack("lgm", "mr"), lgm_me = gcm_stack("lgm", "me"),
             mh_cc = gcm_stack("mh", "cc"), mh_mr = gcm_stack("mh", "mr"), mh_me = gcm_stack("mh", "me"), lig = lig)
# unit check: mean BIO1 within the region must be on the x10 scale in every period
chk <- sapply(c(list(current = cur), proj), function(s) global(s[["bio1"]], "mean", na.rm = TRUE)[[1]])
write.table(data.frame(stack = names(chk), mean_bio1_x10 = round(chk, 1)), file.path(od, "unit_check.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(all(chk > 120 & chk < 300))

# ---- occurrences (same cell-thinned project + GBIF set as scripts 77/61)
occ <- read.csv(file.path(R, "enm/occurrences/orchid_enm_project_gbif_2p5m_cell_thinned.csv"))
occ <- occ[occ$clade == grp, c("Long", "Lat")]; names(occ) <- c("x", "y")
occ <- occ[!is.na(extract(cur[["bio1"]], as.matrix(occ))[, 1]), ]

# ---- accessible area M and background
M <- buffer(vect(as.matrix(occ), crs = "EPSG:4326"), width = 500000)
M <- aggregate(M); Mr <- mask(crop(cur[["bio1"]], M), M)
cells <- which(!is.na(values(Mr)))
nb <- min(10000, length(cells))
bg <- as.data.frame(xyFromCell(Mr, sample(cells, nb))); names(bg) <- c("x", "y")

# ---- predictor selection within M
start <- c("bio5", "bio6", "bio7", "bio14", "bio18", "bio19")
extra <- c("bio1", "bio2", "bio4", "bio12", "bio13", "bio15", "bio17")
ev <- extract(cur, as.matrix(bg)); ev <- ev[complete.cases(ev), ]
keep <- character(0)
for (v in c(start, extra)) {
  if (!length(keep) || all(abs(cor(ev[, keep, drop = FALSE], ev[, v])) < 0.7)) keep <- c(keep, v)
}
vif <- function(d) sapply(names(d), function(v) 1 / (1 - summary(lm(d[[v]] ~ ., data = d[setdiff(names(d), v)]))$r.squared))
repeat { vv <- vif(as.data.frame(ev[, keep])); if (max(vv) < 5 || length(keep) <= 3) break; keep <- keep[-which.max(vv)] }
write.table(data.frame(variable = keep, vif = round(vif(as.data.frame(ev[, keep])), 2)), file.path(od, "selected_predictors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
envs <- cur[[keep]]

# ---- tuning with spatial block cross-validation
e <- ENMevaluate(occs = occ, envs = envs, bg = bg, algorithm = "maxnet", partitions = "block",
                 tune.args = list(fc = c("L", "LQ", "LQH", "H"), rm = c(0.5, 1, 1.5, 2, 3, 4)),
                 parallel = TRUE, numCores = max(1, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))),
                 quiet = TRUE)
res <- e@results
write.table(res, file.path(od, "enmeval_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ok <- res[res$ncoef > 0, ]
best <- ok[ok$or.10p.avg == min(ok$or.10p.avg, na.rm = TRUE), ]
best <- best[which.max(best$auc.val.avg), ]
write.table(best, file.path(od, "selected_model.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
mod <- e@models[[as.character(best$tune.args)]]
saveRDS(list(model = mod, predictors = keep, best = best, occ = occ, bg = bg), file.path(od, "maxnet_model.rds"))

# ---- projections (cloglog, clamped), MESS and P10 threshold
pr <- function(s) predict(s[[keep]], mod, type = "cloglog", clamp = TRUE, na.rm = TRUE)
p_cur <- pr(cur)
p10 <- quantile(extract(p_cur, as.matrix(occ))[, 1], 0.10, na.rm = TRUE)
ref <- extract(cur[[keep]], as.matrix(rbind(occ, bg))); ref <- ref[complete.cases(ref), ]
mess_of <- function(s) { m <- dismo::mess(raster::stack(s[[keep]]), as.data.frame(ref), full = FALSE); rast(m) }
writeRaster(p_cur, file.path(od, "suit_current.tif"), overwrite = TRUE)
P <- lapply(proj, pr)
for (k in names(P)) {
  writeRaster(P[[k]], file.path(od, paste0("suit_", k, ".tif")), overwrite = TRUE)
  writeRaster(mess_of(proj[[k]]), file.path(od, paste0("mess_", k, ".tif")), overwrite = TRUE)
}
for (per in c("lgm", "mh")) {
  s <- rast(P[grep(paste0("^", per, "_"), names(P))])
  writeRaster(mean(s), file.path(od, paste0("suit_", per, "_gcm_mean.tif")), overwrite = TRUE)
  writeRaster(stdev(s), file.path(od, paste0("suit_", per, "_gcm_sd.tif")), overwrite = TRUE)
}
# summary: suitable area at P10 and correlation with current over shared land cells
sm <- c(list(current = p_cur, mh = rast(file.path(od, "suit_mh_gcm_mean.tif")),
             lgm = rast(file.path(od, "suit_lgm_gcm_mean.tif")), lig = P$lig))
area <- sapply(sm, function(r) global(r >= p10, "sum", na.rm = TRUE)[[1]])
st <- rast(sm); vals <- as.data.frame(st, na.rm = TRUE)
summ <- data.frame(period = names(sm), cells_suitable_p10 = area,
                   cor_with_current_shared_cells = round(sapply(vals, function(x) cor(x, vals[[1]])), 3),
                   p10_threshold = round(p10, 4))
write.table(summ, file.path(od, "projection_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(grp, ": n occ", nrow(occ), "| bg", nb, "| predictors", paste(keep, collapse = ","), "| model", best$tune.args,
    "| AUCval", round(best$auc.val.avg, 3), "| OR10", round(best$or.10p.avg, 3), "\n"); print(summ)
