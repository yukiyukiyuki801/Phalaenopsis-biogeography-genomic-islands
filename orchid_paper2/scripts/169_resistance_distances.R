#!/usr/bin/env Rscript
# Resistance surfaces and pairwise resistance (commute-time) distances among the 29 populations,
# for the habitat-vs-land-bridge test. Design follows Giarla et al. (2018, J Biogeogr), Ortego et
# al. (2015, J Biogeogr), Noguerales et al. (2017, Ecol Evol) and Papadopoulou & Knowles (2015,
# Mol Ecol): circuit-theory distances (McRae 2006) on uniform, paleo-coastline and ENM-suitability
# surfaces, each hindcast GCM kept separate as well as their mean.
# Commute distance in gdistance equals Circuitscape resistance distance up to a constant (McRae 2006;
# van Etten 2017), so model ranking is unaffected.
# Grid: 10 arc-min (ETOPO1 and the 2.5-arc-min suitability rasters aggregated), 8-neighbour graph.
# Surfaces (resistance; all cells passable, so islands are never disconnected):
#   ibd                    uniform 1 (land and sea)
#   coast_present          land 1, sea R_sea          (land = ETOPO >= 0 m)
#   coast_lgm              land 1, sea R_sea          (land = ETOPO >= -120 m)
#   suit_<period>          land f(suitability), sea R_sea; present coastline for current/MH/LIG,
#                          -120 m coastline for LGM (cc, mr, me and the GCM mean)
# f(): linear 1 + 99(1 - s), or the negative-exponential transform of Keeley et al. (2016,
# Landscape Ecol) R = 100 - 99(1 - exp(-c s))/(1 - exp(-c)), c = 4 and 8 (s rescaled to 0-1 by its
# maximum on land). R_sea in {10, 100, 1000} as a sensitivity parameter.
# Usage: Rscript 169_resistance_distances.R <enm group: all|pam|pap_psa>
suppressPackageStartupMessages({library(terra); library(gdistance); library(raster); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE); grp <- if (length(args)) args[1] else "all"
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
O <- file.path(R, "27_habitat_vs_landbridge/resistance", grp); dir.create(O, recursive = TRUE, showWarnings = FALSE)
E <- file.path(R, "enm_v2_maxent", grp)

el <- rast(file.path(R, "27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc"))
g <- aggregate(el, fact = 10, fun = "median")                    # 10' grid
land0 <- g >= 0; land120 <- g >= -120
suit <- function(f) { s <- rast(file.path(E, f)); s <- resample(aggregate(s, 4, mean, na.rm = TRUE), g, "bilinear"); s }
S <- list(current = suit("suit_current.tif"), mh = suit("suit_mh_gcm_mean.tif"), lig = suit("suit_lig.tif"),
          lgm = suit("suit_lgm_gcm_mean.tif"), lgm_cc = suit("suit_lgm_cc.tif"),
          lgm_mr = suit("suit_lgm_mr.tif"), lgm_me = suit("suit_lgm_me.tif"))
coastline_of <- function(k) if (grepl("^lgm", k)) land120 else land0

pops <- read.delim(file.path(R, "27_habitat_vs_landbridge/population_groups.tsv"))
xy <- as.matrix(pops[, c("lon", "lat")])
# snap populations to the nearest present-land cell of the 10' grid
lc <- which(values(land0) == 1); lxy <- xyFromCell(g, lc)
snap <- t(apply(xy, 1, function(p) lxy[which.min((lxy[, 1] - p[1])^2 + (lxy[, 2] - p[2])^2), ]))
rownames(snap) <- pops$pop
write.table(data.frame(pop = pops$pop, lon = xy[, 1], lat = xy[, 2], snap_lon = snap[, 1], snap_lat = snap[, 2]),
            file.path(O, "snapped_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tf <- list(lin = function(s) 1 + 99 * (1 - s),
           exp4 = function(s) 100 - 99 * (1 - exp(-4 * s)) / (1 - exp(-4)),
           exp8 = function(s) 100 - 99 * (1 - exp(-8 * s)) / (1 - exp(-8)))
# Effective resistance (Circuitscape pairwise mode) from the gdistance conductance graph:
# Laplacian L = D - A, grounded at the first population's cell, one sparse Cholesky factorization,
# solved for all population cells; R_ij = G_ii + G_jj - 2 G_ij with G = L_g^-1 (R_ig = G_ii).
# gdistance::commuteDistance gives the same quantity times 2 x total conductance but was too slow
# on this grid (> 50 min per surface).
pc <- cellFromXY(g, snap)
cdist <- function(res) {
  tr <- transition(raster(1 / res), transitionFunction = mean, directions = 8)
  tr <- geoCorrection(tr, type = "r", scl = TRUE)
  A <- transitionMatrix(tr); A <- as(A, "generalMatrix")
  L <- Diagonal(x = rowSums(A)) - A
  u <- unique(pc); gnd <- u[1]
  keep <- setdiff(which(rowSums(A) > 0), gnd)              # drop isolated (NA edge) cells and the ground
  Lg <- forceSymmetric(L[keep, keep]); ch <- Cholesky(Lg, LDL = FALSE)
  idx <- match(u[-1], keep)
  E <- sparseMatrix(i = idx, j = seq_along(idx), x = 1, dims = c(length(keep), length(idx)))
  X <- as.matrix(solve(ch, E))[idx, , drop = FALSE]          # G restricted to population cells
  G <- matrix(0, length(u), length(u)); G[-1, -1] <- X
  Ru <- outer(diag(G), diag(G), "+") - 2 * G
  Ru[match(pc, u), match(pc, u)]
}
out <- list(); info <- NULL
add <- function(name, res, surface, transform, rsea) {
  d <- cdist(res); dimnames(d) <- list(pops$pop, pops$pop)
  write.table(d, file.path(O, paste0(name, ".tsv")), sep = "\t", quote = FALSE)
  info <<- rbind(info, data.frame(model = name, surface = surface, transform = transform, r_sea = rsea))
  cat(name, "\n")
}
add("ibd", g * 0 + 1, "ibd", NA, NA)
for (rs in c(10, 100, 1000)) {
  add(paste0("coast_present_sea", rs), ifel(land0, 1, rs), "coast_present", NA, rs)
  add(paste0("coast_lgm_sea", rs), ifel(land120, 1, rs), "coast_lgm", NA, rs)
  for (k in names(S)) {
    lm <- coastline_of(k); s <- S[[k]]
    s <- ifel(lm & is.na(s), 0, s)                               # land without a prediction = unsuitable
    mx <- global(mask(s, lm, maskvalues = 0), "max", na.rm = TRUE)[[1]]; s <- s / mx
    for (t in names(tf)) add(paste0("suit_", k, "_", t, "_sea", rs), ifel(lm, tf[[t]](s), rs), paste0("suit_", k), t, rs)
  }
}
write.table(info, file.path(O, "models.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
