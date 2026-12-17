#!/usr/bin/env Rscript
# Assign each of the 29 populations to (a) its modern island and (b) its LGM landmass (Pleistocene
# aggregate island complex, PAIC, sensu Heaney 1985; Esselstyn & Brown 2009; Brown et al. 2013),
# as connected land patches (4-neighbour, so diagonal pixel contacts do not join islands) of ETOPO1
# (1 arc-min; NOAA ERDDAP etopo180) at present sea level (elevation >= 0 m) and at -120 m.
# (The 2.5-arc-min WorldClim land masks merged Mindanao and Mindoro into Greater Luzon.)
# A population just off a patch edge is assigned to the nearest patch within 10 km.
# Output: 27_habitat_vs_landbridge/population_groups.tsv
suppressPackageStartupMessages(library(terra))
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
C <- file.path(R, "enm/climate/worldclim_2p5m")
el <- rast(file.path(R, "27_habitat_vs_landbridge/bathymetry/etopo1_isea.nc"))
pc <- patches(el >= 0, directions = 4, zeroAsNA = TRUE)
pl <- patches(el >= -120, directions = 4, zeroAsNA = TRUE)
co <- read.csv("/gpfs/ycga/work/coughlan/ps2327/orchid_project/phalaenopsis_mac20260730/29pop_genetic_diversity.csv")
co$pop[co$pop == "PALam"] <- "PAL"; co$pop[co$pop == "PALap"] <- "PALp"
pts <- vect(co[, c("Longitude", "Latitude")], geom = c("Longitude", "Latitude"), crs = "EPSG:4326")
near_patch <- function(p, pt) {
  v <- extract(p, pt)[, 2]
  if (!is.na(v)) return(v)
  b <- buffer(pt, 10000); w <- extract(p, b)[, 2]; w <- w[!is.na(w)]
  if (length(w)) as.numeric(names(which.max(table(w)))) else NA
}
co$island_patch <- sapply(seq_along(pts), function(i) near_patch(pc, pts[i]))
co$lgm_patch <- sapply(seq_along(pts), function(i) near_patch(pl, pts[i]))
sz <- function(p, ids) sapply(ids, function(i) if (is.na(i)) NA else global(p == i, "sum", na.rm = TRUE)[[1]])
co$island_cells <- sz(pc, co$island_patch); co$lgm_cells <- sz(pl, co$lgm_patch)
species <- c("Phal. amabilis" = "PAM", "Phal. aphrodite" = "PAP", "Phal. sanderiana" = "PSA")
out <- data.frame(pop = co$pop, species = species[co$Species], lat = co$Latitude, lon = co$Longitude,
                  island_patch = co$island_patch, island_cells = co$island_cells,
                  lgm_patch = co$lgm_patch, lgm_cells = co$lgm_cells)
write.table(out, file.path(R, "27_habitat_vs_landbridge/population_groups.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out[order(out$lgm_patch, out$island_patch), ])
# NOTE (2026-12-15): the columns `island` and `paic` were then added by hand from the standard PAIC
# scheme (Heaney 1985; Brown & Diesmos 2002; Brown et al. 2013; Voris 2000 for Sundaland/Sahul),
# because even at 1 arc-min the -120 m mask joins Greater Mindanao to Greater Luzon and Palawan to
# Borneo through channels too narrow to resolve. ETOPO patches agree with the hand assignment
# elsewhere (Mindoro, Batanes and Babuyan separate; Marinduque in Greater Luzon; Borneo+Java;
# New Guinea+Australia).
