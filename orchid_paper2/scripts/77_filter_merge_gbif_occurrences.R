#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(jsonlite)
  library(terra)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else "/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2"
raw_dir <- file.path(root, "enm", "occurrences", "gbif_raw")
out_dir <- file.path(root, "enm", "occurrences", "gbif_filtered")
plot_dir <- file.path(root, "enm", "plots", "occurrence_qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

taxa <- data.frame(
  group = c("pam", "pap_psa"),
  species = c("Phalaenopsis amabilis", "Phalaenopsis aphrodite"),
  taxon_key = c(5311007L, 5311033L),
  stringsAsFactors = FALSE
)

flatten_results <- function(path, taxon) {
  z <- fromJSON(path, flatten = TRUE)
  x <- z$results
  wanted <- c("key", "scientificName", "acceptedScientificName", "taxonKey",
              "decimalLongitude", "decimalLatitude", "coordinateUncertaintyInMeters",
              "countryCode", "stateProvince", "locality", "year", "basisOfRecord",
              "occurrenceStatus", "establishmentMeans", "degreeOfEstablishment",
              "datasetKey", "institutionCode", "collectionCode", "recordedBy", "issues")
  for (v in setdiff(wanted, names(x))) x[[v]] <- NA
  x <- x[, wanted]
  x$issues <- vapply(x$issues, function(y) paste(y, collapse = ";"), character(1))
  x$group <- taxon$group
  x$target_species <- taxon$species
  x$target_taxon_key <- taxon$taxon_key
  x
}

raw <- do.call(rbind, lapply(seq_len(nrow(taxa)), function(i) {
  flatten_results(file.path(raw_dir, paste0(taxa$group[i], "_gbif.json")), taxa[i, ])
}))

bad_issues <- c("ZERO_COORDINATE", "COORDINATE_OUT_OF_RANGE", "COORDINATE_INVALID",
                "COUNTRY_COORDINATE_MISMATCH", "PRESUMED_NEGATED_LONGITUDE",
                "PRESUMED_NEGATED_LATITUDE")
bad_basis <- c("LIVING_SPECIMEN", "MACHINE_OBSERVATION")
non_native <- c("INTRODUCED", "INVASIVE", "MANAGED", "CULTIVATED")

raw$filter_reason <- "kept"
flag <- function(test, reason) {
  idx <- raw$filter_reason == "kept" & !is.na(test) & test
  raw$filter_reason[idx] <<- reason
}
flag(!is.finite(raw$decimalLongitude) | !is.finite(raw$decimalLatitude), "missing_or_invalid_coordinate")
flag(raw$decimalLongitude == 0 | raw$decimalLatitude == 0, "zero_coordinate")
flag(raw$occurrenceStatus %in% c("ABSENT", "DOUBTFUL"), "not_present")
flag(raw$basisOfRecord %in% bad_basis, "living_or_machine_record")
flag(toupper(raw$establishmentMeans) %in% non_native |
       toupper(raw$degreeOfEstablishment) %in% non_native, "introduced_or_cultivated")
flag(is.finite(raw$coordinateUncertaintyInMeters) & raw$coordinateUncertaintyInMeters > 10000,
     "coordinate_uncertainty_gt_10km")
issue_bad <- vapply(strsplit(raw$issues, ";", fixed = TRUE), function(z) any(z %in% bad_issues), logical(1))
flag(issue_bad, "critical_gbif_coordinate_issue")

# Conservative native-range masks minimize contamination from horticultural records.
native_country <- (raw$group == "pam" & raw$countryCode %in% c("ID", "MY", "PG", "AU")) |
                  (raw$group == "pam" & raw$countryCode == "PH" &
                     raw$decimalLongitude >= 117 & raw$decimalLongitude <= 120.5 &
                     raw$decimalLatitude >= 5 & raw$decimalLatitude <= 12) |
                  (raw$group == "pap_psa" & raw$countryCode %in% c("PH", "TW"))
flag(!native_country, "outside_conservative_native_countries")

# Remove obvious coordinate duplicates within species before climate-cell thinning.
coord_key <- paste(raw$group, round(raw$decimalLongitude, 5), round(raw$decimalLatitude, 5), sep = "|")
flag(duplicated(coord_key), "duplicate_coordinate")

gbif_kept <- raw[raw$filter_reason == "kept", ]

climate_file <- file.path(root, "enm", "climate", "worldclim_2p5m", "derived",
                          "current_bio1_19_2p5m.tif")
clim <- rast(climate_file)[[1]]
gbif_kept$climate_cell <- cellFromXY(clim, gbif_kept[, c("decimalLongitude", "decimalLatitude")])
gbif_kept <- gbif_kept[!is.na(gbif_kept$climate_cell), ]

project_file <- file.path(dirname(root), "phalaenopsis_mac20260730", "full_170samples_popmap.csv")
project <- read.csv(project_file, stringsAsFactors = FALSE, check.names = FALSE)
id_col <- which(tolower(sub("^.*id$", "id", names(project))) == "id")[1]
if (is.na(id_col)) stop("Could not identify sample ID column in ", project_file)
names(project)[id_col] <- "id"
project$species_code <- substr(project$id, 1, 3)
project$group <- ifelse(project$species_code == "PAM", "pam", "pap_psa")
project$target_species <- ifelse(project$species_code == "PAM",
                                 "Phalaenopsis amabilis", "Phalaenopsis aphrodite")
project <- project[project$species_code %in% c("PAM", "PAP", "PSA") &
                     is.finite(project$longitude) & is.finite(project$latitude), ]
project$climate_cell <- cellFromXY(clim, project[, c("longitude", "latitude")])
project <- project[!duplicated(paste(project$group, project$climate_cell)), ]

# Project sites take precedence when GBIF and project records occupy the same cell.
occupied <- paste(project$group, project$climate_cell)
gbif_kept$overlaps_project_cell <- paste(gbif_kept$group, gbif_kept$climate_cell) %in% occupied
gbif_thinned <- gbif_kept[!gbif_kept$overlaps_project_cell, ]
gbif_thinned <- gbif_thinned[!duplicated(paste(gbif_thinned$group, gbif_thinned$climate_cell)), ]

project_out <- data.frame(
  occurrence_id = project$id, source = "project", gbif_key = NA,
  species = project$target_species, group = project$group,
  longitude = project$longitude, latitude = project$latitude,
  climate_cell = project$climate_cell, basisOfRecord = "GENOMIC_SAMPLE",
  countryCode = NA, coordinateUncertaintyInMeters = NA, stringsAsFactors = FALSE
)
gbif_out <- data.frame(
  occurrence_id = paste0("GBIF_", gbif_thinned$key), source = "GBIF", gbif_key = gbif_thinned$key,
  species = gbif_thinned$target_species, group = gbif_thinned$group,
  longitude = gbif_thinned$decimalLongitude, latitude = gbif_thinned$decimalLatitude,
  climate_cell = gbif_thinned$climate_cell, basisOfRecord = gbif_thinned$basisOfRecord,
  countryCode = gbif_thinned$countryCode,
  coordinateUncertaintyInMeters = gbif_thinned$coordinateUncertaintyInMeters,
  stringsAsFactors = FALSE
)
combined <- rbind(project_out, gbif_out)

write.csv(raw, file.path(out_dir, "gbif_all_records_with_filter_reasons.csv"), row.names = FALSE)
write.csv(gbif_kept, file.path(out_dir, "gbif_quality_filtered_before_cell_thinning.csv"), row.names = FALSE)
write.csv(gbif_thinned, file.path(out_dir, "gbif_quality_filtered_2p5m_cell_thinned.csv"), row.names = FALSE)
write.csv(combined, file.path(out_dir, "project_plus_gbif_2p5m_cell_thinned.csv"), row.names = FALSE)

# sdm input: retain species-side groups and add a duplicated union for the
# all-complex model. Background rows are generated later by the model script.
sdm_side <- data.frame(
  SequenceNa = combined$occurrence_id, PopID = combined$occurrence_id,
  PopCode = combined$source, Long = combined$longitude, Lat = combined$latitude,
  clade = combined$group, Occurrence = 1L, species = combined$species,
  climate_cell = combined$climate_cell, stringsAsFactors = FALSE
)
sdm_all <- sdm_side
sdm_all$clade <- "all"
sdm_input <- rbind(sdm_all, sdm_side)
write.csv(sdm_input,
          file.path(dirname(raw_dir), "orchid_enm_project_gbif_2p5m_cell_thinned.csv"),
          row.names = FALSE)

summary_filter <- as.data.frame(table(raw$group, raw$filter_reason), stringsAsFactors = FALSE)
names(summary_filter) <- c("group", "filter_reason", "n")
write.table(summary_filter, file.path(out_dir, "gbif_filter_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
summary_final <- as.data.frame(table(combined$group, combined$source), stringsAsFactors = FALSE)
names(summary_final) <- c("group", "source", "n")
write.table(summary_final, file.path(out_dir, "combined_occurrence_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

world <- map_data("world")
world <- world[world$long >= 90 & world$long <= 160 & world$lat >= -30 & world$lat <= 35, ]
world$polygon_id <- world$group
world$group <- NULL
world <- do.call(rbind, lapply(c("pam", "pap_psa"), function(g) {
  z <- world
  z$model_group <- g
  z
}))
raw_plot <- raw[is.finite(raw$decimalLongitude) & is.finite(raw$decimalLatitude), ]
raw_plot$source <- "GBIF raw"
raw_plot$model_group <- raw_plot$group
names(raw_plot)[names(raw_plot) == "decimalLongitude"] <- "longitude"
names(raw_plot)[names(raw_plot) == "decimalLatitude"] <- "latitude"
final_plot <- combined
final_plot$source <- ifelse(final_plot$source == "project", "Our sites", "GBIF retained")
final_plot$model_group <- final_plot$group
project_out$model_group <- project_out$group

map_theme <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), strip.background = element_rect(fill = "grey92"),
        legend.position = "bottom")

p_raw <- ggplot() +
  geom_polygon(data = world, aes(long, lat, group = polygon_id), fill = "grey92", color = "grey65", linewidth = 0.2) +
  geom_point(data = raw_plot, aes(longitude, latitude), color = "#D55E00", alpha = 0.65, size = 1.7) +
  geom_point(data = project_out, aes(longitude, latitude), color = "#0072B2", shape = 21,
             fill = "white", stroke = 0.8, size = 2.3) +
  facet_wrap(~model_group) + coord_quickmap(xlim = c(95, 155), ylim = c(-25, 30), expand = FALSE) +
  labs(title = "Raw GBIF records and project sampling localities",
       subtitle = "Orange: raw GBIF; blue outlined: project sites", x = "Longitude", y = "Latitude") + map_theme

p_final <- ggplot() +
  geom_polygon(data = world, aes(long, lat, group = polygon_id), fill = "grey92", color = "grey65", linewidth = 0.2) +
  geom_point(data = final_plot, aes(longitude, latitude, color = source, shape = source),
             alpha = 0.85, size = 2.2) +
  facet_wrap(~model_group) + coord_quickmap(xlim = c(95, 155), ylim = c(-25, 30), expand = FALSE) +
  scale_color_manual(values = c("GBIF retained" = "#D55E00", "Our sites" = "#0072B2")) +
  scale_shape_manual(values = c("GBIF retained" = 16, "Our sites" = 17)) +
  labs(title = "Quality-filtered, 2.5′-cell-thinned ENM occurrences",
       subtitle = "Project sites take precedence over GBIF records in the same climate cell",
       x = "Longitude", y = "Latitude", color = NULL, shape = NULL) + map_theme

for (ext in c("pdf", "png")) {
  ggsave(file.path(plot_dir, paste0("gbif_raw_vs_project_sites.", ext)), p_raw,
         width = 11, height = 6.5, dpi = 300)
  ggsave(file.path(plot_dir, paste0("gbif_filtered_plus_project_sites.", ext)), p_final,
         width = 11, height = 6.5, dpi = 300)
}

message("Wrote filtered and merged GBIF occurrence products under: ", out_dir)
