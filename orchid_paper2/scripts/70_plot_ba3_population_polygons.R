#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(sf)
})

script_arg <- commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1]
script_file <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
root <- normalizePath(file.path(dirname(script_file), "..", ".."), mustWork = TRUE)
metadata_file <- file.path(root, "phalaenopsis_mac20260730", "full_170samples_popmap.csv")
mapping_file <- file.path(root, "orchid_paper2", "18_contemporary_migration", "final_18_population_classification.tsv")
outdir <- file.path(root, "orchid_paper2", "18_contemporary_migration", "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(metadata_file, stringsAsFactors = FALSE)
mapping <- read.delim(mapping_file, stringsAsFactors = FALSE, check.names = FALSE)

# One coordinate and sample count per original Paper 1 locality.
locations <- meta %>%
  mutate(species = case_when(
    grepl("^PAM", id) ~ "PAM",
    grepl("^PAP", id) ~ "PAP",
    grepl("^PSA", id) ~ "PSA",
    TRUE ~ NA_character_
  )) %>%
  group_by(pop) %>%
  summarise(
    longitude = first(longitude), latitude = first(latitude),
    species = first(species), n_metadata = n(), .groups = "drop"
  ) %>%
  left_join(mapping, by = c("pop" = "original_population"))

stopifnot(nrow(locations) == 29L, sum(locations$n_metadata) == 170L)
stopifnot(all(locations$n_metadata == locations$n_individuals))

points_sf <- st_as_sf(locations, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
points_m <- st_transform(points_sf, 3857)

# Construct one display polygon for every BA3 unit. These are classification
# envelopes, not biological ranges: convex hulls around merged locality points
# and circular envelopes around unmerged localities, each buffered by 90 km.
polygons_m <- points_m %>%
  filter(action != "remove", !is.na(primary_ba3_population), primary_ba3_population != "") %>%
  group_by(primary_ba3_population, lineage) %>%
  summarise(
    polygon_species = names(which.max(tapply(n_metadata, species, sum))),
    geometry = st_convex_hull(st_union(geometry)), .groups = "drop"
  ) %>%
  st_buffer(dist = 90000)
polygons <- st_transform(polygons_m, 4326)

# Both polygons and points use three species colors. MDA is an independent PSA
# unit, whereas the two PAP singleton localities form the LAM_DO polygon.
species_colors <- c(PAM = "#F8766D", PAP = "#00BFC4", PSA = "#718B7A")
species_shapes <- c(PAM = 21, PAP = 24, PSA = 23)

gadm_dir <- file.path(root, "orchid_paper2", "19_biogeobears", "inputs", "gadm41")
gadm_files <- file.path(gadm_dir, paste0("gadm41_", c("IDN", "AUS", "TLS", "TWN", "MYS", "PNG", "PHL", "BRN"), ".gpkg"))
land <- do.call(rbind, lapply(gadm_files, function(x) {
  layers <- st_layers(x)$name
  st_read(x, layer = layers[1], quiet = TRUE)
}))

p <- ggplot() +
  geom_sf(data = land, fill = "grey94", color = "grey45", linewidth = 0.25) +
  geom_sf(
    data = polygons,
    aes(fill = polygon_species, color = polygon_species),
    linewidth = 0.75, alpha = 0.24
  ) +
  geom_point(
    data = locations,
    aes(longitude, latitude, fill = species, shape = species),
    color = "black", size = 3.3, stroke = 0.55
  ) +
  geom_text_repel(
    data = locations,
    aes(longitude, latitude, label = pop),
    seed = 42, size = 3.2, fontface = "bold", color = "black",
    min.segment.length = 0, segment.color = "grey25", segment.linewidth = 0.35,
    box.padding = 0.45, point.padding = 0.35, force = 3,
    max.overlaps = Inf, max.time = 10
  ) +
  scale_fill_manual(values = species_colors, name = "Species") +
  scale_color_manual(values = species_colors, guide = "none") +
  scale_shape_manual(values = species_shapes, name = "Species") +
  coord_sf(xlim = c(105, 150), ylim = c(-20, 24), expand = FALSE) +
  labs(
    title = "Populations used for the combined BA3-SNP analysis",
    subtitle = "29 sampled localities form 18 analysis populations",
    x = "Longitude", y = "Latitude"
  ) +
  guides(fill = guide_legend(override.aes = list(shape = species_shapes, color = "black", size = 3.5))) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(outdir, "ba3_18_population_polygons_29_localities.pdf"), p,
       width = 11.5, height = 8.2, device = cairo_pdf)
ggsave(file.path(outdir, "ba3_18_population_polygons_29_localities.png"), p,
       width = 11.5, height = 8.2, dpi = 400, bg = "white")

write.table(
  st_drop_geometry(polygons)[, c("primary_ba3_population", "lineage", "polygon_species")],
  file.path(outdir, "ba3_18_population_polygon_inventory.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
