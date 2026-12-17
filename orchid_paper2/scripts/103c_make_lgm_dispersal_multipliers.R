#!/usr/bin/env Rscript
# Add LGM-connectivity manual dispersal-multiplier matrices to a scenario folder prepared by 103b.
# New in the 2026-12-16 new-tree rerun (29_newtree_reruns/biogeobears). Nothing outside
# <base>/inputs is written and existing files are never overwritten.
#
# Area-pair connectivity is derived from 27_habitat_vs_landbridge/population_groups.tsv
# (column `paic`: Pleistocene Aggregate Island Complex / LGM landmass at -120 m, hand-assigned after
# Heaney 1985, Brown & Diesmos 2002, Brown et al. 2013, Voris 2000; see scripts/168_*.R) and the
# scenario's geography.data (which area each population occupies). Two areas are "LGM-connected"
# when at least one population of each lies on the same PAIC.
#
# Matrices written (single time bin, BioGeoBEARS text format, no hard zeros):
#  lgm3_dispersal_multipliers.txt  (primary; three levels, after the "Land-Bridge" model of
#      Reilly et al. 2022 Syst Biol 71:221-241: highest between land-bridged regions, intermediate
#      between adjacent regions that were not connected, lowest otherwise; levels 1 / 0.5 / 0.1 are
#      the BioGeoBEARS PhyloWiki "easy / medium / hard" example values)
#        1.0 = same LGM landmass; 0.5 = adjacent in graph_adjacency.tsv but separated by sea at the LGM;
#        0.1 = not adjacent and not LGM-connected
#  lgm2_dispersal_multipliers.txt  (sensitivity; two levels: 1.0 = same LGM landmass, 0.5 = otherwise)
#  adj_dispersal_multipliers.txt   (control added 2026-12-16 after the first fits: adjacency only,
#      1.0 = adjacent in graph_adjacency.tsv, 0.1 = otherwise; no LGM information. If ADJ +w fits
#      as well as LGM3 +w, the LGM3 gain comes from stepping-stone adjacency, not land bridges.)
# In 104c the matrix is raised to the free exponent w (BioGeoBEARS "+w"); w = 0 recovers the
# model without multipliers, so each +w model nests its base model.
#
# Usage: Rscript 103c_make_lgm_dispersal_multipliers.R --base=<scenario folder>
#          [--groups=27_habitat_vs_landbridge/population_groups.tsv] [--mid=0.5] [--low=0.1]
suppressPackageStartupMessages(library(BioGeoBEARS))
parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
opt <- function(k, d) if (is.na(a[k]) || !nzchar(a[k])) d else a[[k]]
paper2 <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."), mustWork=TRUE)
if (is.na(a["base"])) stop("--base is required")
inp <- file.path(normalizePath(a[["base"]], mustWork=TRUE), "inputs")
groups_fn <- opt("groups", file.path(paper2, "27_habitat_vs_landbridge/population_groups.tsv"))
mid <- as.numeric(opt("mid", "0.5")); low <- as.numeric(opt("low", "0.1"))
if (!(low > 0 && low < mid && mid < 1)) stop("Need 0 < low < mid < 1 (no hard zeros)")

outs <- file.path(inp, c("lgm3_dispersal_multipliers.txt", "lgm2_dispersal_multipliers.txt",
                         "lgm_area_connectivity.tsv", "lgm_population_area_paic.tsv",
                         "adj_dispersal_multipliers.txt", "adj_area_connectivity.tsv"))
# Files that already exist are kept untouched (never overwritten); only missing ones are written.
exists_already <- file.exists(outs)
if (any(exists_already)) cat("Keeping existing (not rewritten):", basename(outs[exists_already]), "\n")
write.table <- function(x, file, ...) if (!file.exists(file)) utils::write.table(x, file, ...)

area <- read.delim(file.path(inp, "area_order.tsv"), stringsAsFactors=FALSE)
adj <- as.matrix(read.delim(file.path(inp, "graph_adjacency.tsv"), row.names=1, check.names=FALSE))
if (!identical(rownames(adj), area$code) || !identical(colnames(adj), area$code))
  stop("graph_adjacency.tsv rows/columns are not in area_order.tsv order")
if (!isSymmetric(unname(adj))) stop("graph_adjacency.tsv is not symmetric")
geo <- getranges_from_LagrangePHYLIP(lgdata_fn=file.path(inp, "geography.data"))@df
if (!identical(names(geo), area$code)) stop("geography.data areas differ from area_order.tsv")
grp <- read.delim(groups_fn, stringsAsFactors=FALSE)
miss <- setdiff(rownames(geo), grp$pop)
if (length(miss)) stop("No PAIC assignment for: ", paste(miss, collapse=","))

pop_area <- data.frame(pop=rownames(geo), area_code=vapply(rownames(geo), function(t) {
  w <- which(as.integer(geo[t, ]) == 1L); if (length(w) != 1L) stop("Tip ", t, " not in exactly one area")
  area$code[w] }, ""), stringsAsFactors=FALSE)
pop_area <- merge(pop_area, grp[, c("pop", "island", "paic", "lgm_patch")], by="pop")
pop_area$area_name <- area$region_name[match(pop_area$area_code, area$code)]
pop_area <- pop_area[order(pop_area$area_code, pop_area$pop), ]
write.table(pop_area, outs[4], sep="\t", quote=FALSE, row.names=FALSE)

n <- nrow(area); codes <- area$code
paics <- lapply(codes, function(cd) unique(pop_area$paic[pop_area$area_code == cd]))
conn <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) length(intersect(paics[[i]], paics[[j]])) > 0))
dimnames(conn) <- list(codes, codes)
m3 <- ifelse(conn, 1, ifelse(adj == 1, mid, low)); diag(m3) <- 1
m2 <- ifelse(conn, 1, mid); diag(m2) <- 1
dimnames(m3) <- dimnames(m2) <- list(codes, codes)
madj <- ifelse(adj == 1, 1, low); diag(madj) <- 1; dimnames(madj) <- list(codes, codes)
write_dm <- function(m, fn) {
  if (file.exists(fn)) { stopifnot(isTRUE(all.equal(unname(as.matrix(read.table(fn, header=TRUE, nrows=n))), unname(m)))); return(invisible()) }
  con <- file(fn, "w")
  writeLines(paste(codes, collapse="\t"), con)
  for (i in seq_len(n)) writeLines(paste(format(m[i, ], trim=TRUE), collapse="\t"), con)
  writeLines(c("", "END"), con); close(con)
}
write_dm(m3, outs[1]); write_dm(m2, outs[2]); write_dm(madj, outs[5])
pairs <- which(upper.tri(conn), arr.ind=TRUE)
tab <- data.frame(area1=codes[pairs[, 1]], area2=codes[pairs[, 2]],
  area1_paics=vapply(paics[pairs[, 1]], paste, "", collapse=","),
  area2_paics=vapply(paics[pairs[, 2]], paste, "", collapse=","),
  graph_adjacent=adj[pairs] == 1, lgm_connected=conn[pairs], lgm3_multiplier=m3[pairs], lgm2_multiplier=m2[pairs])
write.table(tab, outs[3], sep="\t", quote=FALSE, row.names=FALSE)
tab$adj_multiplier <- madj[pairs]
write.table(tab, outs[6], sep="\t", quote=FALSE, row.names=FALSE)
cat("LGM-connected area pairs:", paste(tab$area1[tab$lgm_connected], tab$area2[tab$lgm_connected], sep="-"), "\n")
cat("Adjacent but sea-separated pairs:", sum(tab$graph_adjacent & !tab$lgm_connected),
    "; non-adjacent pairs:", sum(!tab$graph_adjacent & !tab$lgm_connected), "\n")
print(m3)
