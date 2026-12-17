#!/usr/bin/env Rscript
# Prepare one BioGeoBEARS scenario folder for a (new) dated tree.
# Fix-phase replacement for 19_biogeobears/scripts/prepare_unconstrained_29tip_max3.R
# and the superseded scripts/103_prepare_biogeobears_unified29.py.
#
# Usage:
#   Rscript 103b_prepare_biogeobears_scenario.R \
#     --out=<NEW folder; must not exist or be empty> \
#     --scenario=<label, e.g. givnish_orc_nuclear> \
#     --mcc=<MCC chronogram in Myr, Newick or NEXUS> \
#     [--posterior=<multi-tree file in Myr, Newick or NEXUS>] [--n-posterior=100] \
#     [--drop-tips=PEQ,...]  (outgroup tips to prune before analysis) \
#     [--template=<folder with geography.data, area_order.tsv, allowed_states.tsv, graph_adjacency.tsv>] \
#     [--species=<tsv with columns tip, species>]
# All checks fail loudly. Nothing outside --out is written.
suppressPackageStartupMessages(library(ape))

parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
req <- function(k) { if (is.na(a[k]) || !nzchar(a[k])) stop("Missing required --", k); a[[k]] }
opt <- function(k, d) if (is.na(a[k]) || !nzchar(a[k])) d else a[[k]]

paper2 <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."), mustWork=TRUE)
out <- req("out"); scenario <- req("scenario"); mcc_fn <- normalizePath(req("mcc"), mustWork=TRUE)
post_fn <- opt("posterior", "")
n_post <- as.integer(opt("n-posterior", if (nzchar(post_fn)) "100" else "0"))
drop <- strsplit(opt("drop-tips", ""), ",", fixed=TRUE)[[1]]; drop <- drop[nzchar(drop)]
template <- normalizePath(opt("template",
  file.path(paper2, "19_biogeobears/unified_graph_connected/max_range_3/inputs")), mustWork=TRUE)
species_fn <- opt("species", file.path(paper2, "19_biogeobears/fix_v2_config/tip_species.tsv"))

if (dir.exists(out) && length(list.files(out, all.files=TRUE, no..=TRUE)))
  stop("Output folder exists and is not empty: ", out,
       "\nUse a fresh folder; earlier results are never reused or overwritten.")
inp <- file.path(out, "inputs"); dir.create(inp, recursive=TRUE, showWarnings=FALSE)

read_any <- function(fn) {
  first <- readLines(fn, n=1, warn=FALSE)
  if (grepl("^#NEXUS", first, ignore.case=TRUE)) read.nexus(fn) else read.tree(fn)
}
prep_tree <- function(tr, what) {
  if (length(drop)) {
    miss <- setdiff(drop, tr$tip.label)
    if (length(miss)) stop(what, ": --drop-tips not in tree: ", paste(miss, collapse=","))
    tr <- drop.tip(tr, drop)
  }
  tr$root.edge <- NULL; tr$node.label <- NULL
  if (!is.binary(tr)) stop(what, ": tree is not fully bifurcating")
  if (any(tr$edge.length <= 0)) stop(what, ": non-positive branch length(s)")
  tr
}

static <- c("geography.data", "area_order.tsv", "allowed_states.tsv", "graph_adjacency.tsv")
for (f in static) if (!file.exists(file.path(template, f))) stop("Template lacks ", f)
geo_lines <- readLines(file.path(template, "geography.data"))
geo_tips <- vapply(strsplit(trimws(geo_lines[-1]), "[[:space:]]+"), `[`, "", 1)
geo_tips <- geo_tips[nzchar(geo_tips)]
n_declared <- as.integer(strsplit(geo_lines[1], " ")[[1]][1])
if (length(geo_tips) != n_declared) stop("geography.data header declares ", n_declared,
  " tips but lists ", length(geo_tips))

mcc <- prep_tree(read_any(mcc_fn), "MCC")
extra <- setdiff(mcc$tip.label, geo_tips); missing <- setdiff(geo_tips, mcc$tip.label)
if (length(extra) || length(missing))
  stop("MCC tips do not match geography.data.\n  In tree only: ", paste(extra, collapse=","),
       "\n  In geography only: ", paste(missing, collapse=","),
       "\n  (Prune outgroups with --drop-tips; edit geography in a new template if the sampling changed.)")
root_age <- max(node.depth.edgelength(mcc))
tip_depth <- node.depth.edgelength(mcc)[seq_len(Ntip(mcc))]
if (diff(range(tip_depth)) > 1e-3 * root_age)
  stop("MCC is not ultrametric (tip-depth spread ", signif(diff(range(tip_depth)), 3), ")")
if (root_age > 50 || root_age < 0.01)
  stop("MCC root age ", root_age, " is implausible for Myr units; convert the tree to Myr first")

sp <- read.delim(species_fn, stringsAsFactors=FALSE)
if (!all(c("tip", "species") %in% names(sp))) stop(species_fn, " needs columns tip, species")
nosp <- setdiff(geo_tips, sp$tip)
if (length(nosp)) stop("No species assignment for tip(s): ", paste(nosp, collapse=","))

for (f in static) file.copy(file.path(template, f), file.path(inp, f), overwrite=FALSE)
writeLines(as.character(max(lengths(strsplit(
  read.delim(file.path(inp, "allowed_states.tsv"), stringsAsFactors=FALSE)$state_code, "+", fixed=TRUE)))),
  file.path(inp, "max_range_size.txt"))
write.table(sp[match(geo_tips, sp$tip), c("tip", "species")], file.path(inp, "tip_species.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
write.tree(mcc, file.path(inp, "mcc_myr.newick"))

if (n_post > 0) {
  if (!nzchar(post_fn)) stop("--n-posterior > 0 needs --posterior")
  post <- read_any(normalizePath(post_fn, mustWork=TRUE))
  if (!inherits(post, "multiPhylo")) stop("--posterior is not a multi-tree file")
  if (length(post) != n_post) stop("Posterior file has ", length(post), " trees; --n-posterior=", n_post,
    ". Subsample upstream so that the tree set is explicit.")
  for (i in seq_along(post)) {
    z <- prep_tree(post[[i]], sprintf("posterior %d", i))
    if (!setequal(z$tip.label, geo_tips)) stop("Posterior tree ", i, " tips differ from geography.data")
    write.tree(z, file.path(inp, sprintf("posterior_%03d_myr.newick", i)))
  }
}
writeLines(scenario, file.path(inp, "dataset_tag.txt"))
writeLines(opt("label", paste0(scenario, ", graph-connected BioGeoBEARS")), file.path(inp, "dataset_label.txt"))
md5 <- unname(tools::md5sum(file.path(inp, "mcc_myr.newick")))
manifest <- data.frame(key=c("scenario", "mcc_source", "mcc_md5_written", "posterior_source", "n_posterior",
  "n_tips", "root_age_Myr", "dropped_tips", "template", "species_file", "prepared"),
  value=c(scenario, mcc_fn, md5, ifelse(nzchar(post_fn), post_fn, "none"), n_post, Ntip(mcc),
  format(root_age, digits=8), paste(drop, collapse=","), template, species_fn, format(Sys.time())))
write.table(manifest, file.path(out, "scenario_manifest.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("Prepared ", out, ": ", Ntip(mcc), " tips, root ", format(root_age, digits=6), " Myr, ",
    n_post, " posterior trees; MCC md5 ", md5, "\n", sep="")
