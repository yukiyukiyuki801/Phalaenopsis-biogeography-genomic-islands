#!/usr/bin/env Rscript
# Top-three ancestral ranges at every internal node and at focal nodes.
# Fix-phase replacement for 19_biogeobears/scripts/108_summarize_major_node_ranges.R.
# The basal split is found from the tree (the two root children) instead of
# assuming that ILO is sister to all other tips; species MRCAs come from the
# tip-species table; monophyly is reported for every focal set.
# Usage: Rscript 108b_summarize_major_node_ranges.R --base=<scenario folder> [--out=<folder; default base>]
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
paper2 <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."), mustWork=TRUE)
if (is.na(a["base"])) stop("--base is required")
base <- normalizePath(a[["base"]], mustWork=TRUE)
outdir <- if (is.na(a["out"])) base else a[["out"]]; dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
sel_fn <- if (file.exists(file.path(outdir, "selected_mcc_model.txt"))) file.path(outdir, "selected_mcc_model.txt") else
  file.path(base, "selected_mcc_model.txt")
model <- trimws(readLines(sel_fn, n=1))
load(file.path(base, "runs", "mcc", paste0(model, ".RData")))
tr <- read.tree(file.path(base, "inputs", "mcc_myr.newick"))
area <- read.delim(file.path(base, "inputs", "area_order.tsv"), stringsAsFactors=FALSE)
sp_fn <- if (file.exists(file.path(base, "inputs", "tip_species.tsv"))) file.path(base, "inputs", "tip_species.tsv") else
  file.path(paper2, "19_biogeobears/fix_v2_config/tip_species.tsv")
sp <- read.delim(sp_fn, stringsAsFactors=FALSE)
if (!all(tr$tip.label %in% sp$tip)) stop("Species missing for: ", paste(setdiff(tr$tip.label, sp$tip), collapse=","))
probs <- as.matrix(res$ML_marginal_prob_each_state_at_branch_top_AT_node)
if (nrow(probs) != Ntip(tr)+tr$Nnode) stop("Probability matrix does not match the MCC tree")
states <- lapply(res$inputs$states_list, function(s) if (!length(s) || all(is.na(s))) integer(0) else as.integer(s)+1L)
if (length(states) != ncol(probs)) stop("State list does not match probability matrix")
state_code <- vapply(states, function(s) if (!length(s)) "null" else paste(area$code[s], collapse="+"), "")
state_name <- vapply(states, function(s) if (!length(s)) "null range" else paste(area$region_name[s], collapse=" + "), "")

desc_idx <- function(node) {
  kids <- tr$edge[tr$edge[,1]==node, 2]
  unlist(lapply(kids, function(k) if (k <= Ntip(tr)) k else desc_idx(k)))
}
desc_tips <- function(node) tr$tip.label[desc_idx(node)]
is_mono <- function(tips) { n <- getMRCA(tr, tips); setequal(desc_tips(n), tips) }
top3 <- function(node) { z <- order(probs[node, ], decreasing=TRUE)[1:3]
  data.frame(rank=1:3, state_code=state_code[z], ancestral_range=state_name[z], probability=as.numeric(probs[node, z])) }

internal <- (Ntip(tr)+1):(Ntip(tr)+tr$Nnode)
all_rows <- do.call(rbind, lapply(internal, function(node) {
  tips <- desc_tips(node)
  cbind(data.frame(node=node, n_descendant_tips=length(tips), descendant_tips=paste(sort(tips), collapse=",")), top3(node))
}))
write.table(all_rows, file.path(outdir, "all_internal_nodes_top3_ancestral_ranges.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

root <- Ntip(tr)+1L
kids <- tr$edge[tr$edge[,1]==root, 2]
kid_tips <- lapply(kids, function(k) if (k <= Ntip(tr)) tr$tip.label[k] else desc_tips(k))
ord <- order(lengths(kid_tips)); kid_tips <- kid_tips[ord]
targets <- list(all_tips=tr$tip.label)
for (i in seq_along(kid_tips)) {
  lab <- if (length(kid_tips[[i]]) == 1L) paste0("root_child_tip_", kid_tips[[i]]) else
    sprintf("root_child_clade_%d_tips", length(kid_tips[[i]]))
  targets[[lab]] <- kid_tips[[i]]
}
species_sets <- list(PAM="PAM", PAP="PAP", PSA="PSA", PAP_PSA=c("PAP","PSA"))
for (nm in names(species_sets)) {
  tips <- intersect(sp$tip[sp$species %in% species_sets[[nm]]], tr$tip.label)
  if (length(tips) >= 2L) targets[[paste0(nm, "_MRCA")]] <- tips
  else if (length(tips) == 1L) cat("Note:", nm, "has a single tip (", tips, "); no MRCA row\n")
}
focus <- do.call(rbind, lapply(names(targets), function(label) {
  tips <- targets[[label]]; node <- if (length(tips) == 1L) match(tips, tr$tip.label) else getMRCA(tr, tips)
  cbind(data.frame(focal_node=label, node=node, n_target_tips=length(tips),
    n_descendant_tips=if (node <= Ntip(tr)) 1L else length(desc_tips(node)),
    target_is_monophyletic=if (length(tips) == 1L) TRUE else is_mono(tips)), top3(node),
    data.frame(target_tips=paste(sort(tips), collapse=",")))
}))
write.table(focus, file.path(outdir, "major_nodes_top3_ancestral_ranges.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
large <- unique(all_rows[, c("node","n_descendant_tips","descendant_tips")])
large <- large[large$n_descendant_tips >= 5 & large$node != root, ]
large <- large[order(-large$n_descendant_tips), ]
write.table(large, file.path(outdir, "major_internal_clades_reference.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("Selected model:", model, "\nRoot children:", vapply(kid_tips, function(z) paste(sort(z), collapse=","), ""), sep="\n")
print(focus[focus$rank == 1, c("focal_node","node","n_target_tips","target_is_monophyletic","state_code","probability")])
