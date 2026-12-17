#!/usr/bin/env Rscript
# Biogeographic stochastic mapping (BSM) under the MCC-selected model of a scenario.
# Fix-phase replacement for 107_run_bsm_unified29.R. Changes:
#  * an existing bsm_100 result is reused only if its recorded model, tree md5,
#    seed and map number match the current run; otherwise the script stops
#    (the old script silently reloaded any bsm_100_complete.RData);
#  * per-map event counts use BioGeoBEARS' actual labels ("founder (j)",
#    "subset (s)", ...); the old labels made the j and s columns zero;
#  * per-map means are checked against the canonical summary_counts_BSMs.
# Usage: Rscript 107b_run_bsm_scenario.R --base=<scenario folder> [--n-maps=100] [--seed=20260807]
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
opt <- function(k, d) if (is.na(a[k])) d else a[[k]]
if (is.na(a["base"])) stop("--base is required")
base <- normalizePath(a[["base"]], mustWork=TRUE)
n_maps <- as.integer(opt("n-maps", "100")); seed <- as.integer(opt("seed", "20260807"))
out <- file.path(base, sprintf("bsm_%d", n_maps)); dir.create(out, recursive=TRUE, showWarnings=FALSE)
model <- trimws(readLines(file.path(base, "selected_mcc_model.txt"), n=1))
load(file.path(base, "runs", "mcc", paste0(model, ".RData")))
tree_md5 <- unname(tools::md5sum(file.path(base, "inputs", "mcc_myr.newick")))
if (!exists("fit_info") || !identical(fit_info$tree_md5, tree_md5) || !identical(fit_info$model, model))
  stop("Selected MCC fit lacks provenance or was fitted to a different tree/model; refit with 104b")
tipranges <- getranges_from_LagrangePHYLIP(lgdata_fn=file.path(base, "inputs", "geography.data"))
areanames <- names(tipranges@df)
want <- list(model=model, tree_md5=tree_md5, seed=seed, n_maps=n_maps)

complete_fn <- file.path(out, "bsm_complete_with_provenance.RData")
stale <- setdiff(list.files(out), character(0))
if (file.exists(complete_fn)) {
  load(complete_fn)  # bsm, bsm_info
  if (!identical(bsm_info[names(want)], want))
    stop("Existing BSM in ", out, " was made for ", paste(names(bsm_info), unlist(bsm_info), sep="=", collapse=", "),
         "; current run needs ", paste(names(want), unlist(want), sep="=", collapse=", "), ". Use a fresh folder.")
  cat("Reusing BSM with matching model, tree md5, seed and map count\n")
} else {
  if (length(stale)) stop("BSM folder ", out, " already contains files without verified provenance: ",
                          paste(head(stale, 5), collapse=", "), ". Use a fresh scenario folder.")
  inputs <- get_inputs_for_stochastic_mapping(res=res)
  save(inputs, file=file.path(out, "stochastic_mapping_inputs.RData"))
  set.seed(seed)
  bsm <- runBSM(res, stochastic_mapping_inputs_list=inputs, maxnum_maps_to_try=2L*n_maps,
    nummaps_goal=n_maps, maxtries_per_branch=40000, save_after_every_try=TRUE,
    savedir=out, seedval=seed, wait_before_save=0.01, master_nodenum_toPrint=0)
  if (length(bsm$RES_clado_events_tables) != n_maps)
    stop("runBSM returned ", length(bsm$RES_clado_events_tables), " maps, not ", n_maps)
  bsm_info <- c(want, list(created=format(Sys.time())))
  save(bsm, bsm_info, file=complete_fn)
}

src <- simulate_source_areas_ana_clado(res, bsm$RES_clado_events_tables, bsm$RES_ana_events_tables, areanames)
clado <- src$clado_events_tables; ana <- src$ana_events_tables
counts <- count_ana_clado_events(clado, ana, areanames, areanames)
save(counts, src, file=file.path(out, "bsm_event_counts.RData"))
for (nm in names(counts)) {
  obj <- counts[[nm]]
  if (length(dim(obj))==2L && length(obj)>0L)
    write.table(obj, file.path(out, paste0(nm, ".tsv")), sep="\t", quote=FALSE, col.names=NA)
}

# Per-map counts with BioGeoBEARS' own event labels.
clado_levels <- c(j="founder (j)", y="sympatry (y)", s="subset (s)", v="vicariance (v)")
ana_levels <- c(a="a", d="d", e="e")
permap <- do.call(rbind, lapply(seq_along(clado), function(i) {
  ct <- clado[[i]]; at <- ana[[i]]
  cv <- if (is.data.frame(ct) && "clado_event_type" %in% names(ct)) ct$clado_event_type else character(0)
  av <- if (is.data.frame(at) && "event_type" %in% names(at)) at$event_type else character(0)
  cv <- cv[nzchar(cv)]   # tip rows carry an empty label
  unknown <- setdiff(unique(cv), clado_levels)
  if (length(unknown)) stop("Unrecognized cladogenetic event label(s): ", paste(unknown, collapse=", "))
  unknown <- setdiff(unique(av[!is.na(av) & nzchar(av)]), ana_levels)
  if (length(unknown)) stop("Unrecognized anagenetic event label(s): ", paste(unknown, collapse=", "))
  data.frame(map=i, t(sapply(clado_levels, function(l) sum(cv==l))), t(sapply(ana_levels, function(l) sum(av==l, na.rm=TRUE))))
}))
write.table(permap, file.path(out, "event_counts_per_map.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

labels <- c(j="Founder-event/jump dispersal", a="Range-switching dispersal", d="Range-expansion dispersal",
  e="Local extinction/range contraction", v="Vicariance", y="Narrow sympatry", s="Subset sympatry")
cols <- names(labels)
canon <- counts$summary_counts_BSMs
canon_col <- c(j="founder", a="a", d="d", e="e", v="vicariance", y="sympatry", s="subset")
summary <- data.frame(event_code=cols, event_type=unname(labels),
  mean_count=as.numeric(canon["means", canon_col[cols]]),
  sd_count=as.numeric(canon["stdevs", canon_col[cols]]), stringsAsFactors=FALSE)
check <- data.frame(event_code=cols, canonical_mean=summary$mean_count, per_map_mean=colMeans(permap[, cols]))
check$agree <- abs(check$canonical_mean - check$per_map_mean) < 1e-9
write.table(check, file.path(out, "per_map_vs_canonical_check.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
if (!all(check$agree)) stop("Per-map event means disagree with BioGeoBEARS summary_counts_BSMs; see per_map_vs_canonical_check.tsv")
summary$percent_all_events <- 100*summary$mean_count/sum(summary$mean_count)
summary$event_class <- ifelse(summary$event_code %in% c("a","d","e"), "anagenetic", "cladogenetic")
summary$percent_within_class <- ave(summary$mean_count, summary$event_class, FUN=function(z) 100*z/sum(z))
write.table(summary, file.path(out, "bsm_event_mean_sd_and_ratios.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
writeLines(c(paste("Selected MCC model:", model), paste("MCC tree md5:", tree_md5),
  paste("BSM replicates:", n_maps), paste("Seed:", seed),
  "Per-map counts verified against canonical summary_counts_BSMs"), file.path(out, "README.txt"))
print(summary[, c("event_code","mean_count","percent_all_events")])
