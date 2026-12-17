#!/usr/bin/env Rscript
# Fit BioGeoBEARS models for one tree of a scenario prepared by 103b (+ 103c).
# 2026-12-16 copy of 104b for the new-tree rerun (29_newtree_reruns/biogeobears). The six
# standard models are defined exactly as in 104b. Added: each model "+w" with an LGM-connectivity
# manual dispersal-multiplier matrix (suffix _LGM3W = three-level matrix, primary;
# _LGM2W = two-level matrix, sensitivity; _ADJW = adjacency-only control matrix, added after the
# first fits; matrices written by 103c). w (exponent on the
# multipliers; modifies d, j and a) is free in [0, 3] (w = 0 is the base model). +w fits start
# from the ML estimates of the matching base fit (w init 1) and are refitted from default and
# w = 0.1 starts if the result is worse than the base model (nested, so this flags a local
# optimum); the best of the attempts is kept and all attempts are logged.
# 104b notes: differences: explicit --base, no silent max_range default,
# explicit graph-connected state list required, and every output records the
# md5 of the tree it was fitted to. Existing fits are reused only if their
# recorded tree md5 and model match; otherwise the script stops.
#
# Usage: Rscript 104b_run_biogeobears_scenario.R --base=<scenario folder> --tree-id=mcc|<n> \
#          [--models=DEC,DECJ,DIVALIKE,DIVALIKEJ,BAYAREALIKE,BAYAREALIKEJ]
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
if (is.na(a["base"]) || is.na(a["tree-id"])) stop("usage: --base=<folder> --tree-id=mcc|<n> [--models=...]")
base <- normalizePath(a[["base"]], mustWork=TRUE); tree_id <- a[["tree-id"]]
base_models <- c("DEC", "DECJ", "DIVALIKE", "DIVALIKEJ", "BAYAREALIKE", "BAYAREALIKEJ")
all_models <- c(base_models, paste0(base_models, "_LGM3W"), paste0(base_models, "_LGM2W"), paste0(base_models, "_ADJW"))
models <- if (is.na(a["models"])) all_models else strsplit(a[["models"]], ",", fixed=TRUE)[[1]]
if (!all(models %in% all_models)) stop("Unknown model(s): ", paste(setdiff(models, all_models), collapse=","))

inp <- file.path(base, "inputs")
tree_file <- if (tree_id == "mcc") file.path(inp, "mcc_myr.newick") else
  file.path(inp, sprintf("posterior_%03d_myr.newick", as.integer(tree_id)))
if (!file.exists(tree_file)) stop("Tree file not found: ", tree_file)
for (f in c("geography.data", "allowed_states.tsv", "area_order.tsv", "max_range_size.txt"))
  if (!file.exists(file.path(inp, f))) stop("Missing input ", f, " (prepare with 103b)")
tree_md5 <- unname(tools::md5sum(tree_file))
max_range_size <- as.integer(readLines(file.path(inp, "max_range_size.txt"), n=1))
out <- file.path(base, "runs", tree_id); dir.create(out, recursive=TRUE, showWarnings=FALSE)

allowed <- read.delim(file.path(inp, "allowed_states.tsv"), stringsAsFactors=FALSE)$state_code
area <- read.delim(file.path(inp, "area_order.tsv"), stringsAsFactors=FALSE)
if (allowed[1] != "_") stop("allowed_states.tsv must start with the null range '_'")
parse_state <- function(code) {
  if (code == "_") return(NA_integer_)
  idx <- match(strsplit(code, "+", fixed=TRUE)[[1]], area$code)
  if (anyNA(idx)) stop("Unknown area code in allowed state: ", code)
  as.integer(idx - 1L)
}
states_list <- lapply(allowed, parse_state)
if (max(lengths(states_list)) != max_range_size) stop("max_range_size.txt disagrees with allowed_states.tsv")

# base models first so that +w fits can start from their estimates
models <- c(intersect(base_models, models), setdiff(models, base_models))
w_fn <- function(model) if (grepl("_LGM3W$", model)) file.path(inp, "lgm3_dispersal_multipliers.txt") else
  if (grepl("_LGM2W$", model)) file.path(inp, "lgm2_dispersal_multipliers.txt") else
  if (grepl("_ADJW$", model)) file.path(inp, "adj_dispersal_multipliers.txt") else NA_character_
for (model in models) {
  bmodel <- sub("_(LGM[23]|ADJ)W$", "", model); dm_file <- w_fn(model)
  if (!is.na(dm_file) && !file.exists(dm_file)) stop("Missing ", dm_file, " (run 103c)")
  sfn <- file.path(out, paste0(model, ".summary.tsv")); rfn <- file.path(out, paste0(model, ".RData"))
  if (file.exists(sfn) || file.exists(rfn)) {
    old <- if (file.exists(sfn)) read.delim(sfn, stringsAsFactors=FALSE) else NULL
    if (!is.null(old) && file.exists(rfn) && identical(old$tree_md5, tree_md5) && identical(old$model, model)) {
      cat("Reusing completed fit with matching tree md5:", tree_id, model, "\n"); next
    }
    stop("Existing output for ", tree_id, "/", model, " does not match this tree (md5 ", tree_md5,
         ") or is incomplete. Use a fresh scenario folder.")
  }
  run <- define_BioGeoBEARS_run()
  run$trfn <- tree_file
  run$geogfn <- file.path(inp, "geography.data")
  run$max_range_size <- max_range_size
  run$min_branchlength <- 1e-6
  run$include_null_range <- TRUE
  run$on_NaN_error <- -1e50
  run$speedup <- TRUE
  run$use_optimx <- TRUE
  run$num_cores_to_use <- 1
  run$force_sparse <- FALSE
  if (!is.na(dm_file)) run$dispersal_multipliers_fn <- dm_file   # read by readfiles
  run <- readfiles_BioGeoBEARS_run(run)
  run$return_condlikes_table <- TRUE
  run$calc_TTL_loglike_from_condlikes_table <- TRUE
  run$calc_ancprobs <- TRUE
  run$states_list <- states_list
  if (!is.na(dm_file)) {
    dm <- run$list_of_dispersal_multipliers_mats[[1]]
    if (is.null(dm) || !all(dim(dm) == nrow(area)) || any(dm <= 0)) stop("Dispersal multipliers not read correctly from ", dm_file)
  }
  p <- run$BioGeoBEARS_model_object@params_table
  if (grepl("DIVALIKE", bmodel)) {
    p["s", c("type","init","est")] <- list("fixed",0,0)
    p["ysv","type"] <- "2-j"; p["ys","type"] <- "ysv*1/2"
    p["y","type"] <- "ysv*1/2"; p["v","type"] <- "ysv*1/2"
    p["mx01v", c("type","init","est")] <- list("fixed",0.5,0.5)
  }
  if (grepl("BAYAREALIKE", bmodel)) {
    p["s", c("type","init","est")] <- list("fixed",0,0)
    p["v", c("type","init","est")] <- list("fixed",0,0)
    p["ysv","type"] <- "1-j"; p["ys","type"] <- "ysv*1/1"; p["y","type"] <- "1-j"
    p["mx01y", c("type","init","est")] <- list("fixed",0.9999,0.9999)
  }
  if (grepl("J$", bmodel)) {
    p["j", c("type","init","est")] <- list("free",0.0001,0.0001)
    p["j","min"] <- 0.00001
    p["j","max"] <- if (grepl("DIVALIKE",bmodel)) 1.99999 else 0.99999
  }
  attempts <- NULL
  if (!is.na(dm_file)) {
    p["w", c("type","init","est","min","max")] <- list("free",1,1,0,3)
    bfn <- file.path(out, paste0(bmodel, ".RData"))
    if (!file.exists(bfn)) stop("+w model ", model, " needs the base fit ", bfn, " first")
    be <- local({ load(bfn); res$outputs@params_table })
    starts <- list(from_base=list(w=1, use_base=TRUE), default=list(w=1, use_base=FALSE),
                   w0.1_from_base=list(w=0.1, use_base=TRUE))
    base_lnl <- read.delim(file.path(out, paste0(bmodel, ".summary.tsv")))$log_likelihood
    best <- NULL
    for (nm in names(starts)) {
      q <- p
      if (starts[[nm]]$use_base) for (k in c("d","e","j")) if (q[k,"type"] == "free")
        q[k, c("init","est")] <- min(max(as.numeric(be[k,"est"]), q[k,"min"]), q[k,"max"])
      q["w", c("init","est")] <- starts[[nm]]$w
      run$BioGeoBEARS_model_object@params_table <- q
      check_BioGeoBEARS_run(run)
      r <- bears_optim_run(run)
      attempts <- rbind(attempts, data.frame(attempt=nm, log_likelihood=r$total_loglikelihood,
        w=r$outputs@params_table["w","est"]))
      if (is.null(best) || r$total_loglikelihood > best$total_loglikelihood + 1e-9) best <- r
      if (best$total_loglikelihood >= base_lnl - 1e-4) break
    }
    res <- best
  } else {
    run$BioGeoBEARS_model_object@params_table <- p
    check_BioGeoBEARS_run(run)
    res <- bears_optim_run(run)
  }
  fit_info <- list(model=model, tree_id=tree_id, tree_md5=tree_md5, tree_file=tree_file,
    dispersal_multipliers_file=dm_file,
    dispersal_multipliers_md5=if (is.na(dm_file)) NA_character_ else unname(tools::md5sum(dm_file)),
    attempts=attempts)
  save(res, run, fit_info, file=rfn)
  pt <- res$outputs@params_table
  tab <- data.frame(tree_id=tree_id, model=model, log_likelihood=res$total_loglikelihood,
    n_parameters=sum(pt$type=="free"), d=as.numeric(pt["d","est"]),
    e=as.numeric(pt["e","est"]), j=as.numeric(pt["j","est"]), w=if (is.na(dm_file)) NA_real_ else as.numeric(pt["w","est"]),
    n_w_attempts=if (is.null(attempts)) 0L else nrow(attempts),
    n_tips=Ntip(read.tree(tree_file)), tree_md5=tree_md5)
  write.table(tab, sfn, sep="\t", quote=FALSE, row.names=FALSE)
}
