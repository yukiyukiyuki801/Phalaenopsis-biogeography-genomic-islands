#!/usr/bin/env Rscript
# Model comparison and ancestral-range pie chronogram for one BioGeoBEARS scenario.
# 2026-12-16 copy of 106b for the new-tree rerun (29_newtree_reruns/biogeobears). Changes vs 106b:
# --models selects the candidate set (default: 6 standard + 6 LGM3 +w models; "standard6" and
# "all18"/"all24" (adds the adjacency-only _ADJW control) are shortcuts); a w column is reported; the nested check also tests every +w model
# against its base model (w = 0 nests it); figure/legend file names carry --tag.
# Fix-phase replacement for 106_summarize_plot_biogeobears_unified29.R.
# Changes: explicit --base/--out; expected fit count derived from the input trees
# (missing tree/model fits are listed by name); fits must carry the md5 of the
# current tree (legacy fits accepted only with --allow-legacy=true); pies are drawn
# with thin white borders, states below --pie-cutoff at a node are merged into one
# grey "other states" slice (the cause of the black wedges in the original Fig 2a
# was ape drawing a black outline for every one of the 45 slices, including
# zero-probability ones); species colours come from a palette file; no figure title.
#
# Usage: Rscript 106b_summarize_plot_biogeobears_scenario.R --base=<scenario folder>
#   [--out=<folder for tables/figures; default = base>] [--pie-cutoff=0.01]
#   [--species-palette=<tsv>] [--allow-legacy=false] [--title=] [--models=primary12|standard6|all18|A,B,...]
#   [--tag=<suffix for figure names>]
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
parse_args <- function(x) {
  kv <- regmatches(x, regexec("^--([^=]+)=(.*)$", x))
  bad <- x[lengths(kv) == 0]
  if (length(bad)) stop("Unrecognized argument(s): ", paste(bad, collapse=" "))
  setNames(vapply(kv, `[`, "", 3), vapply(kv, `[`, "", 2))
}
a <- parse_args(commandArgs(trailingOnly=TRUE))
opt <- function(k, d) if (is.na(a[k])) d else a[[k]]
paper2 <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."), mustWork=TRUE)
if (is.na(a["base"])) stop("--base is required")
base <- normalizePath(a[["base"]], mustWork=TRUE)
outdir <- opt("out", base); dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
outdir <- normalizePath(outdir)
cutoff <- as.numeric(opt("pie-cutoff", "0.01"))
allow_legacy <- tolower(opt("allow-legacy", "false")) == "true"
fig_title <- opt("title", "")
pal_fn <- opt("species-palette", file.path(paper2, "19_biogeobears/fix_v2_config/species_palette_figS16.tsv"))
inp <- file.path(base, "inputs")
species_fn <- if (file.exists(file.path(inp, "tip_species.tsv"))) file.path(inp, "tip_species.tsv") else
  file.path(paper2, "19_biogeobears/fix_v2_config/tip_species.tsv")

max_range_size <- as.integer(readLines(file.path(inp, "max_range_size.txt"), n=1))
dataset_label <- if (file.exists(file.path(inp, "dataset_label.txt")))
  trimws(readLines(file.path(inp, "dataset_label.txt"), n=1)) else basename(base)
dataset_tag <- if (file.exists(file.path(inp, "dataset_tag.txt")))
  trimws(readLines(file.path(inp, "dataset_tag.txt"), n=1)) else basename(base)
figdir <- file.path(outdir, "figures"); dir.create(figdir, recursive=TRUE, showWarnings=FALSE)

# ---- expected fits, completeness and provenance --------------------------------
std6 <- c("DEC", "DECJ", "DIVALIKE", "DIVALIKEJ", "BAYAREALIKE", "BAYAREALIKEJ")
mset <- opt("models", "primary12")
models <- switch(mset, standard6=std6, primary12=c(std6, paste0(std6, "_LGM3W")),
  all18=c(std6, paste0(std6, "_LGM3W"), paste0(std6, "_LGM2W")),
  all24=c(std6, paste0(std6, "_LGM3W"), paste0(std6, "_LGM2W"), paste0(std6, "_ADJW")), strsplit(mset, ",", fixed=TRUE)[[1]])
fig_tag <- opt("tag", "")
if (nzchar(fig_tag)) dataset_tag <- paste0(dataset_tag, "_", fig_tag)
post_files <- sort(list.files(inp, pattern="^posterior_[0-9]{3}_myr[.]newick$"))
tree_ids <- c("mcc", as.character(as.integer(sub("^posterior_([0-9]{3})_myr[.]newick$", "\\1", post_files))))
tree_md5 <- setNames(unname(tools::md5sum(file.path(inp, c("mcc_myr.newick", post_files)))), tree_ids)
expected <- expand.grid(model=models, tree_id=tree_ids, stringsAsFactors=FALSE)
expected$file <- file.path(base, "runs", expected$tree_id, paste0(expected$model, ".summary.tsv"))
missing <- expected[!file.exists(expected$file), ]
if (nrow(missing)) {
  write.table(missing[, c("tree_id", "model")], file.path(outdir, "MISSING_FITS.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  stop(nrow(missing), " of ", nrow(expected), " expected fits are missing (",
       length(tree_ids), " trees x ", length(models), " models); listed in ", file.path(outdir, "MISSING_FITS.tsv"))
}
x <- do.call(rbind, lapply(expected$file, function(f) {
  z <- read.delim(f, check.names=FALSE, stringsAsFactors=FALSE)
  if (is.null(z$tree_md5)) z$tree_md5 <- NA_character_
  if (is.null(z$w)) z$w <- NA_real_
  if (is.null(z$n_w_attempts)) z$n_w_attempts <- 0L
  z
}))
x$tree_id <- as.character(x$tree_id)
if (any(is.na(x$tree_md5))) {
  if (!allow_legacy) stop("Fits without a recorded tree md5 (made by the old 104). Refit with 104b, ",
                          "or pass --allow-legacy=true to summarise them without provenance checks.")
  warning("Legacy fits without tree md5: provenance not verified")
} else {
  bad <- x$tree_md5 != tree_md5[x$tree_id]
  if (any(bad)) stop("Fits made on a different tree than the current inputs: ",
                     paste(unique(paste(x$tree_id[bad], x$model[bad], sep="/")), collapse=", "))
}
if (any(!is.finite(x$log_likelihood) | x$log_likelihood < -1e10))
  stop("Failed fits (non-finite or sentinel log-likelihood) present")
x$AIC <- -2*x$log_likelihood + 2*x$n_parameters
x$AICc <- x$AIC + 2*x$n_parameters*(x$n_parameters+1)/(x$n_tips-x$n_parameters-1)
x$at_lower_bound <- x$d <= 1.01e-12 | x$e <= 1.01e-12
x$tree_order <- ifelse(x$tree_id=="mcc", 0, as.integer(x$tree_id))
x <- x[order(x$tree_order, x$AICc), ]
x$delta_AICc <- ave(x$AICc, x$tree_id, FUN=function(z) z-min(z))
x$AICc_weight <- ave(x$delta_AICc, x$tree_id, FUN=function(z){w<-exp(-z/2); w/sum(w)})
# Nested-model sanity check: +J (and +w) can never be worse than its nested model at the optimum.
pairs <- data.frame(base=c("DEC","DIVALIKE","BAYAREALIKE"), ext=c("DECJ","DIVALIKEJ","BAYAREALIKEJ"))
for (sfx in c("_LGM3W", "_LGM2W", "_ADJW")) pairs <- rbind(pairs, data.frame(base=std6, ext=paste0(std6, sfx)))
pairs <- pairs[pairs$base %in% models & pairs$ext %in% models, ]
nest <- do.call(rbind, lapply(split(x, x$tree_id), function(z) data.frame(tree_id=z$tree_id[1],
  base=pairs$base, extended=pairs$ext,
  lnL_base=z$log_likelihood[match(pairs$base, z$model)],
  lnL_J=z$log_likelihood[match(pairs$ext, z$model)])))
nest$J_worse_than_nested <- nest$lnL_J < nest$lnL_base - 1e-3
write.table(nest, file.path(outdir, "nested_model_check.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
if (any(nest$J_worse_than_nested)) warning(sum(nest$J_worse_than_nested),
  " +J/+w fits are worse than their nested model (optimizer problem); see nested_model_check.tsv")
write.table(x, file.path(outdir, "all_model_fits.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

winners <- do.call(rbind, lapply(split(x, x$tree_id), function(z) z[which.min(z$AICc), ]))
write.table(winners, file.path(outdir, "tree_model_winners.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
n_post <- length(post_files)
postwin <- subset(winners, tree_id != "mcc")
freq <- if (n_post) {
  f <- as.data.frame(table(factor(postwin$model, levels=models)), stringsAsFactors=FALSE)
  names(f) <- c("model", "winning_tree_count"); f <- f[f$winning_tree_count > 0, ]
  f$winning_tree_fraction <- f$winning_tree_count/n_post; f
} else data.frame(model=character(0), winning_tree_count=integer(0), winning_tree_fraction=numeric(0))
write.table(freq, file.path(outdir, "posterior_model_winner_frequencies.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
mcc <- subset(x, tree_id=="mcc"); best <- mcc$model[which.min(mcc$AICc)]
writeLines(best, file.path(outdir, "selected_mcc_model.txt"))
write.table(mcc[, c("model","log_likelihood","n_parameters","d","e","j","w","n_tips","AIC","AICc",
  "delta_AICc","AICc_weight","at_lower_bound")], file.path(outdir, "mcc_model_comparison_table.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

# ---- ancestral-range pies --------------------------------------------------------
load(file.path(base, "runs", "mcc", paste0(best, ".RData")))
tr <- read.tree(file.path(inp, "mcc_myr.newick")); tr$root.edge <- NULL
if (!identical(res$inputs$trfn, NULL) && file.exists(res$inputs$trfn) &&
    !identical(unname(tools::md5sum(res$inputs$trfn)), tree_md5[["mcc"]]))
  warning("The selected fit's recorded tree file no longer matches inputs/mcc_myr.newick")
probs <- as.matrix(res$ML_marginal_prob_each_state_at_branch_top_AT_node)
if (nrow(probs) != Ntip(tr) + tr$Nnode) stop("Probability matrix rows do not match the MCC tree")
sp <- read.delim(species_fn, stringsAsFactors=FALSE)
species_by_tip <- setNames(sp$species, sp$tip)
if (anyNA(species_by_tip[tr$tip.label])) stop("Species missing for some tips in ", species_fn)
pal <- read.delim(pal_fn, stringsAsFactors=FALSE, comment.char="")
species_cols <- setNames(pal$color, pal$species)
if (anyNA(species_cols[unique(species_by_tip)])) stop("Palette lacks a species colour")
area_order <- read.delim(file.path(inp, "area_order.tsv"), stringsAsFactors=FALSE)
region_ids <- area_order$region_id
global_region_cols <- c(taiwan="#E41A1C",north_luzon="#FF7F00",south_luzon="#F0E442",
 greater_negros_panay="#A65628",mindoro="#4DAF4A",palawan="#00BFC4",
 mindanao="#56B4E9",borneo="#0057D9",java="#6A00FF",
 sulawesi_moluccas_lesser_sunda="#F000C8",new_guinea_queensland="#FF3B9D")
region_cols <- global_region_cols[region_ids]
if (anyNA(region_cols)) stop("Missing region color")
geo <- getranges_from_LagrangePHYLIP(lgdata_fn=file.path(inp, "geography.data"))@df
tip_region <- vapply(tr$tip.label, function(t) {
  w <- which(as.integer(geo[t, ]) == 1L)
  if (length(w) != 1L) stop("Tip ", t, " must occupy exactly one area for the tip box")
  region_ids[w]
}, character(1))
states <- lapply(res$inputs$states_list, function(s) {
  if (!length(s) || all(is.na(s))) return(integer(0))
  as.integer(s)+1L
})
if (length(states) != ncol(probs)) stop("State list length does not match probability matrix")
state_cols <- vapply(states, function(s) {
  if (length(s)==0) return("#222222")
  z <- col2rgb(region_cols[region_ids[s]])/255
  rgb(rowMeans(z)[1], rowMeans(z)[2], rowMeans(z)[3])
}, character(1))
other_col <- "#BDBDBD"
inn <- (Ntip(tr)+1):(Ntip(tr)+tr$Nnode)
null_max <- max(probs[inn, which(lengths(states)==0L)])
pie_rows <- lapply(inn, function(n) {
  p <- probs[n, ]; keep <- which(p >= cutoff)
  v <- c(p[keep], other=sum(p[-keep])); cl <- c(state_cols[keep], other_col)
  nz <- v > 1e-9                                  # never draw zero-width slices
  list(node=n, p=v[nz], col=cl[nz], other=sum(p[-keep]))
})
other_max <- max(vapply(pie_rows, function(r) r$other, 0))
write.table(data.frame(node=inn, n_states_shown=vapply(pie_rows, function(r) sum(names(r$p)!="other"), 0L),
  pooled_other_probability=vapply(pie_rows, function(r) r$other, 0)),
  file.path(outdir, "pie_slices_per_node.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

sea <- read.delim(file.path(paper2, "results/biogeobears/sea_level/deboer2014-noaa.txt"), comment.char="#")
root_age <- max(node.depth.edgelength(tr))
if (root_age > max(sea$age_calkaBP)/1000) warning("Root age exceeds the sea-level record (",
  max(sea$age_calkaBP)/1000, " Ma); the sea-level panel will be truncated")
sea <- sea[sea$age_calkaBP <= root_age*1000, ]
sea$Ma <- sea$age_calkaBP/1000
sea <- sea[seq(1, nrow(sea), by=10), ]
write.table(sea[, c("Ma","sealev")], file.path(outdir, "sea_level_deboer2014_plot_data.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

draw_timescale <- function(root_age, fine=FALSE) {
  if (!fine) {
    b <- data.frame(start=c(23.03,5.333,2.58,0.0117), end=c(5.333,2.58,0.0117,0),
      label=c("Miocene","Pliocene","Pleistocene","Holocene"), col=c("#FFE135","#F4D35E","#B7E4C7","#FFF3B0"))
  } else {
    b <- data.frame(start=c(7.246,5.333,3.60,2.58,1.80,0.774,0.129,0.0117),
      end=c(5.333,3.60,2.58,1.80,0.774,0.129,0.0117,0),
      label=c("Messinian","Zanclean","Piacenzian","Gelasian","Calabrian","Chibanian","Late Pleist.","Holocene"),
      col=c("#FFE6A0","#FFD37F","#F6BD60","#A8DADC","#80B1D3","#B3CDE3","#CCEBC5","#FFF3B0"))
  }
  if (root_age > max(b$start)) warning("Root age older than the drawn timescale bands")
  plot(NA, xlim=c(root_age,0), ylim=c(0,1), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
  for (i in seq_len(nrow(b))) {
    lo <- max(0,b$end[i]); hi <- min(root_age,b$start[i]); if (hi<=lo) next
    rect(hi,0,lo,1,col=b$col[i],border="white")
    if (abs(hi-lo) > 0.08*root_age) text((hi+lo)/2,.5,b$label[i],cex=1.08)
  }
  if (fine) axis(1,at=pretty(c(0,root_age)),labels=pretty(c(0,root_age)),cex.axis=1.08,mgp=c(1.4,.35,0),tcl=-.25)
}

draw <- function() {
  nt <- length(tr$tip.label)
  layout(matrix(c(1,2,3,0,4,0,5,0),nrow=4,byrow=TRUE), widths=c(5.0,1.18), heights=c(9.3,2.0,.72,.82))
  par(mar=c(.25,5.2,if (nzchar(fig_title)) 2.8 else 1.0,0), xpd=FALSE)
  plot(tr, show.tip.label=FALSE, direction="rightwards", use.edge.length=TRUE,
    x.lim=c(0,root_age), xaxs="i", y.lim=c(.5,nt+.5), edge.width=.85, edge.color="#333333", no.margin=FALSE)
  pp <- get("last_plot.phylo", envir=.PlotPhyloEnv)
  tree_ylim <- par("usr")[3:4]
  segments(pp$xx[seq_len(nt)], pp$yy[seq_len(nt)], root_age, pp$yy[seq_len(nt)], lty=2, lwd=.65, col="grey45")
  par(xpd=NA)
  rad <- .48*diff(par("usr")[1:2])/50     # same radius as nodelabels(cex=.48)
  for (r in pie_rows) {
    floating.pie.asp(pp$xx[r$node], pp$yy[r$node], r$p, radius=rad, col=r$col, border="white", lwd=.35)
    symbols(pp$xx[r$node], pp$yy[r$node], circles=rad, inches=FALSE, add=TRUE, fg="grey20", lwd=.6)
  }
  par(xpd=FALSE)
  if (nzchar(fig_title)) title(main=fig_title, cex.main=1.28, line=1.0)
  par(mar=c(.25,0,if (nzchar(fig_title)) 2.8 else 1.0,.4), xpd=FALSE)
  plot(NA, xlim=c(0,1), ylim=tree_ylim, xaxs="i", yaxs="i", axes=FALSE, xlab="", ylab="")
  tip_y <- pp$yy[seq_len(nt)]
  for (i in seq_len(nt)) {
    segments(0,tip_y[i],.12,tip_y[i],lty=2,lwd=.85,col="grey40")
    rect(.12,tip_y[i]-.19,.19,tip_y[i]+.19,col=region_cols[tip_region[i]],border="black",lwd=.7)
    text(.215,tip_y[i],tr$tip.label[i],adj=c(0,.5),cex=1.02,font=2,col=species_cols[species_by_tip[tr$tip.label[i]]])
  }
  par(mar=c(.2,4.8,.7,.25), xpd=FALSE)
  plot(sea$Ma, sea$sealev, type="l", xlim=c(root_age,0), xaxs="i", xaxt="n", col="#1769AA", lwd=.8,
    xlab="", ylab="Sea level (m) relative to present", cex.lab=1.12, cex.axis=1.05)
  abline(h=0, lty=2, col="grey45", lwd=.7)
  mtext("de Boer et al. (2014) global reconstruction", side=3, adj=0, cex=1.02, line=.08)
  par(mar=c(0,4.8,0,.25), xpd=FALSE); draw_timescale(root_age, FALSE)
  par(mar=c(4.5,5.2,0,.6), xpd=FALSE); draw_timescale(root_age, TRUE)
  mtext("Millions of years before present", side=1, line=2.45, cex=1.18)
}

draw_color_legend <- function() {
  max_prob <- apply(probs[inn, , drop=FALSE], 2, max, na.rm=TRUE)
  single_idx <- which(lengths(states)==1L)
  multi_idx <- which(lengths(states)>1L & max_prob>=cutoff)
  shown <- c(single_idx, multi_idx)
  state_code <- vapply(states, function(s) if (!length(s)) "null" else paste(area_order$code[s], collapse=" + "), "")
  state_regions <- vapply(states, function(s) if (!length(s)) "null range" else paste(area_order$region_name[s], collapse=" + "), "")
  legend_table <- data.frame(state_index=shown, state_code=state_code[shown], regions=state_regions[shown],
    color=state_cols[shown], maximum_node_probability=max_prob[shown],
    state_type=ifelse(lengths(states)[shown]==1L, "single region", "multiple-region combination"))
  legend_table <- rbind(legend_table, data.frame(state_index=NA, state_code="other",
    regions=sprintf("all states with probability < %g at that node, pooled", cutoff), color=other_col,
    maximum_node_probability=other_max, state_type="pooled"))
  write.table(legend_table, file.path(figdir, paste0(dataset_tag, "_biogeobears_state_color_legend.tsv")),
    sep="\t", quote=FALSE, row.names=FALSE)
  plot.new(); plot.window(xlim=c(0,1), ylim=c(0,1), xaxs="i", yaxs="i")
  text(.02,.95,"Population-name colours",adj=c(0,.5),font=2,cex=1.18)
  sx <- c(.25,.41,.57); spp <- c("PAM","PAP","PSA")
  points(sx, rep(.95,3), pch=15, col=species_cols[spp], cex=1.7)
  text(sx+.018, rep(.95,3), spp, adj=c(0,.5), cex=1.15, col=species_cols[spp], font=2)
  text(.02,.885,"Single-region colours (letters are used below for combinations)",adj=c(0,.5),font=2,cex=1.12)
  for (i in seq_along(single_idx)) {
    rr <- (i-1L) %/% 3L; cc <- (i-1L) %% 3L; xx <- .02+cc*.325; yy <- .83-rr*.065
    rect(xx,yy-.016,xx+.022,yy+.016,col=state_cols[single_idx[i]],border="black")
    text(xx+.029,yy,paste0(state_code[single_idx[i]]," = ",state_regions[single_idx[i]]),adj=c(0,.5),cex=.92)
  }
  yhead <- .55
  text(.02,yhead,sprintf("Multiple-region colours shown in pies (probability >= %g at some node)", cutoff),
       adj=c(0,.5),font=2,cex=1.12)
  items <- c(multi_idx, NA)   # NA = pooled 'other' slice
  nr <- ceiling(length(items)/3); dy <- min(.042,.43/max(1,nr))
  for (i in seq_along(items)) {
    rr <- (i-1L) %% nr; cc <- (i-1L) %/% nr; xx <- .02+cc*.325; yy <- yhead-.055-rr*dy
    col <- if (is.na(items[i])) other_col else state_cols[items[i]]
    lab <- if (is.na(items[i])) sprintf("Other states (each < %g; pooled)", cutoff) else state_code[items[i]]
    rect(xx,yy-.012,xx+.020,yy+.012,col=col,border="black")
    text(xx+.027,yy,lab,adj=c(0,.5),cex=.82)
  }
}
stem <- file.path(figdir, paste0(dataset_tag, "_biogeobears_pies_geology_sealevel"))
pdf(paste0(stem, ".pdf"), width=15, height=14, useDingbats=FALSE); draw(); dev.off()
png(paste0(stem, ".png"), width=4500, height=4200, res=300); draw(); dev.off()
lstem <- file.path(figdir, paste0(dataset_tag, "_biogeobears_state_color_legend"))
pdf(paste0(lstem, ".pdf"), width=15, height=10, useDingbats=FALSE); draw_color_legend(); dev.off()
png(paste0(lstem, ".png"), width=4500, height=3000, res=300); draw_color_legend(); dev.off()

writeLines(c(
  paste("Selected MCC model:", best),
  paste("MCC AICc:", format(min(mcc$AICc), digits=8)),
  paste("Posterior-tree winners:", if (nrow(freq)) paste(freq$model, freq$winning_tree_count, sep="=", collapse=", ") else "none (no posterior trees)"),
  paste("Maximum ancestral range size:", max_range_size),
  paste0("Tips: ", Ntip(tr), "; regions: ", length(region_ids), "; posterior trees: ", n_post),
  paste("Root age (Myr):", format(root_age, digits=6)),
  paste("Maximum null-range probability at internal nodes:", signif(null_max, 3)),
  sprintf("Pie cutoff: states < %g pooled as 'other'; largest pooled slice = %.3f", cutoff, other_max),
  paste("Candidate models:", paste(models, collapse=",")),
  paste("+J/+w fits worse than nested model (>1e-3 lnL units):", sum(nest$J_worse_than_nested)),
  paste("Fits with recorded tree md5:", sum(!is.na(x$tree_md5)), "of", nrow(x))
), file.path(outdir, "analysis_summary.txt"))
cat(readLines(file.path(outdir, "analysis_summary.txt")), sep="\n")
