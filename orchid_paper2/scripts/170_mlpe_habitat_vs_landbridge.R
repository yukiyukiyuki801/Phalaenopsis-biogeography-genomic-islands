#!/usr/bin/env Rscript
# MLPE model comparison of genetic distance against resistance distances (169) and binary
# same-island / same-PAIC matrices (168), following Clarke et al. (2002), Shirk et al. (2018) and
# Peterman (2018, ResistanceGA): lme4 mixed model with the MLPE random-effect structure (each pair
# linked to both its populations), fitted by ML (REML = FALSE; Row et al. 2017), ranked by AICc.
# Pseudo-replication: resampling 75% of populations 1,000 times and recording how often each model
# ranks first, as in ResistanceGA::Resist.boot.
# Genetic distance: pairwise FST on Paper 1 neutral SNPs (Stacks populations,
# Phalaenopsis_eq_neutral.recode.p.fst_summary.tsv), linearized FST/(1 - FST).
# Analyses: PAM (11 populations; PAM ENM), PAP+PSA (18; PAP+PSA ENM), and all 29 (complex-wide ENM;
# every model also includes a same-species term).
# Usage: Rscript 170_mlpe_habitat_vs_landbridge.R <pam|pap_psa|all> [n_boot]
suppressPackageStartupMessages({library(lme4); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE); set <- if (length(args)) args[1] else "pam"
nboot <- if (length(args) > 1) as.integer(args[2]) else 1000
set.seed(20261215)
R <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
B <- file.path(R, "27_habitat_vs_landbridge"); D <- file.path(B, "resistance", set)
O <- file.path(B, "mlpe"); dir.create(O, showWarnings = FALSE)

grp <- read.delim(file.path(B, "population_groups.tsv"))
fst <- as.matrix(read.delim("/gpfs/ycga/work/coughlan/ps2327/orchid_project/phalaenopsis_mac20260730/Phalaenopsis_eq_neutral.recode.p.fst_summary.tsv",
                            row.names = 1, check.names = FALSE))
nm <- c(PALam = "PAL", PALap = "PALp"); rn <- rownames(fst); cn <- colnames(fst)
rownames(fst) <- ifelse(rn %in% names(nm), nm[rn], rn); colnames(fst) <- ifelse(cn %in% names(nm), nm[cn], cn)
fst[is.na(fst)] <- 0; fst <- fst + t(fst); fst[fst < 0] <- 0
pops <- switch(set, pam = grp$pop[grp$species == "PAM"], pap_psa = grp$pop[grp$species != "PAM"], all = grp$pop)
pr <- t(combn(pops, 2)); P <- data.frame(p1 = pr[, 1], p2 = pr[, 2])
P$gen <- mapply(function(a, b) { f <- fst[a, b]; f / (1 - f) }, P$p1, P$p2)
g <- setNames(seq_len(nrow(grp)), grp$pop)
same <- function(col) as.numeric(grp[[col]][g[P$p1]] == grp[[col]][g[P$p2]])
P$same_island <- same("island"); P$same_paic <- same("paic"); P$same_species <- same("species")

minfo <- read.delim(file.path(D, "models.tsv"))
for (m in minfo$model) {
  d <- as.matrix(read.delim(file.path(D, paste0(m, ".tsv")), row.names = 1, check.names = FALSE))
  P[[m]] <- mapply(function(a, b) d[a, b], P$p1, P$p2)
}
dist_models <- minfo$model
bin_models <- c("same_island", "same_paic")
combos <- list(c("ibd", "same_island"), c("ibd", "same_paic"))

fit_mlpe <- function(dat, terms) {
  dat$y <- as.numeric(scale(dat$gen))
  for (t in terms) if (!grepl("^same_", t)) dat[[t]] <- as.numeric(scale(dat[[t]]))
  if (set == "all") terms <- c(terms, "same_species")
  f <- as.formula(paste("y ~", paste(terms, collapse = " + "), "+ (1 | grp)"))
  lev <- sort(unique(c(dat$p1, dat$p2)))
  dat$p1 <- factor(dat$p1, levels = lev); dat$p2 <- factor(dat$p2, levels = lev)
  # placeholder grouping factor in which every population occurs, so lme4 sets up one random effect
  # per population; its Zt is then replaced by the MLPE design (each pair -> both populations)
  gi <- as.character(dat$p1); miss <- setdiff(lev, gi)
  for (m in miss) { r <- which(dat$p2 == m)[1]; gi[r] <- m }
  dat$grp <- factor(gi, levels = lev)
  lf <- lFormula(f, data = dat, REML = FALSE)
  Z <- t(sparse.model.matrix(~ p1 - 1, dat) + sparse.model.matrix(~ p2 - 1, dat))
  lf$reTrms$Zt <- as(Z, "dgCMatrix"); lf$reTrms$Ztlist[[1]] <- lf$reTrms$Zt
  dv <- do.call(mkLmerDevfun, lf); op <- optimizeLmer(dv)
  m <- mkMerMod(environment(dv), op, lf$reTrms, fr = lf$fr)
  k <- length(fixef(m)) + 2; n <- nrow(dat); ll <- as.numeric(logLik(m))
  list(aicc = -2 * ll + 2 * k + 2 * k * (k + 1) / (n - k - 1), beta = fixef(m)[2], ll = ll, k = k)
}
# A priori two-predictor models (added 2026-12-15). For each surface type the variant (transform x
# sea resistance) with the lowest single-surface AICc on the full data is carried forward, so the
# number of models stays small (the variant choice is made before the bootstrap and is reported).
single_aicc <- sapply(dist_models, function(m) tryCatch(fit_mlpe(P, m)$aicc, error = function(e) NA))
best_of <- function(surface) { ms <- minfo$model[minfo$surface == surface]; ms[which.min(single_aicc[ms])] }
bv <- sapply(c("coast_present", "coast_lgm", "suit_current", "suit_lgm"), best_of)
combos <- c(combos, list(c("ibd", bv[["coast_present"]]), c("ibd", bv[["coast_lgm"]]),
                         c("ibd", bv[["suit_lgm"]]), c("ibd", bv[["suit_current"]]),
                         c(bv[["coast_lgm"]], bv[["suit_lgm"]])))
all_models <- c(lapply(dist_models, identity), lapply(bin_models, identity), combos)
labels <- sapply(all_models, paste, collapse = "+")
fitall <- function(dat) sapply(all_models, function(t) tryCatch(fit_mlpe(dat, t)$aicc, error = function(e) NA))

full <- lapply(all_models, function(t) fit_mlpe(P, t))
tab <- data.frame(model = labels, k = sapply(full, `[[`, "k"), logLik = sapply(full, `[[`, "ll"),
                  beta = sapply(full, `[[`, "beta"), AICc = sapply(full, `[[`, "aicc"))
tab <- merge(tab, rbind(minfo, data.frame(model = setdiff(labels, minfo$model), surface = setdiff(labels, minfo$model),
                                          transform = NA, r_sea = NA)), by = "model", all.x = TRUE)
tab$dAICc <- tab$AICc - min(tab$AICc)
# bootstrap: 75% of populations
top <- character(nboot); keep_n <- ceiling(0.75 * length(pops))
for (b in seq_len(nboot)) {
  sp <- sample(pops, keep_n); dat <- P[P$p1 %in% sp & P$p2 %in% sp, ]
  a <- fitall(dat); top[b] <- labels[which.min(a)]
}
tab$boot_top_freq <- as.numeric(table(factor(top, levels = tab$model))[tab$model]) / nboot
tab$n_terms <- sapply(strsplit(tab$model, "\\+"), length)
tab <- tab[order(tab$AICc), ]
write.table(tab, file.path(O, paste0("mlpe_", set, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
# Commonality analysis of the two-predictor models (Prunier et al. 2015): OLS R2 on the pairwise data
# split into the part unique to each predictor and the shared part; VIF = 1/(1 - r^2).
# For the all-29 set the genetic distance is first residualized on same_species.
yv <- as.numeric(scale(P$gen)); if (set == "all") yv <- resid(lm(yv ~ P$same_species))
r2 <- function(x) summary(lm(yv ~ ., data = as.data.frame(x)))$r.squared
cm <- do.call(rbind, lapply(combos, function(v) {
  x1 <- P[[v[1]]]; x2 <- P[[v[2]]]
  R12 <- r2(cbind(a = x1, b = x2)); R1 <- r2(cbind(a = x1)); R2 <- r2(cbind(b = x2))
  data.frame(model = paste(v, collapse = "+"), x1 = v[1], x2 = v[2], r_x1_x2 = round(cor(x1, x2), 3),
             vif = round(1 / (1 - cor(x1, x2)^2), 2), R2_total = round(R12, 4),
             unique_x1 = round(R12 - R2, 4), unique_x2 = round(R12 - R1, 4), common = round(R1 + R2 - R12, 4))
}))
write.table(cm, file.path(O, paste0("commonality_", set, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(cm)
# correlations among the main predictors (collinearity report)
main <- intersect(c("ibd", "coast_present_sea100", "coast_lgm_sea100", "suit_current_lin_sea100", "suit_lgm_lin_sea100",
                    "suit_lig_lin_sea100", "suit_mh_lin_sea100"), names(P))
write.table(round(cor(P[, c("gen", main)]), 3), file.path(O, paste0("predictor_correlations_", set, ".tsv")), sep = "\t", quote = FALSE)
cat(set, ": pairs", nrow(P), "\n"); print(head(tab[, c("model", "beta", "AICc", "dAICc", "boot_top_freq")], 15))
# best model per surface type
print(do.call(rbind, lapply(split(tab, tab$surface), function(x) x[which.min(x$AICc), c("model", "dAICc", "boot_top_freq")])))
