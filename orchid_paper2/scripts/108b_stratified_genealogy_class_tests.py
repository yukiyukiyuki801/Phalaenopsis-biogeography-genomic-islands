#!/usr/bin/env python3
"""Genealogy-class contrasts that account for the per-locus sample size (fix of 108).

Review finding F1 (25_robustness/code_review/05_local_genealogy_function.md):
the balanced resampling in 106/102 uses n = min(7, usable PAP, usable PSA)
individuals per species. n varies between loci (1-7 in the all-locus tier, 5-7 in
the read-phased tier), and nearest-neighbour mixing has a sample-size-dependent
random expectation n/(2n-1). The original 108 permuted class labels across all
loci and ignored n.

This script replaces those tests with:
  * PRIMARY: a restricted (stratified) permutation test. Class labels are
    shuffled only among loci that have the same n, so the null distribution
    holds the n composition of each class fixed. The test statistic is the same
    as before (median of balancing minus median of comparator).
  * SENSITIVITY: the ordinary label permutation restricted to loci with n = 7.

Review finding F4: the relative-depth ratios are unstable when the reference
distance is ~0 in some resamples (those resamples are dropped before the median).
Loci with a 2.5% reference-distance quantile <= 0 are flagged and excluded from
the relative-depth metrics only (they remain in the mixing and separation tests).

Inputs are the existing outputs of 106 and 102. Nothing upstream is rerun.
An updated class table (e.g. the SNV-only classifier) can be supplied with
--class-table; class membership then comes from that table, not from the
model_class column stored in the metric files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "19_local_genealogy"

CLASSES = ["balancing_selection", "recurrent_selection", "allopatric_selection",
           "divergence_with_gene_flow", "unclassified"]
COMPARATORS = ["unclassified", "recurrent_selection", "allopatric_selection"]
DEPTH_METRICS = {"relative_mean_depth_median", "relative_max_depth_median"}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--all-metrics", default=str(BASE / "results/all650_diploid_distance_metrics.tsv"))
parser.add_argument("--phased-metrics", default=str(BASE / "results/locus_balanced_distance_metrics.tsv"))
parser.add_argument("--class-table", default=None,
                    help="Optional TSV with locus classes (overrides model_class in the metric files)")
parser.add_argument("--class-column", default="four_model_class_central25_dxy")
parser.add_argument("--pair", default="PAP-PSA", help="Value of the 'pair' column to keep, if present")
parser.add_argument("--drop-missing", action="store_true",
                    help="Drop loci absent from --class-table (e.g. loci removed by the SNV-only rerun) "
                         "instead of failing")
parser.add_argument("--outdir", default=str(BASE / "results_v2_stratified"))
parser.add_argument("--nperm", type=int, default=49999)
parser.add_argument("--seed", type=int, default=20261214)
parser.add_argument("--chunk", type=int, default=2000)
args = parser.parse_args()

outdir = Path(args.outdir)
outdir.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(args.seed)


def load(path, n_column, ref_q025_column):
    data = pd.read_csv(path, sep="\t", na_values=["NA", "NaN", ""])
    for column in (n_column, ref_q025_column):
        if column not in data:
            raise SystemExit(f"{path}: required column {column!r} missing")
    data = data.rename(columns={n_column: "n_per_species"})
    data["depth_ratio_unstable"] = data[ref_q025_column] <= 0
    return data


def apply_classes(data, label):
    if args.class_table is None:
        return data
    table = pd.read_csv(args.class_table, sep="\t", na_values=["NA", "NaN", ""])
    if "pair" in table:
        table = table[table["pair"] == args.pair]
    if "chrom" in table:
        table = table[table["chrom"] != "NC_017609.1"]
    if args.class_column not in table or "locus_id" not in table:
        raise SystemExit(f"class table lacks locus_id/{args.class_column}")
    if table.locus_id.duplicated().any():
        raise SystemExit("class table has duplicated locus_id after filtering")
    mapping = table.set_index("locus_id")[args.class_column]
    missing = sorted(set(data.locus_id) - set(mapping.index))
    if missing and not args.drop_missing:
        raise SystemExit(f"{label}: {len(missing)} loci absent from class table, e.g. {missing[:5]}")
    dropped = data[data.locus_id.isin(missing)][["locus_id", "model_class"]].copy()
    dropped["new_class"] = "absent_from_class_table_dropped"
    data = data[~data.locus_id.isin(missing)]
    changed = data.loc[data.model_class != data.locus_id.map(mapping), ["locus_id", "model_class"]].copy()
    changed["new_class"] = changed.locus_id.map(mapping)
    changed = pd.concat([changed, dropped], ignore_index=True)
    changed.insert(0, "analysis", label)
    data = data.copy()
    data["original_model_class"] = data.model_class
    data["model_class"] = data.locus_id.map(mapping)
    return data, changed


def masked_medians(values, mask):
    """Row-wise median of values[mask_row] for a boolean mask matrix."""
    filled = np.where(mask, values[None, :], np.nan)
    return np.nanmedian(filled, axis=1)


def perm_test(a_values, b_values, a_strata, b_strata, direction, stratified):
    values = np.r_[a_values, b_values]
    is_a = np.r_[np.ones(len(a_values), bool), np.zeros(len(b_values), bool)]
    strata = np.r_[a_strata, b_strata] if stratified else np.zeros(len(values))
    observed = np.median(a_values) - np.median(b_values)
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    k_a = [int(is_a[g].sum()) for g in groups]
    exceed, done = 0, 0
    while done < args.nperm:
        size = min(args.chunk, args.nperm - done)
        mask = np.zeros((size, len(values)), bool)
        for g, k in zip(groups, k_a):
            if k == 0:
                continue
            if k == len(g):
                mask[:, g] = True
                continue
            order = np.argsort(rng.random((size, len(g))), axis=1)[:, :k]
            mask[np.arange(size)[:, None], g[order]] = True
        delta = masked_medians(values, mask) - masked_medians(values, ~mask)
        exceed += int(np.sum(delta >= observed - 1e-12) if direction == "greater"
                      else np.sum(delta <= observed + 1e-12))
        done += size
    informative = sum(1 for g, k in zip(groups, k_a) if 0 < k < len(g))
    return observed, (exceed + 1) / (args.nperm + 1), informative


def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.minimum(q, 1)
    return out


def analyse(data, analysis, metrics, stratified, restrict_n=None):
    rows, summary = [], []
    d = data[data.n_per_species.notna()].copy()
    if restrict_n is not None:
        d = d[d.n_per_species == restrict_n]
    for metric, direction in metrics:
        m = d.dropna(subset=[metric])
        if metric in DEPTH_METRICS:
            m = m[~m.depth_ratio_unstable]
        for model in CLASSES:
            z = m[m.model_class == model]
            if len(z):
                summary.append({"analysis": analysis, "model_class": model, "metric": metric,
                                "n_loci": len(z), "n_loci_at_n7": int((z.n_per_species == 7).sum()),
                                "median": z[metric].median(), "mean": z[metric].mean()})
        bal = m[m.model_class == "balancing_selection"]
        for comparator in COMPARATORS:
            comp = m[m.model_class == comparator]
            if len(bal) == 0 or len(comp) == 0:
                continue
            obs, p, informative = perm_test(bal[metric].to_numpy(), comp[metric].to_numpy(),
                                            bal.n_per_species.to_numpy(), comp.n_per_species.to_numpy(),
                                            direction, stratified)
            rows.append({"analysis": analysis, "metric": metric, "alternative": f"balancing_{direction}",
                         "comparison": f"balancing_vs_{comparator}",
                         "permutation": "stratified_by_n" if stratified else "unrestricted",
                         "n_balancing": len(bal), "n_comparator": len(comp),
                         "informative_n_strata": informative,
                         "median_balancing": np.median(bal[metric]), "median_comparator": np.median(comp[metric]),
                         "median_difference": obs, "p_one_sided": p, "n_permutations": args.nperm})
    tests = pd.DataFrame(rows)
    if len(tests):
        tests["q_BH_within_analysis"] = bh(tests.p_one_sided)
    return tests, pd.DataFrame(summary)


all_metrics = load(args.all_metrics, "balanced_individuals_per_species", "mean_reference_distance_q025")
phased = load(args.phased_metrics, "n_balanced_individuals_per_species_median", "mean_reference_pdistance_q025")
changes = []
if args.class_table is not None:
    all_metrics, c1 = apply_classes(all_metrics, "all_650_phase_free")
    phased, c2 = apply_classes(phased, "retained_501_read_phased")
    changes = [c1, c2]
    pd.concat(changes).to_csv(outdir / "class_membership_changes.tsv", sep="\t", index=False)

specs = [("relative_mean_depth_median", "greater"), ("relative_max_depth_median", "greater"),
         ("nearest_neighbor_mixing_median", "greater"), ("species_separation_median", "less")]
jobs = [
    (all_metrics, "all_650_phase_free_stratified_by_n", True, None),
    (all_metrics, "all_650_phase_free_n7_only", False, 7),
    (phased, "retained_501_read_phased_stratified_by_n", True, None),
    (phased, "retained_501_read_phased_n7_only", False, 7),
]
all_tests, all_summary = [], []
for data, name, stratified, restrict in jobs:
    tests, summary = analyse(data, name, specs, stratified, restrict)
    all_tests.append(tests)
    all_summary.append(summary)
    print(f"done {name}", flush=True)
tests = pd.concat(all_tests, ignore_index=True)
summary = pd.concat(all_summary, ignore_index=True)
tests.to_csv(outdir / "genealogy_class_tests_stratified.tsv", sep="\t", index=False, float_format="%.6g")
summary.to_csv(outdir / "genealogy_class_summary_stratified.tsv", sep="\t", index=False, float_format="%.6g")

flags = []
for label, data, ref in [("all_650_phase_free", all_metrics, "mean_reference_distance"),
                         ("retained_501_read_phased", phased, "mean_reference_pdistance")]:
    z = data[data.depth_ratio_unstable]
    for row in z.itertuples(index=False):
        flags.append({"analysis": label, "locus_id": row.locus_id, "model_class": row.model_class,
                      "n_per_species": row.n_per_species,
                      "reference_distance_median": getattr(row, f"{ref}_median"),
                      "reference_distance_q025": getattr(row, f"{ref}_q025"),
                      "relative_mean_depth_median": row.relative_mean_depth_median,
                      "action": "excluded from relative-depth tests and Fig. 6 depth panel"})
pd.DataFrame(flags).to_csv(outdir / "depth_ratio_unstable_loci.tsv", sep="\t", index=False)

keep_cols = ["locus_id", "model_class", "n_per_species", "depth_ratio_unstable",
             "relative_mean_depth_median", "relative_max_depth_median",
             "nearest_neighbor_mixing_median", "species_separation_median"]
for label, data in [("all650", all_metrics), ("retained501", phased)]:
    cols = keep_cols + (["original_model_class"] if "original_model_class" in data else [])
    data[cols].to_csv(outdir / f"{label}_locus_metrics_used.tsv", sep="\t", index=False, na_rep="NA")

n_table = (all_metrics.dropna(subset=["n_per_species"])
           .groupby(["model_class", "n_per_species"]).size().unstack(fill_value=0))
n_table.to_csv(outdir / "all650_loci_by_class_and_n.tsv", sep="\t")
(outdir / "run_parameters.json").write_text(json.dumps(vars(args), indent=2) + "\n")
print(tests[["analysis", "metric", "comparison", "n_balancing", "n_comparator",
             "median_balancing", "median_comparator", "p_one_sided", "q_BH_within_analysis"]].to_string())
