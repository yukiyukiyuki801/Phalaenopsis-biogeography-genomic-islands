#!/usr/bin/env python3
"""Per-locus signature classes exactly as used in the manuscript (Fig. 5, Table S10).

Classifier = 45b central-25% dXY four-model scheme, as reimplemented in
scripts/158_simulate_class_null_thresholds.py::classify and scripts/181_plot_fig5_classes_null.R:
nuclear loci only (plastid NC_017609.1 excluded BEFORE the quantile thresholds are computed),
loci with NA FST/dXY/pi excluded, 25% tails, type-1 quantile (ceiling index).

The older file results/rad_locus_statistics_snvonly/rad_locus_statistics.four_models_central25_dxy.tsv
(45b output) computed thresholds with the plastid loci included, so its class lists differ slightly
(PAP-PSA 13 instead of 14 balancing-like loci; RAD00833 missing). This script writes the manuscript
classes per locus so that downstream scripts (108b --class-table, 193 annotation/GO) use the same set.

Output: results/rad_locus_classes_snvonly_manuscript/rad_locus_statistics.four_models_central25_dxy_nuclear.tsv
(all columns of the single-base locus table + four_model_class_central25_dxy) and a counts check that must
equal display_sources/figures/Fig5_observed_class_counts_check.tsv.
"""
import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results/rad_locus_statistics_snvonly/rad_locus_statistics.tsv"
OUT = ROOT / "results/rad_locus_classes_snvonly_manuscript"
CHECK = ROOT / "display_sources/figures/Fig5_observed_class_counts_check.tsv"
PLASTID = "NC_017609.1"
CLASSES = ("divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection")
T = 0.25


def qn(v, p):
    x = np.sort(np.asarray(v)); return x[max(0, math.ceil(p * len(x)) - 1)]


def classify(d):
    f, x = d.hudson_fst.values, d.dxy.values
    fl, fh, dl, dh = qn(f, T), qn(f, 1 - T), qn(x, T), qn(x, 1 - T)
    alo, ahi = qn(x, 0.5 - T / 2), qn(x, 0.5 + T / 2)
    pt = [(qn(d[k], T), qn(d[k], 1 - T)) for k in ("pi_group1", "pi_group2")]
    out = []
    for _, r in d.iterrows():
        c = "unclassified"
        for (pl, ph), k in zip(pt, ("pi_group1", "pi_group2")):
            pi, F, D = r[k], r.hudson_fst, r.dxy
            if F >= fh and D >= dh and pi <= pl: c = CLASSES[0]
            elif F >= fh and alo < D < ahi and pi <= pl: c = CLASSES[1]
            elif F >= fh and D <= dl and pi <= pl: c = CLASSES[2]
            elif F <= fl and D >= dh and pi >= ph: c = CLASSES[3]
            if c != "unclassified": break
        out.append(c)
    return out


lt = pd.read_csv(TABLE, sep="\t", na_values=["NA", ""])
lt = lt[(lt.chrom != PLASTID)].dropna(subset=["hudson_fst", "dxy", "pi_group1", "pi_group2"]).copy()
parts = []
for pair, d in lt.groupby("pair", sort=True):
    d = d.copy(); d["four_model_class_central25_dxy"] = classify(d); parts.append(d)
res = pd.concat(parts)
OUT.mkdir(parents=True, exist_ok=True)
res.to_csv(OUT / "rad_locus_statistics.four_models_central25_dxy_nuclear.tsv", sep="\t", index=False, na_rep="NA")
counts = res.groupby(["pair", "four_model_class_central25_dxy"]).size().unstack(fill_value=0)
counts.to_csv(OUT / "class_counts.tsv", sep="\t")
res[res.four_model_class_central25_dxy != "unclassified"][["pair", "locus_id", "chrom", "start", "end", "four_model_class_central25_dxy"]] \
    .sort_values(["pair", "four_model_class_central25_dxy", "locus_id"]).to_csv(OUT / "classified_loci.tsv", sep="\t", index=False)
ref = pd.read_csv(CHECK, sep="\t").set_index("pair")
if not (ref.loc[counts.index, counts.columns].values == counts.values).all():
    print(counts); print(ref); raise SystemExit("class counts do not reproduce Fig. 5 counts")
print(counts.to_string()); print("reproduces", CHECK.name)
