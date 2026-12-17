#!/usr/bin/env python3
"""Is excess allele sharing (Dsuite D) directed toward the geographically closer population?

Versioned fix of 156_dsuite_geography_test.py (code review area 07, 2026-12-14).
Changes relative to 156:
  1. Species are the three real species (PAM, PAP, PSA). In 156, the subset named
     "interspecific_P3" used two classes (PAM vs PAP+PSA), so PAP-PSA comparisons were
     treated as intraspecific. Here:
       all                 every tree-consistent trio
       P3_other_species    P3 belongs to a species different from BOTH P1 and P2 (primary)
       P3_differs_any      P3 differs in species from P1 or P2 (156's definition, true species)
       legacy_156          156's definition (PAM vs PAP+PSA), kept for comparison only
  2. The permutation pool holds only the populations that occur in the analysed trios.
     In 156, populations absent from the trio file (e.g. the nine n<3 populations in the
     min3 run) also contributed coordinates to the null.
  3. The null permutes coordinates within strata (default: the three species, so the
     single PSA population keeps its coordinates). --strata lineage reproduces 156's
     PAM vs PAP+PSA strata.
  4. Writes a per-trio table (FDR q, distances, log distance ratio, subset flags) for plotting.

Dsuite p-values are two-tailed: Dsuite_utils.h computes p = 2*(1 - Phi(|D|/SE)), and in
tree mode P1/P2 are oriented so that D >= 0. BH-FDR is applied to these two-tailed p-values
over all trios in the input file.

For each trio ((P1,P2),P3,O), the population with excess sharing with P3 is P2 if D > 0,
otherwise P1. Statistics per subset:
  frac_closer_sig = fraction of FDR-significant trios whose excess-sharing population is closer to P3
  rho             = Spearman correlation between sign(D)*|f4-ratio| and log(d(P1,P3)/d(P2,P3))
p-values are one-sided (observed >= null), with (1 + #null >= obs) / (1 + n_perm).
"""
import argparse
import csv
import sys

import numpy as np
from scipy.stats import false_discovery_control, spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--trios", required=True, help="Dsuite *_tree.txt")
ap.add_argument("--meta", required=True, help="tab-separated individual table with pop, species, latitude, longitude")
ap.add_argument("--out", required=True, help="summary TSV")
ap.add_argument("--per-trio", default=None, help="optional per-trio TSV")
ap.add_argument("--perm", type=int, default=9999)
ap.add_argument("--seed", type=int, default=20261214)
ap.add_argument("--strata", choices=["species", "lineage"], default="species")
ap.add_argument("--alpha", type=float, default=0.05)
a = ap.parse_args()

REN = {"PALam": "PAL", "PALap": "PALp"}  # Dsuite population names
coords_ind, species = {}, {}
for r in csv.DictReader(open(a.meta), delimiter="\t"):
    p = REN.get(r["pop"], r["pop"])
    coords_ind.setdefault(p, []).append((float(r["latitude"]), float(r["longitude"])))
    s = r["species"]
    if s not in ("PAM", "PAP", "PSA"):
        sys.exit(f"Unknown species {s!r} for population {p}")
    if species.setdefault(p, s) != s:
        sys.exit(f"Population {p} mixes species")
coords_all = {p: np.mean(v, axis=0) for p, v in coords_ind.items()}

rows = [r for r in csv.DictReader(open(a.trios), delimiter="\t") if "Outgroup" not in (r["P1"], r["P2"], r["P3"])]
if not rows:
    sys.exit("No trios read")
P1 = [r["P1"] for r in rows]; P2 = [r["P2"] for r in rows]; P3 = [r["P3"] for r in rows]
analysed = sorted(set(P1) | set(P2) | set(P3))
missing = [p for p in analysed if p not in coords_all]
if missing:
    sys.exit(f"Populations without coordinates: {missing}")

pv = np.array([max(float(r["p-value"]), 1e-300) for r in rows])
q = false_discovery_control(pv)
D = np.array([float(r["Dstatistic"]) for r in rows])
f4 = np.array([float(r["f4-ratio"]) for r in rows])
sig = q < a.alpha

sp1 = np.array([species[x] for x in P1]); sp2 = np.array([species[x] for x in P2]); sp3 = np.array([species[x] for x in P3])
lin = lambda s: np.where(s == "PAM", "PAM", "PAPPSA")
subsets = {
    "all": np.ones(len(rows), bool),
    "P3_other_species": (sp3 != sp1) & (sp3 != sp2),
    "P3_differs_any": (sp3 != sp1) | (sp3 != sp2),
    "legacy_156": (lin(sp3) != lin(sp1)) | (lin(sp3) != lin(sp2)),
}

idx = {x: i for i, x in enumerate(analysed)}
i1 = np.array([idx[x] for x in P1]); i2 = np.array([idx[x] for x in P2]); i3 = np.array([idx[x] for x in P3])
base = np.array([coords_all[x] for x in analysed])  # (lat, lon), analysed populations only


def dmat(c):
    la, lo = np.radians(c[:, 0]), np.radians(c[:, 1])
    h = np.sin((la[:, None] - la[None, :]) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la[None, :]) * np.sin((lo[:, None] - lo[None, :]) / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(np.clip(h, 0, 1))) + 1.0  # +1 km as in 156 (co-located populations)


signed = np.sign(D) * np.abs(f4)


def stats(c):
    M = dmat(c); d1 = M[i1, i3]; d2 = M[i2, i3]
    closer = np.where(D > 0, d2 < d1, d1 < d2)
    lr = np.log(d1 / d2)
    out = {}
    for name, m in subsets.items():
        s = sig & m
        rho = spearmanr(signed[m], lr[m]).statistic if m.sum() > 2 else np.nan
        out[name] = (closer[s].mean() if s.sum() else np.nan, rho, int(s.sum()), int(m.sum()))
    return out, d1, d2, lr


obs, d1, d2, lr = stats(base)
strata_of = (lambda p: species[p]) if a.strata == "species" else (lambda p: "PAM" if species[p] == "PAM" else "PAPPSA")
groups = {}
for x in analysed:
    groups.setdefault(strata_of(x), []).append(idx[x])
rng = np.random.default_rng(a.seed)
null = {k: ([], []) for k in obs}
for _ in range(a.perm):
    c = base.copy()
    for members in groups.values():
        c[members] = base[rng.permutation(members)]
    s, *_ = stats(c)
    for k in obs:
        null[k][0].append(s[k][0]); null[k][1].append(s[k][1])

with open(a.out, "w") as f:
    f.write("subset\tn_trios\tn_sig_FDR05\tfrac_sig_excess_toward_closer\tnull_mean_frac\tp_frac(one-sided)"
            "\tspearman_rho\tnull_mean_rho\tp_rho(one-sided)\tn_pops_analysed\tstrata\tn_perm\n")
    for k, (fr, rho, ns, nt) in obs.items():
        nf, nr = np.array(null[k][0], float), np.array(null[k][1], float)
        pf = (1 + np.sum(nf[~np.isnan(nf)] >= fr)) / (1 + np.sum(~np.isnan(nf))) if not np.isnan(fr) else np.nan
        pr = (1 + np.sum(nr >= rho)) / (1 + len(nr))
        f.write(f"{k}\t{nt}\t{ns}\t{fr:.3f}\t{np.nanmean(nf):.3f}\t{pf:.4f}\t{rho:.3f}\t{np.nanmean(nr):.3f}\t{pr:.4f}"
                f"\t{len(analysed)}\t{a.strata}\t{a.perm}\n")

if a.per_trio:
    with open(a.per_trio, "w") as f:
        f.write("P1\tP2\tP3\tsp1\tsp2\tsp3\tD\tf4_ratio\tp_two_tailed\tq_BH\tsig_FDR05\td13_km\td23_km\tlog_d13_over_d23\t"
                + "\t".join(subsets) + "\n")
        for k in range(len(rows)):
            f.write("\t".join(map(str, [P1[k], P2[k], P3[k], sp1[k], sp2[k], sp3[k], D[k], f4[k], pv[k], q[k], int(sig[k]),
                                        round(d1[k] - 1, 3), round(d2[k] - 1, 3), lr[k]] + [int(subsets[s][k]) for s in subsets])) + "\n")
print(open(a.out).read())
