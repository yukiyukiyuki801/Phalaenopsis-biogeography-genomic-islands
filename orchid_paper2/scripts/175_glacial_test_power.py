#!/usr/bin/env python3
"""Power of the node-age vs glacial-stage test (111b, LR04 MIS classes, local W = 100 kyr null).

Question: if lineage splits really were concentrated in glacial stages, how often would 111b detect
it, given the observed dating uncertainty?

Alternative generated from the 111b posterior node-age table (tables/posterior_node_ages_v2.tsv):
  * node ages in each posterior tree are ranked (rank r = r-th youngest node); the "true" age of
    rank r is the median across trees of the r-th youngest age;
  * a fraction q of nodes (random each replicate) is moved to the nearest year in a glacial
    stage (LR04 even MIS); the rest keep their true age (whose glacial share is ~background);
  * dating error: tree t's r-th age minus the rank-r median (observed error structure, preserved
    across nodes within a tree) is added back -> simulated posterior;
  * the 111b statistic (mean over trees of glacial fraction) is compared with the 111b local null
    (one common lag U{-W..W} per null replicate, reflection at 0 and record end) -> one-sided p.
Power = fraction of replicates with p < alpha.  "no_error" runs set the error to 0 (one tree).
q = 0 gives the false-positive rate.
Usage: 175_glacial_test_power.py TABLES_DIR OUT_TSV [n_rep] [n_null]
"""
import sys
import numpy as np
import pandas as pd

tabdir, out = sys.argv[1], sys.argv[2]
n_rep = int(sys.argv[3]) if len(sys.argv) > 3 else 500
n_null = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
W, ALPHA = 100, 0.05
rng = np.random.default_rng(20261215)

grid = pd.read_csv(f"{tabdir}/climate_grid_classified_v2.tsv", sep="\t")
glac = (grid["lr04_mis"] == "Glacial").to_numpy()
top = len(glac) - 1
gidx = np.flatnonzero(glac)


def nearest_glacial(a):
    j = np.searchsorted(gidx, a)
    lo = gidx[np.clip(j - 1, 0, len(gidx) - 1)]; hi = gidx[np.clip(j, 0, len(gidx) - 1)]
    return np.where(np.abs(a - lo) <= np.abs(hi - a), lo, hi)


def reflect(x):
    x = np.abs(x)
    return np.where(x > top, 2 * top - x, x)


def test_p(ages):  # ages: (n_trees, n_nodes) integer kyr
    obs = glac[ages].mean()
    lags = rng.integers(-W, W + 1, size=n_null)
    null = np.array([glac[reflect(ages + s)].mean() for s in lags])
    return (1 + np.sum(null >= obs)) / (n_null + 1)


post = pd.read_csv(f"{tabdir}/posterior_node_ages_v2.tsv", sep="\t")
post = post[post.within_record]
rows = []
for cal, d in post.groupby("calibration"):
    n_nodes = d.groupby("tree").size().min()
    A = np.vstack([np.sort(g.age_kyr.to_numpy())[:n_nodes] for _, g in d.groupby("tree")])
    true = np.median(A, axis=0)
    err = A - true[None, :]
    hpd_width = np.percentile(A, 97.5, axis=0) - np.percentile(A, 2.5, axis=0)
    for q in (0.0, 0.25, 0.5, 0.75, 1.0):
        for mode in ("posterior_error", "no_error"):
            hits = 0
            for _ in range(n_rep):
                t = true.copy()
                mv = rng.random(n_nodes) < q
                t[mv] = nearest_glacial(np.rint(t[mv]).astype(int))
                if mode == "no_error":
                    ages = np.rint(t)[None, :]
                else:
                    ages = np.rint(t[None, :] + err)
                ages = np.clip(ages, 0, top).astype(int)
                hits += test_p(ages) < ALPHA
            rows.append(dict(calibration=cal, q_moved_to_glacial=q, mode=mode, n_rep=n_rep,
                             n_null=n_null, n_nodes=n_nodes, n_trees=A.shape[0],
                             median_95pct_age_range_kyr=float(np.median(hpd_width)),
                             power_or_fpr=hits / n_rep))
            print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
