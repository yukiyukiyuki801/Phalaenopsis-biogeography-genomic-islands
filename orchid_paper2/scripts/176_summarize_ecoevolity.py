#!/usr/bin/env python3
"""Summarize ecoevolity runs (28_ecoevolity/runs/<config>/chainN-<config>-state-run-1.log).

Following Oaks, Siler & Brown (2019): first 101 samples of each chain discarded; convergence by
PSRF (Gelman-Rubin) and ESS (Geyer initial positive sequence) for log likelihood and continuous
parameters; posterior of the number of divergence events and Bayes factor against its prior
(prior from dpprobs-calibrated Dirichlet process, estimated from 1,000,000 draws of the gamma
concentration prior by simulating the Chinese restaurant process); posterior probability that each
two comparisons share a divergence (co-assignment); MAP event model; divergence times (root_height,
substitutions per site) as median and 95% equal-tailed interval.
Outputs to 28_ecoevolity/summary/.
"""
import os
import re, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2/28_ecoevolity")
OUT = R / "summary"; OUT.mkdir(exist_ok=True)
BURN = 101
PAIRS = pd.read_csv(R / "population_pairs.tsv", sep="\t")
LABEL = {r.pop1: r.pair for r in PAIRS.itertuples()}          # ecoevolity names a comparison by its first pop
BRIDGE = {r.pair: r.lgm_land_bridge for r in PAIRS.itertuples()}
DP = {"main": (1.1, 96.555), "time0005": (1.1, 96.555), "time01": (1.1, 96.555),
      "dpmean": (1.5, 2.201), "dpone": (0.5, 1.18601)}


def ess(x):
    x = np.asarray(x, float); n = len(x); x = x - x.mean()
    if x.var() == 0: return float(n)
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n] / (x.var() * n)
    s, k = 0.0, 1
    while k + 1 < n:
        p = ac[k] + ac[k + 1]
        if p <= 0: break
        s += p; k += 2
    return n / (1 + 2 * s)


def psrf(chains):
    m = len(chains); n = min(len(c) for c in chains); c = np.array([x[:n] for x in chains])
    B = n * c.mean(1).var(ddof=1); Wv = c.var(1, ddof=1).mean()
    if Wv == 0: return 1.0
    return float(np.sqrt(((n - 1) / n * Wv + B / n) / Wv))


def prior_k(shape, scale, ncomp, ndraw=1_000_000, seed=1):
    rng = np.random.default_rng(seed); a = rng.gamma(shape, scale, ndraw)
    k = np.ones(ndraw, int)
    for i in range(1, ncomp):                      # CRP: new table with prob a/(a+i)
        k += rng.random(ndraw) < a / (a + i)
    return np.bincount(k, minlength=ncomp + 1)[1:] / ndraw


conv_rows, k_rows, t_rows, model_rows = [], [], [], []
cop = {}
for cdir in sorted((R / "runs").iterdir()):
    cfg = cdir.name
    logs = sorted(cdir.glob(f"chain*-{cfg}-state-run-1.log"))
    if not logs: continue
    ch = [pd.read_csv(f, sep="\t").iloc[BURN:] for f in logs]
    d = pd.concat(ch, ignore_index=True)
    idx_cols = [c for c in d.columns if c.startswith("root_height_index_")]
    comps = [c.replace("root_height_index_", "") for c in idx_cols]
    names = [LABEL[c] for c in comps]
    cont = ["ln_likelihood", "concentration"] + [c for c in d.columns if re.match(r"(root_height|pop_size)_", c)
                                                and not c.startswith("root_height_index")]
    for c in cont:
        conv_rows.append(dict(config=cfg, parameter=c, psrf=psrf([x[c].to_numpy() for x in ch]),
                              ess=sum(ess(x[c]) for x in ch)))
    # number of events
    nc = len(comps); post = np.bincount(d.number_of_events, minlength=nc + 1)[1:] / len(d)
    pri = prior_k(*DP[cfg], nc)
    for k in range(1, nc + 1):
        po, pr = post[k - 1], pri[k - 1]
        bf = (po / (1 - po)) / (pr / (1 - pr)) if 0 < po < 1 and 0 < pr < 1 else np.nan
        k_rows.append(dict(config=cfg, n_events=k, posterior=po, prior=pr, bayes_factor=bf,
                           n_samples=len(d), n_chains=len(ch)))
    # co-assignment
    I = d[idx_cols].to_numpy()
    M = np.array([[np.mean(I[:, a] == I[:, b]) for b in range(nc)] for a in range(nc)])
    cop[cfg] = pd.DataFrame(M, index=names, columns=names)
    # event models (canonical partition strings)
    def canon(row):
        seen = {}; return "".join(str(seen.setdefault(v, len(seen))) for v in row)
    parts = pd.Series([canon(r) for r in I]).value_counts(normalize=True)
    for m, p in parts.head(10).items():
        groups = {}
        for nm, g in zip(names, m): groups.setdefault(g, []).append(nm)
        model_rows.append(dict(config=cfg, model=m, posterior=p,
                               grouping=" | ".join("+".join(v) for v in groups.values())))
    for c, nm in zip(comps, names):
        x = d[f"root_height_{c}"]
        t_rows.append(dict(config=cfg, pair=nm, lgm_land_bridge=BRIDGE[nm], tau_median=x.median(),
                           tau_q025=x.quantile(0.025), tau_q975=x.quantile(0.975)))

conv = pd.DataFrame(conv_rows); conv.to_csv(OUT / "convergence.tsv", sep="\t", index=False)
pd.DataFrame(k_rows).to_csv(OUT / "number_of_events.tsv", sep="\t", index=False)
pd.DataFrame(t_rows).to_csv(OUT / "divergence_times.tsv", sep="\t", index=False)
pd.DataFrame(model_rows).to_csv(OUT / "top_event_models.tsv", sep="\t", index=False)
for cfg, M in cop.items(): M.round(3).to_csv(OUT / f"coassignment_{cfg}.tsv", sep="\t")
print(conv.groupby("config").agg(max_psrf=("psrf", "max"), min_ess=("ess", "min")).round(3))
