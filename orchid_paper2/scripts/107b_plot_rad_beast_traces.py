#!/usr/bin/env python3
"""Trace and marginal-density panels for any number of chains (FigS3-type).

Generalised replacement for 107_plot_unconstrained_chain_diagnostics.py (review area 02, F2).
107 hard-coded 3 chains, 3 colours and '6M burn-in'. Here the chains, parameters and burn-in
come from the files written by 104b (<scenario>_chainN_postburn.log, <scenario>_chain_summary.tsv).
Output: <prefix>_trace_density.{pdf,png}, with one lettered block per scenario.
"""
import argparse, sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--summary-dir", required=True, type=Path)
ap.add_argument("--scenarios", nargs="+", required=True)
ap.add_argument("--scenario-labels", nargs="+")
ap.add_argument("--params", nargs="+", default=["posterior=Posterior", "clockRate=Clock rate (subst./site/Myr)",
                "ucldStdev=Relaxed-clock SD", "treeHeight=Outgroup–ingroup root age (Ma)",
                "mrca.age(ingroupTaxa)=29-tip ingroup crown age (Ma)"], help="column=label")
ap.add_argument("--out-dir", required=True, type=Path)
ap.add_argument("--prefix", required=True)
a = ap.parse_args()
a.out_dir.mkdir(parents=True, exist_ok=True)
labels = a.scenario_labels or [s.capitalize() for s in a.scenarios]
PARAM = [p.split("=", 1) for p in a.params]
CHAIN_COLS = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"]

nP, nS = len(PARAM), len(a.scenarios)
fig, axs = plt.subplots(nP * nS, 2, figsize=(13, 2.4 * nP * nS), squeeze=False)
for si, s in enumerate(a.scenarios):
    cs = pd.read_csv(a.summary_dir / f"{s}_chain_summary.tsv", sep="\t")
    chains = list(cs.chain)
    if len(chains) > len(CHAIN_COLS):
        sys.exit("ERROR: more chains than colours")
    frames = {c: pd.read_csv(a.summary_dir / f"{s}_chain{c}_postburn.log", sep="\t") for c in chains}
    burn = sorted(set((cs.burnin_state / 1e6).round(2)))
    burn_txt = f"{burn[0]:g}M" if len(burn) == 1 else f"{min(burn):g}–{max(burn):g}M"
    for r, (p, lab) in enumerate(PARAM):
        row = si * nP + r
        for k, c in enumerate(chains):
            x = frames[c]
            if p not in x:
                sys.exit(f"ERROR: {p} not in chain {c} log")
            axs[row, 0].plot(x.Sample / 1e6, x[p], lw=.4, alpha=.7, color=CHAIN_COLS[k], label=f"Chain {c}")
            axs[row, 1].hist(x[p], bins=55, density=True, histtype="step", lw=1.1, color=CHAIN_COLS[k], label=f"Chain {c}")
        axs[row, 0].set_ylabel(lab, fontsize=9)
        for j in (0, 1):
            axs[row, j].grid(alpha=.2)
        if r == 0:
            axs[row, 0].text(-0.12, 1.08, chr(97 + si), transform=axs[row, 0].transAxes, fontsize=15, fontweight="bold")
            axs[row, 0].text(0.0, 1.08, f"{labels[si]} calibration; {len(chains)} chains; burn-in {burn_txt} states per chain",
                             transform=axs[row, 0].transAxes, fontsize=11)
            axs[row, 1].legend(ncol=len(chains), fontsize=7, loc="upper right")
        if r == nP - 1:
            axs[row, 0].set_xlabel("State (millions, after burn-in)")
            axs[row, 1].set_xlabel("Posterior value")
fig.tight_layout()
fig.savefig(a.out_dir / f"{a.prefix}_trace_density.pdf")
fig.savefig(a.out_dir / f"{a.prefix}_trace_density.png", dpi=250)
print("wrote", a.out_dir)
