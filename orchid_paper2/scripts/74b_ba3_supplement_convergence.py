#!/usr/bin/env python3
"""Supplementary BA3-SNPs convergence figure and tables (code review area 07 fix, 2026-12-14).

Versioned companion to 74_summarize_ba3_chains.py. BA3 is NOT rerun. Inputs are the five
existing chains and the 74 audit tables (results/all_ld_6596/). The superseded summary in
results/pooled_five_chains/ (from summarize_ba3_chains.py: non-split R-hat and lag-1 ESS of
the concatenated chains) is not used.

Outputs (in --outdir):
  FigS_BA3_convergence.{pdf,png}
    a  LogProb trace of every chain, burn-in shaded
    b  rank-normalised split R-hat vs multi-chain bulk ESS for all 306 directions
    c  per-chain posterior medians for the largest pooled medians (chain disagreement)
  No migration map is drawn: LogProb never becomes stationary, so no direction is
  interpretable as a converged estimate.
  Table_S_BA3_directions.tsv  all 306 off-diagonal directions with diagnostics
  Table_S_BA3_chains.tsv      per-chain LogProb drift and Bayesian deviance (Meirmans 2014)
  ba3_supplement_summary.txt  the numbers quoted in the Supplement text

Convention: BA3 m[i][j] = fraction of individuals in population i (recipient) that are
migrants from population j (source).
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--run", default=str(R / "18_contemporary_migration/runs/all_ld_6596"))
ap.add_argument("--audit", default=str(R / "18_contemporary_migration/results/all_ld_6596"))
ap.add_argument("--classification", default=str(R / "18_contemporary_migration/final_18_population_classification.tsv"))
ap.add_argument("--outdir", default=str(R / "25_robustness/fix07/ba3_supplement"))
ap.add_argument("--chains", type=int, default=5)
ap.add_argument("--burnin", type=int, default=1_000_000)
ap.add_argument("--rhat", type=float, default=1.05)
ap.add_argument("--ess", type=float, default=200)
ap.add_argument("--top", type=int, default=12)
a = ap.parse_args()
run, audit, out = Path(a.run), Path(a.audit), Path(a.outdir)
out.mkdir(parents=True, exist_ok=True)

# Species palette shared with the main figures (FigS16, script 43): PAM blue, PAP vermillion, PSA green.
SPC = {"PAM": "#0072B2", "PAP": "#D55E00", "PSA": "#009E73"}
CHAIN_COLS = ["#000000", "#E69F00", "#56B4E9", "#CC79A7", "#999999"]

# ---------- traces ----------
traces = []
for c in range(1, a.chains + 1):
    f = run / f"chain_{c}/orchid_18pop_all_ld_pruned.trace.txt"
    t = pd.read_csv(f, sep="\t", usecols=["State", "LogProb"])
    if t.State.max() <= a.burnin:
        raise SystemExit(f"chain {c}: no post-burn-in samples")
    seed = re.search(r"Random seed=(\d+)", (run / f"chain_{c}/chain_{c}.out.txt").read_text(errors="replace"))
    traces.append((c, int(seed.group(1)) if seed else np.nan, t))

chain_rows = []
for c, seed, t in traces:
    post = t[t.State > a.burnin].LogProb.to_numpy()
    n = len(post); k = max(1, n // 10)
    chain_rows.append({"chain": c, "seed": seed, "n_postburn_samples": n,
                       "mean_LogProb_postburn": post.mean(),
                       "mean_LogProb_first_half": post[: n // 2].mean(), "mean_LogProb_second_half": post[n // 2:].mean(),
                       "mean_LogProb_first_10pct": post[:k].mean(), "mean_LogProb_last_10pct": post[-k:].mean(),
                       "LogProb_rise_first_to_last_10pct": post[-k:].mean() - post[:k].mean(),
                       "Bayesian_deviance_-2meanLogProb": -2 * post.mean()})
chains = pd.DataFrame(chain_rows)
chains["deviance_minus_best"] = chains["Bayesian_deviance_-2meanLogProb"] - chains["Bayesian_deviance_-2meanLogProb"].min()
chains.to_csv(out / "Table_S_BA3_chains.tsv", sep="\t", index=False, float_format="%.1f")

# ---------- directions ----------
long = pd.read_csv(audit / "pooled_migration_matrix_long.tsv", sep="\t")
diag = pd.read_csv(audit / "convergence_diagnostics.tsv", sep="\t").set_index("parameter")
cls = pd.read_csv(a.classification, sep="\t")
loc_species = {"PAM": "PAM"}
# BA3 unit species from member localities (MDA is the only PSA unit).
unit_sp = {}
for u, d in cls.groupby("primary_ba3_population"):
    sp = {"PAM"} if set(d.lineage) == {"PAM"} else ({"PSA"} if set(d.original_population) == {"MDA"} else {"PAP"})
    unit_sp[u] = sp.pop()
if len(unit_sp) != 18:
    raise SystemExit(f"expected 18 BA3 units, found {len(unit_sp)}")
self_m = long[long.is_self].set_index("recipient")["median"]
off = long[~long.is_self].copy()
if len(off) != 306:
    raise SystemExit(f"expected 306 off-diagonal directions, found {len(off)}")
off["source_species"] = off.source.map(unit_sp); off["recipient_species"] = off.recipient.map(unit_sp)
off["chain_median_range"] = off.max_chain_median - off.min_chain_median
off["passes_Rhat_ESS"] = (off.rhat_rank_split <= a.rhat) & (off.ess_bulk >= a.ess)
off["recipient_self_retention_median"] = off.recipient.map(self_m)
off["recipient_self_retention_near_2/3_bound"] = off.recipient_self_retention_median < 0.70
cols = ["source", "recipient", "source_species", "recipient_species", "median", "q025", "q975", "rhat_rank_split", "ess_bulk",
        "min_chain_median", "max_chain_median", "chain_median_range", "passes_Rhat_ESS",
        "recipient_self_retention_median", "recipient_self_retention_near_2/3_bound"]
tab = off[cols].sort_values("median", ascending=False)
tab.to_csv(out / "Table_S_BA3_directions.tsv", sep="\t", index=False, float_format="%.4g")

# ---------- figure ----------
plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(7.2, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], width_ratios=[1, 1], hspace=0.42, wspace=0.95)
ax = fig.add_subplot(gs[0, :])
for (c, seed, t), col in zip(traces, CHAIN_COLS):
    ax.plot(t.State / 1e6, t.LogProb / 1e3, lw=0.5, color=col, label=f"Run {c}")
ax.axvspan(0, a.burnin / 1e6, color="0.88", zorder=0, lw=0)
ax.text(a.burnin / 2e6, 0.04, "burn-in", transform=ax.get_xaxis_transform(), ha="center", fontsize=7, color="0.35")
ax.set_xlabel("MCMC iteration (millions)"); ax.set_ylabel("Log posterior (×10³)")
ax.set_xlim(0, max(t.State.max() for _, _, t in traces) / 1e6)
ax.legend(ncol=5, frameon=False, loc="lower right", fontsize=7, handlelength=1.2)
lp = diag.loc["LogProb"]
ax.text(0.01, 0.97, f"LogProb rank-split R-hat = {lp.rhat_rank_split:.2f}; bulk ESS = {lp.ess_bulk:.0f}",
        transform=ax.transAxes, va="top", fontsize=7)
ax.text(-0.075, 1.04, "a", transform=ax.transAxes, fontsize=12, fontweight="bold")

ax = fig.add_subplot(gs[1, 0])
ok = off.passes_Rhat_ESS
ax.scatter(off.ess_bulk[ok], off.rhat_rank_split[ok], s=8, color="0.55", lw=0, label=f"pass ({ok.sum()})")
ax.scatter(off.ess_bulk[~ok], off.rhat_rank_split[~ok], s=12, color="#CC0000", lw=0, label=f"fail ({(~ok).sum()})")
ax.axhline(a.rhat, color="k", lw=0.6, ls="--"); ax.axvline(a.ess, color="k", lw=0.6, ls="--")
ax.set_xscale("log"); ax.set_xlabel("Bulk ESS (5 runs)"); ax.set_ylabel("Rank-normalised split R-hat")
ax.legend(frameon=False, fontsize=6.5, loc="upper right")
ax.text(-0.22, 1.04, "b", transform=ax.transAxes, fontsize=12, fontweight="bold")

ax = fig.add_subplot(gs[1, 1])
ch = pd.read_csv(audit / "chain_specific_migration_summaries.tsv", sep="\t")
top = tab.head(a.top).iloc[::-1]
for y, (_, r) in enumerate(top.iterrows()):
    v = ch[(ch.source == r.source) & (ch.recipient == r.recipient)].sort_values("chain")
    ax.plot([v["median"].min(), v["median"].max()], [y, y], color="0.75", lw=1, zorder=1)
    for (_, cr), col in zip(v.iterrows(), CHAIN_COLS):
        ax.scatter(cr["median"], y, s=10, color=col, zorder=2, lw=0)
    ax.scatter(r["median"], y, marker="|", s=60, color="k", zorder=3)
ax.set_yticks(range(len(top)))
labels = ax.set_yticklabels([f"{s} → {t}" for s, t in zip(top.source, top.recipient)], fontsize=6.5)
for lab, passed in zip(labels, top.passes_Rhat_ESS):
    lab.set_color("0.1" if passed else "#CC0000")
ax.set_xlabel("Median m per run (bar: pooled)")
ax.text(-0.95, 1.04, "c", transform=ax.transAxes, fontsize=12, fontweight="bold")
fig.savefig(out / "FigS_BA3_convergence.pdf", bbox_inches="tight")
fig.savefig(out / "FigS_BA3_convergence.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------- summary ----------
robust = off[off.passes_Rhat_ESS & (off.q025 > 0.01) & (off.min_chain_median > 0.01)]
with open(out / "ba3_supplement_summary.txt", "w") as h:
    h.write(f"Chains: {a.chains}; burn-in {a.burnin}; post-burn-in samples per chain: {chains.n_postburn_samples.tolist()}\n")
    h.write(f"LogProb rank-split R-hat {lp.rhat_rank_split:.3f}; bulk ESS {lp.ess_bulk:.1f}\n")
    for _, r in chains.iterrows():
        h.write(f"run {int(r.chain)} (seed {int(r.seed)}): mean LogProb first 10% {r.mean_LogProb_first_10pct:.0f}, last 10% {r.mean_LogProb_last_10pct:.0f}, "
                f"rise {r.LogProb_rise_first_to_last_10pct:.0f}; deviance {r['Bayesian_deviance_-2meanLogProb']:.0f} (+{r.deviance_minus_best:.0f})\n")
    h.write(f"Directions passing R-hat<={a.rhat} and ESS>={a.ess:.0f}: {int(ok.sum())}/306; R-hat>{a.rhat}: {int((off.rhat_rank_split > a.rhat).sum())}; "
            f"ESS<{a.ess:.0f}: {int((off.ess_bulk < a.ess).sum())}; min ESS {off.ess_bulk.min():.1f}; max R-hat {off.rhat_rank_split.max():.3f}\n")
    h.write(f"Directions also with pooled q2.5>0.01 and every run median>0.01: {len(robust)} "
            + "; ".join(f"{r.source}->{r.recipient} (median {r['median']:.3f}, 95% CI {r.q025:.3f}-{r.q975:.3f})" for _, r in robust.iterrows()) + "\n")
    near = sorted(self_m[self_m < 0.70].round(3).items())
    h.write(f"Units with self-retention median < 0.70 (BA3 lower bound 2/3): {near}\n")
print((out / "ba3_supplement_summary.txt").read_text())
