#!/usr/bin/env python3
"""Posterior tree summaries and calibration tanglegram for a finalized BEAST run.

Generalised replacement for 106_postprocess_rad_beast_unconstrained.py (review area 02, F2, F5).
* Each merged tree's chain comes from <scenario>_merged_tree_index.tsv, written by 104b. 106
  instead assumed 3 equal-sized chains (nt//3).
* Lineage groups come from a TSV, not from tip sets written into the code.
* Tanglegram (FigS7-type): each tree carries its own tip labels, a grey line joins the two copies
  of each tip, and the two calibrations are labelled. In 106 the labels sat midway between the
  trees, so the MDA label was hidden.

Outputs (in --out-dir, prefix --prefix):
  <prefix>_<s>_100_posterior_full.newick / _ingroup.newick  evenly spaced post-burn-in trees
  <prefix>_<s>_mcc_ingroup.newick
  <prefix>_lineage_monophyly_frequencies.tsv               pooled + per chain
  <prefix>_topology_agreement_by_chain.tsv                 majority-clade Jaccard, all chain pairs
  <prefix>_clade_frequencies.tsv                           all clades, per scenario
  <prefix>_tanglegram.{pdf,png}                            if two scenarios are given
"""
import argparse, io, itertools, re, sys
from collections import Counter
from pathlib import Path
import numpy as np, pandas as pd
from Bio import Phylo
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--summary-dir", required=True, type=Path)
ap.add_argument("--scenarios", nargs="+", required=True)
ap.add_argument("--scenario-labels", nargs="+")
ap.add_argument("--mcc-template", default="{dir}/{scenario}_mcc_ca.tree")
ap.add_argument("--lineages", required=True, type=Path)
ap.add_argument("--palette", required=True, type=Path)
ap.add_argument("--outgroup", required=True)
ap.add_argument("--groups", nargs="*", default=[],
                help="extra lineage unions, e.g. PAP_PSA=PAP,PSA (each lineage is always tested)")
ap.add_argument("--n-sample", type=int, default=100)
ap.add_argument("--clade-every", type=int, default=1, help="use every k-th tree for clade frequencies")
ap.add_argument("--out-dir", required=True, type=Path)
ap.add_argument("--prefix", required=True)
a = ap.parse_args()
a.out_dir.mkdir(parents=True, exist_ok=True)
labels = a.scenario_labels or [s.capitalize() for s in a.scenarios]
LIN = dict(pd.read_csv(a.lineages, sep="\t")[["taxon", "lineage"]].values)
PAL = dict(pd.read_csv(a.palette, sep="\t")[["lineage", "colour"]].values)


def die(m):
    sys.exit("ERROR: " + m)


def translation(path):
    out, on = {}, False
    for line in open(path):
        if line.strip().lower() == "translate":
            on = True
            continue
        if on:
            m = re.match(r"\s*(\d+)\s+([^,;]+)", line)
            if m:
                out[m.group(1)] = m.group(2).strip()
            if ";" in line:
                break
    return out


def newick_named(line, tr):
    s = line.split("=", 1)[1].strip()
    s = re.sub(r"\[[^\]]*\]", "", s)
    return re.sub(r"(?<=[(,])(\d+)(?=[:,)])", lambda m: tr[m.group(1)], s)


def clades(nw):
    """Set of frozensets of tip names for every internal node (topology only)."""
    stack, out, tok = [[]], set(), ""
    i = 0
    while i < len(nw):
        ch = nw[i]
        if ch == "(":
            stack.append([])
        elif ch in ",)":
            if tok:
                stack[-1].append(tok); tok = ""
            if ch == ")":
                grp = stack.pop()
                fs = frozenset(grp)
                out.add(fs)
                stack[-1].extend(grp)
        elif ch == ":":
            j = i + 1
            while j < len(nw) and nw[j] not in ",);":
                j += 1
            i = j - 1
        elif ch == ";":
            break
        elif not ch.isspace():
            tok += ch
        i += 1
    return out


groups = {l: {t for t, v in LIN.items() if v == l} for l in sorted(set(LIN.values())) if l != LIN.get(a.outgroup)}
for g in a.groups:
    name, members = g.split("=")
    groups[name] = {t for t, v in LIN.items() if v in members.split(",")}
mono_rows, agree_rows, freq = [], [], {}
for s in a.scenarios:
    merged = a.summary_dir / f"{s}_merged_postburn.trees"
    idx = pd.read_csv(a.summary_dir / f"{s}_merged_tree_index.tsv", sep="\t")
    tr = translation(merged)
    if set(tr.values()) - set(LIN):
        die(f"tips missing from {a.lineages}: {set(tr.values()) - set(LIN)}")
    lines = (l for l in open(merged) if l.startswith("tree STATE_"))
    nt = len(idx)
    pick = set(np.linspace(0, nt - 1, a.n_sample, dtype=int))
    chains = sorted(idx.chain.unique())
    mono = {c: Counter() for c in chains}
    ntree = Counter()
    cl_by_chain = {c: Counter() for c in chains}
    cl_all = Counter(); n_cl = 0
    sample = []
    i = -1
    for i, l in enumerate(lines):
        if i >= nt:
            die(f"{merged} has more trees than its index")
        c = int(idx.chain.iat[i])
        nw = newick_named(l, tr)
        cs = clades(nw)
        ntree[c] += 1
        for g, members in groups.items():
            mono[c][g] += frozenset(members) in cs
        if i % a.clade_every == 0:
            for k in cs:
                cl_by_chain[c][k] += 1; cl_all[k] += 1
            n_cl += 1
        if i in pick:
            sample.append(nw)
    if i + 1 != nt:
        die(f"{merged}: {i+1} trees but index lists {nt}")
    for c in chains:
        mono_rows.append(dict(scenario=s, chain=c, trees=ntree[c], **{f"{g}_monophyly_frequency": mono[c][g] / ntree[c] for g in groups}))
    mono_rows.append(dict(scenario=s, chain="pooled", trees=nt,
                          **{f"{g}_monophyly_frequency": sum(mono[c][g] for c in chains) / nt for g in groups}))
    nb = {c: sum(1 for j in range(0, nt, a.clade_every) if idx.chain.iat[j] == c) for c in chains}
    maj = {c: {k for k, v in cl_by_chain[c].items() if v / nb[c] >= .5} for c in chains}
    for x, y in itertools.combinations(chains, 2):
        agree_rows.append(dict(scenario=s, chain_a=x, chain_b=y, majority_clades_a=len(maj[x]), majority_clades_b=len(maj[y]),
                               majority_clade_jaccard=len(maj[x] & maj[y]) / len(maj[x] | maj[y])))
    freq[s] = {k: v / n_cl for k, v in cl_all.items()}
    with open(a.out_dir / f"{a.prefix}_{s}_{a.n_sample}_posterior_full.newick", "w") as f1, \
         open(a.out_dir / f"{a.prefix}_{s}_{a.n_sample}_posterior_ingroup.newick", "w") as f2:
        for nw in sample:
            f1.write(nw + "\n")
            t = Phylo.read(io.StringIO(nw), "newick"); t.prune(a.outgroup); Phylo.write(t, f2, "newick")
    print(s, "trees", nt, "chains", chains)
pd.DataFrame(mono_rows).to_csv(a.out_dir / f"{a.prefix}_lineage_monophyly_frequencies.tsv", sep="\t", index=False)
pd.DataFrame(agree_rows).to_csv(a.out_dir / f"{a.prefix}_topology_agreement_by_chain.tsv", sep="\t", index=False)
keys = set().union(*[set(v) for v in freq.values()])
pd.DataFrame([dict(n_descendants=len(k), descendants=",".join(sorted(k)), **{f"{s}_frequency": freq[s].get(k, 0) for s in a.scenarios})
              for k in sorted(keys, key=lambda k: (len(k), sorted(k)))]).to_csv(
    a.out_dir / f"{a.prefix}_clade_frequencies.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- MCC + tanglegram
def read_mcc(s):
    p = Path(a.mcc_template.format(dir=a.summary_dir, scenario=s))
    if not p.exists():
        die(f"missing {p}")
    raw = next(l for l in open(p) if l.startswith("tree "))
    return Phylo.read(io.StringIO(newick_named(raw, translation(p))), "newick")


mcc = {s: read_mcc(s) for s in a.scenarios}
for s, t in mcc.items():
    u = Phylo.read(io.StringIO(t.format("newick")), "newick"); u.prune(a.outgroup)
    Phylo.write(u, a.out_dir / f"{a.prefix}_{s}_mcc_ingroup.newick", "newick")

if len(a.scenarios) == 2:
    L, R = (mcc[s] for s in a.scenarios)

    def coords(t):
        order = [q.name for q in t.get_terminals()]
        y = {n: len(order) - i for i, n in enumerate(order)}

        def yf(c):
            return y[c.name] if c.is_terminal() else sum(yf(x) for x in c.clades) / len(c.clades)
        d = t.depths(); H = max(d[q] for q in t.get_terminals())
        return order, y, yf, {c: H - d[c] for c in d}, H
    lo, yl, fl, al, hl = coords(L)
    ro, yr, fr, ar, hr = coords(R)
    H = max(hl, hr)
    gap = 0.55 * H  # room for labels + connectors between the trees
    fig, ax = plt.subplots(figsize=(15, 11))

    def half(t, age, yf, side):
        def x(c):
            return side * (gap + age[c])

        def rec(c):
            if not c.clades:
                return
            ys = [yf(q) for q in c.clades]
            ax.plot([x(c)] * 2, [min(ys), max(ys)], c="black", lw=.9)
            for q in c.clades:
                ax.plot([x(q), x(c)], [yf(q)] * 2, c="black", lw=.9); rec(q)
        rec(t.root)
    half(L, al, fl, -1); half(R, ar, fr, 1)
    for n in lo:
        col = PAL[LIN[n]]
        ax.text(-gap + 0.02 * H, yl[n], n, ha="left", va="center", fontsize=8.5, color=col, fontweight="bold")
        ax.text(gap - 0.02 * H, yr[n], n, ha="right", va="center", fontsize=8.5, color=col, fontweight="bold")
        ax.plot([-gap + 0.17 * H, gap - 0.17 * H], [yl[n], yr[n]], c=col, alpha=.6, lw=.9)
    ax.text(-gap - H / 2, len(lo) + 1.2, f"{labels[0]} calibration", ha="center", fontsize=12)
    ax.text(gap + H / 2, len(lo) + 1.2, f"{labels[1]} calibration", ha="center", fontsize=12)
    present = [l for l in PAL if l in set(LIN[n] for n in lo)]
    ax.legend(handles=[Patch(facecolor=PAL[l], label=l) for l in present], loc="lower center", ncol=len(present), frameon=False)
    ax.set_xlim(-gap - H * 1.03, gap + H * 1.03); ax.set_ylim(-0.5, len(lo) + 2); ax.axis("off")
    fig.tight_layout()
    for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(a.out_dir / f"{a.prefix}_tanglegram.{ext}", bbox_inches="tight", **kw)
    plt.close(fig)
print("wrote", a.out_dir)
