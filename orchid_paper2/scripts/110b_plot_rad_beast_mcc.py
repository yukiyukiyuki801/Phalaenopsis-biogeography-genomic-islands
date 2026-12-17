#!/usr/bin/env python3
"""MCC chronograms with node-age intervals, posterior support and tree clouds (+ node table).

Generalised and corrected replacement for 110_replot_unconstrained_like_old_trees.py
(review area 02, F1). The bug in 110: node comments begin with '&', so the regex
'(?:^|,)CAheight_95%_HPD=' never matched the first annotation. Every interval therefore came
from the clade-conditional 'height_95%_HPD', while the median came from 'CAheight_median'.
This version parses the whole annotation block and uses ONE summary for both the point and the
interval (default: common-ancestor median + common-ancestor 95% HPD). If the requested keys
are missing, it fails instead of falling back silently. The node table reports both summaries.

Outputs (in --out-dir, prefix --prefix):
  <prefix>_<scenario>_node_ages_support_hpd.tsv
  <prefix>_mcc_node_ages_hpd.{pdf,png}      panels a,b,... = scenarios (FigS4-type)
  <prefix>_mcc_node_support.{pdf,png}       (FigS6-type)
  <prefix>_posterior_tree_cloud.{pdf,png}   (FigS5-type; only if --cloud-template is given)
"""
import argparse, io, re, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from Bio import Phylo
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--summary-dir", required=True, type=Path)
ap.add_argument("--scenarios", nargs="+", required=True)
ap.add_argument("--scenario-labels", nargs="+", help="display names, same order as --scenarios")
ap.add_argument("--mcc-template", default="{dir}/{scenario}_mcc_ca.tree")
ap.add_argument("--cloud-template", default=None, help="e.g. {dir}/{scenario}_100_posterior_full.newick")
ap.add_argument("--age-summary", choices=["ca", "height"], default="ca",
                help="ca = CAheight_median + CAheight_95%%_HPD; height = clade-conditional height_median + height_95%%_HPD")
ap.add_argument("--lineages", required=True, type=Path, help="TSV taxon<TAB>lineage")
ap.add_argument("--palette", required=True, type=Path, help="TSV lineage<TAB>colour")
ap.add_argument("--out-dir", required=True, type=Path)
ap.add_argument("--prefix", required=True)
a = ap.parse_args()
a.out_dir.mkdir(parents=True, exist_ok=True)
labels = a.scenario_labels or [s.capitalize() for s in a.scenarios]
if len(labels) != len(a.scenarios):
    sys.exit("ERROR: --scenario-labels must match --scenarios")

LIN = dict(pd.read_csv(a.lineages, sep="\t")[["taxon", "lineage"]].values)
PAL = dict(pd.read_csv(a.palette, sep="\t")[["lineage", "colour"]].values)
missing = set(LIN.values()) - set(PAL)
if missing:
    sys.exit(f"ERROR: palette lacks colours for {missing}")
EPOCHS = [("Holocene", 0.0, 0.0117, "#FFF3B0"), ("Pleistocene", 0.0117, 2.58, "#CFE8F3"),
          ("Pliocene", 2.58, 5.333, "#F6C28B"), ("Miocene", 5.333, 23.03, "#F4A6A6")]
KEYS = {"ca": ("CAheight_median", "CAheight_95%_HPD"), "height": ("height_median", "height_95%_HPD")}


def colour(name):
    if name not in LIN:
        sys.exit(f"ERROR: tip {name} not in {a.lineages}")
    return PAL[LIN[name]]


def parse_annotations(comment):
    """'&k=v,k2={a,b},...' -> dict; commas inside braces are kept."""
    s = (comment or "").strip()
    if s.startswith("&"):
        s = s[1:]
    out, depth, cur = {}, 0, ""
    parts = []
    for ch in s:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur); cur = ""
        else:
            cur += ch
    if cur:
        parts.append(cur)
    for p in parts:
        if "=" not in p:
            continue
        k, v = p.split("=", 1)
        v = v.strip()
        if v.startswith("{"):
            out[k.strip()] = tuple(float(z) for z in v.strip("{}").split(","))
        else:
            try:
                out[k.strip()] = float(v)
            except ValueError:
                out[k.strip()] = v
    return out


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


def read_mcc(path):
    if not path.exists():
        sys.exit(f"ERROR: missing MCC tree {path}")
    tr = translation(path)
    raw = next(l for l in open(path) if l.startswith("tree "))
    t = Phylo.read(io.StringIO(re.sub(r"^\[&R\]\s*", "", raw.split("=", 1)[1].strip())), "newick")
    for q in t.get_terminals():
        q.name = tr.get(q.name, q.name)
    return t


def key(c):
    return frozenset(q.name for q in c.get_terminals())


def layout(t):
    order = [q.name for q in t.get_terminals()]
    y = {n: len(order) - i for i, n in enumerate(order)}

    def ypos(c):
        return y[c.name] if c.is_terminal() else sum(ypos(x) for x in c.clades) / len(c.clades)
    dep = t.depths()
    H = max(dep[q] for q in t.get_terminals())
    return order, y, ypos, {c: H - dep[c] for c in dep}, H


def node_table(t):
    _, _, _, age, _ = layout(t)
    mk, hk = KEYS[a.age_summary]
    rows = []
    for i, c in enumerate(t.get_nonterminals(order="preorder")):
        d = parse_annotations(c.comment)
        if mk not in d or hk not in d:
            sys.exit(f"ERROR: node {i+1} lacks {mk}/{hk}; is this the right MCC file for --age-summary {a.age_summary}?")
        root = len(key(c)) == len(t.get_terminals())
        post = d.get("posterior", 1.0 if root else None)
        if post is None:
            sys.exit(f"ERROR: non-root node {i+1} lacks posterior")
        rows.append(dict(node=f"N{i+1}", n_descendants=len(key(c)), descendants=",".join(sorted(key(c))),
                         posterior=post, mcc_branch_height=age[c],
                         plot_age_summary=a.age_summary, median_age=d[mk], hpd95_low=d[hk][0], hpd95_high=d[hk][1],
                         CAheight_median=d.get("CAheight_median"), CAheight_mean=d.get("CAheight_mean"),
                         CAheight_hpd95_low=d.get("CAheight_95%_HPD", (None, None))[0],
                         CAheight_hpd95_high=d.get("CAheight_95%_HPD", (None, None))[1],
                         clade_height_median=d.get("height_median"),
                         clade_height_hpd95_low=d.get("height_95%_HPD", (None, None))[0],
                         clade_height_hpd95_high=d.get("height_95%_HPD", (None, None))[1]))
    return pd.DataFrame(rows)


def draw_base(ax, t, max_age, tipsize=9.2):
    order, y, ypos, age, _ = layout(t)
    by, bh = len(order) + 0.70, 0.62
    for lab, s0, e0, col in EPOCHS:
        if s0 >= max_age:
            continue
        e0 = min(e0, max_age)
        ax.add_patch(Rectangle((s0, by), e0 - s0, bh, facecolor=col, edgecolor="white", lw=1, zorder=0))
        if e0 - s0 >= 0.35:
            ax.text((s0 + e0) / 2, by + bh / 2, lab, ha="center", va="center", fontsize=9, weight="bold")

    def rec(c):
        if not c.clades:
            return
        ys = [ypos(x) for x in c.clades]
        ax.plot([age[c]] * 2, [min(ys), max(ys)], color="#222222", lw=1.05)
        for x in c.clades:
            ax.plot([age[c], age[x]], [ypos(x)] * 2, color="#222222", lw=1.05)
            rec(x)
    rec(t.root)
    for q in t.get_terminals():
        ax.text(-max_age * 0.020, y[q.name], q.name, ha="left", va="center", fontsize=tipsize,
                fontweight="bold", color=colour(q.name))
    ax.set_xlim(max_age * 1.04, -max_age * 0.16)
    ax.set_ylim(0.25, by + bh + 0.55)
    ax.set_yticks([])
    ax.set_xlabel("Time before present (Ma)", fontsize=12)
    ax.grid(axis="x", color="#D9D9D9", lw=0.6, zorder=-2)
    for sd in ("left", "right", "top"):
        ax.spines[sd].set_visible(False)
    present = [l for l in PAL if l in set(LIN[q.name] for q in t.get_terminals())]
    ax.legend(handles=[Patch(facecolor=PAL[l], label=l) for l in present], loc="lower left",
              frameon=False, ncol=len(present), fontsize=9)
    return ypos, age


def panel(ax, i, text):
    ax.text(-0.02, 1.0, chr(97 + i), transform=ax.transAxes, fontsize=16, fontweight="bold", va="bottom", ha="right")
    ax.text(0.0, 1.0, "  " + text, transform=ax.transAxes, fontsize=12, va="bottom", ha="left")


def save(fig, stem):
    fig.tight_layout()
    fig.savefig(a.out_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(a.out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


trees, tables = {}, {}
for s in a.scenarios:
    trees[s] = read_mcc(Path(a.mcc_template.format(dir=a.summary_dir, scenario=s)))
    tables[s] = node_table(trees[s])
    tables[s].to_csv(a.out_dir / f"{a.prefix}_{s}_node_ages_support_hpd.tsv", sep="\t", index=False)

n = len(a.scenarios)
summary_name = "common-ancestor" if a.age_summary == "ca" else "clade-conditional"
# ---- ages + HPD
fig, axs = plt.subplots(n, 1, figsize=(15.5, 13.0 * n), squeeze=False)
for i, s in enumerate(a.scenarios):
    ax, t, rows = axs[i, 0], trees[s], tables[s]
    lookup = {frozenset(r.descendants.split(",")): r for r in rows.itertuples()}
    max_age = rows.hpd95_high.max() * 1.035
    ypos, _ = draw_base(ax, t, max_age)
    for j, c in enumerate(t.get_nonterminals(order="preorder")):
        r = lookup[key(c)]
        yy = ypos(c)
        ax.plot([r.hpd95_low, r.hpd95_high], [yy, yy], color="#4C9CC4", lw=6, alpha=0.42, solid_capstyle="butt", zorder=4)
        ax.plot(r.median_age, yy, "o", ms=3.3, color="#155D7A", zorder=5)
        ax.text(r.hpd95_high + max_age * 0.007, yy + (0.10 if j % 2 == 0 else -0.23),
                f"{r.median_age:.2f} [{r.hpd95_low:.2f}–{r.hpd95_high:.2f}]", fontsize=6.8, color="#155D7A", va="center")
    panel(ax, i, f"{labels[i]} calibration — {summary_name} median node age [95% HPD]")
save(fig, f"{a.prefix}_mcc_node_ages_hpd")
# ---- support
fig, axs = plt.subplots(n, 1, figsize=(14.0, 12.5 * n), squeeze=False)
for i, s in enumerate(a.scenarios):
    ax, t, rows = axs[i, 0], trees[s], tables[s]
    lookup = {frozenset(r.descendants.split(",")): r for r in rows.itertuples()}
    ypos, age = draw_base(ax, t, rows.hpd95_high.max() * 1.035)
    mx = rows.hpd95_high.max() * 1.035
    for c in t.get_nonterminals(order="preorder"):
        if len(key(c)) == len(t.get_terminals()):
            continue
        ax.text(age[c] + mx * 0.007, ypos(c) + 0.10, f"{lookup[key(c)].posterior:.2f}", fontsize=7.6,
                color="#7A1F5C", ha="left", va="bottom")
    panel(ax, i, f"{labels[i]} calibration — posterior clade probability")
save(fig, f"{a.prefix}_mcc_node_support")
# ---- cloud
if a.cloud_template:
    fig, axs = plt.subplots(n, 1, figsize=(12, 10 * n), squeeze=False)
    for i, s in enumerate(a.scenarios):
        ax, mcc = axs[i, 0], trees[s]
        p = Path(a.cloud_template.format(dir=a.summary_dir, scenario=s))
        if not p.exists():
            sys.exit(f"ERROR: missing cloud trees {p}")
        order = [q.name for q in mcc.get_terminals()]
        yix = {nm: k for k, nm in enumerate(order)}

        def draw(t, col, al, lw, lab=False):
            def ypos(c):
                return yix[c.name] if c.is_terminal() else sum(ypos(x) for x in c.clades) / len(c.clades)
            dep = t.depths(); H = max(dep[q] for q in t.get_terminals()); ag = {c: H - dep[c] for c in dep}

            def rec(c):
                if not c.clades:
                    return
                ys = [ypos(x) for x in c.clades]
                ax.plot([ag[c]] * 2, [min(ys), max(ys)], color=col, alpha=al, lw=lw)
                for x in c.clades:
                    ax.plot([ag[x], ag[c]], [ypos(x)] * 2, color=col, alpha=al, lw=lw); rec(x)
            rec(t.root)
            if lab:
                for nm, yy in yix.items():
                    ax.text(-H * .025, yy, nm, color=colour(nm), va="center", ha="left", fontsize=8, fontweight="bold")
            return H
        cloud = list(Phylo.parse(p, "newick"))
        if set(q.name for q in cloud[0].get_terminals()) != set(order):
            sys.exit(f"ERROR: cloud tips differ from MCC tips for {s}")
        H = max(draw(t, "#367FA8", .10, 1.05) for t in cloud)
        H = max(H, draw(mcc, "black", 1, 1.85, True))
        ax.set_xlim(H * 1.05, -H * .12); ax.set_ylim(-1, len(order)); ax.set_yticks([])
        ax.set_xlabel("Time before present (Ma)"); ax.grid(axis="x", color="#ddd", lw=.5)
        for sd in ("left", "right", "top"):
            ax.spines[sd].set_visible(False)
        panel(ax, i, f"{labels[i]} calibration — {len(cloud)} posterior trees with MCC overlay")
    save(fig, f"{a.prefix}_posterior_tree_cloud")
print("wrote", a.out_dir)
