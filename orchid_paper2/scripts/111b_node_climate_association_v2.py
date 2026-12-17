#!/usr/bin/env python3
"""Node-age versus glacial-climate association, version 2 (code-review fix 04).

Replaces the analysis logic of 111/112/113 (which are left untouched).

Changes relative to 111-113
---------------------------
F1  The null no longer shifts node ages across the whole 0-root interval.
    Glacial-class time share is non-stationary (it rises toward the present),
    and node ages cluster near the present, so a whole-interval shift biased
    the expectation downward.  The primary null is a restricted (limited-lag)
    version of the cyclic-shift / torus-translation test (Harms et al. 2001,
    J. Ecol. 89:947): in each replicate one common lag s ~ U{-W..W} kyr is
    added to every posterior node age of every tree (spacing preserved,
    one lag per replicate as in 111), with reflection at 0 and at the record
    end.  W = 100 kyr (primary; the smallest window spanning a complete
    100-kyr cycle on both sides) and 200/400 kyr (sensitivity).  The null
    mean equals the age-local, time-weighted class share around each node
    (an age-stratified expectation).  The original whole-interval shift is
    retained only for comparison.
F2  Primary climate classes come from the published LR04 marine-isotope-stage
    boundaries (Lisiecki & Raymo 2005): even stages = glacial, odd stages =
    interglacial.  A cycle-normalized sensitivity uses LR04-anchored cycles
    (cycle boundaries = sea-level maximum inside each odd stage).  The
    original 0.5-m-prominence cycles are kept as a further sensitivity.
F3  The collapsed (one-class-per-MCC-node) analyses use the same local null.
F4  No hard-coded tree paths, tree counts, tip sets or record length.  Node
    ages older than the climate record are counted, reported and excluded,
    never clipped.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.signal import find_peaks

ISO3 = ["Glacial", "Intermediate", "Interglacial"]
SEA4 = ["Glacial lowstand", "Deglaciation/rising", "Interglacial highstand",
        "Glaciation/falling"]
MIS2 = ["Glacial", "Interglacial"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calibration", action="append", required=True,
                   help="name=POSTERIOR_NEWICK,MCC_NEWICK (repeat per calibration)")
    p.add_argument("--tip-lineage", required=True,
                   help="TSV with columns tip and lineage (all tree tips required)")
    p.add_argument("--climate", required=True, help="de Boer et al. 2014 NOAA text file")
    p.add_argument("--lr04", required=True, help="LR04_MISboundaries.txt")
    p.add_argument("--out", required=True, help="output directory (tables/ is created)")
    p.add_argument("--windows", default="100,200,400", help="local-null half-widths (kyr)")
    p.add_argument("--primary-window", type=int, default=100)
    p.add_argument("--primary-scheme", default="lr04_mis")
    p.add_argument("--old-prominence", type=float, default=0.5)
    p.add_argument("--recent-kyr", default="1000,500", help="recent-node subsets (kyr)")
    p.add_argument("--n-null", type=int, default=49999)
    p.add_argument("--n-null-collapsed", type=int, default=9999)
    p.add_argument("--seed", type=int, default=20261214)
    p.add_argument("--chunk", type=int, default=2500)
    return p.parse_args()


# ----------------------------------------------------------------- climate
def load_climate(path):
    raw = pd.read_csv(path, sep="\t", comment="#")
    need = {"age_calkaBP", "d18Obenth", "sealev"}
    if not need <= set(raw.columns):
        sys.exit(f"climate file lacks columns {need - set(raw.columns)}")
    raw = raw.sort_values("age_calkaBP")
    if raw.age_calkaBP.min() != 0:
        sys.exit("climate record must start at 0 ka (present)")
    top = int(np.floor(raw.age_calkaBP.max()))
    grid = np.arange(0, top + 1, 1.0)
    sea = np.interp(grid, raw.age_calkaBP, raw.sealev)
    d18 = np.interp(grid, raw.age_calkaBP, raw.d18Obenth)
    clim = pd.DataFrame({"age_kyr": grid, "sealev": sea, "d18Obenth": d18})
    clim["sealev_smooth"] = clim.sealev.rolling(5, center=True, min_periods=1).mean()
    clim["d18O_smooth"] = clim.d18Obenth.rolling(5, center=True, min_periods=1).mean()
    return clim


def load_lr04(path, grid):
    lines = Path(path).read_text().replace("\r", "").splitlines()
    rows = []
    for line in lines:
        f = line.split()
        if len(f) < 2 or "/" not in f[0] or "peak" in f[0].lower():
            continue
        try:
            rows.append((f[0], float(f[1])))
        except ValueError:
            continue
    if not rows:
        sys.exit("no LR04 boundaries parsed")
    ages = np.array([r[1] for r in rows])
    if np.any(np.diff(ages) <= 0):
        sys.exit("LR04 boundaries not strictly increasing")
    young = [r[0].split("/")[0] for r in rows]
    old = [r[0].split("/")[1] for r in rows]
    bad = [(old[i], young[i + 1]) for i in range(len(rows) - 1) if old[i] != young[i + 1]]
    if bad:
        sys.exit(f"inconsistent LR04 stage sequence: {bad[:5]}")
    if ages[-1] < grid[-1]:
        sys.exit("LR04 boundaries do not cover the climate record")
    k = np.searchsorted(ages, grid, side="right")
    stage = np.array([young[0] if j == 0 else old[j - 1] for j in k])
    number = np.array([int(re.search(r"(\d+)$", s).group(1)) for s in stage])
    return stage, number


def cycle_classes(sea, d18, bounds):
    """111's within-cycle normalisation for arbitrary cycle boundaries.

    Within each cycle the trough is the minimum; each limb is scaled from the
    trough (0) to the maximum of that limb (1).  With prominence peaks as
    bounds this reproduces 111 exactly (the boundary is the limb maximum)."""
    n = len(sea)
    phase = np.full(n, -1, int)
    iso = np.full(n, -1, int)
    iso_pos = np.full(n, np.nan)
    cid = np.full(n, -1, int)
    for c, (left, right) in enumerate(zip(bounds[:-1], bounds[1:]), 1):
        trough = left + int(np.argmin(sea[left:right + 1]))
        low = sea[trough]
        for start, stop, mid in ((left, trough, 1), (trough, right, 3)):
            ii = np.arange(start, stop + 1)
            amp = sea[ii].max() - low
            if amp <= 0:
                continue
            pos = np.clip((sea[ii] - low) / amp, 0, 1)
            phase[ii] = np.where(pos <= .25, 0, np.where(pos >= .75, 2, mid))
            cid[ii] = c
        ii = np.arange(left, right + 1)
        lo, hi = d18[ii].min(), d18[ii].max()
        if hi > lo:
            pos = (d18[ii] - lo) / (hi - lo)
            iso[ii] = np.where(pos >= .75, 0, np.where(pos <= .25, 2, 1))
            iso_pos[ii] = pos
    return phase, iso, iso_pos, cid


def build_schemes(clim, mis_number, old_prom):
    sea = clim.sealev_smooth.to_numpy()
    d18 = clim.d18O_smooth.to_numpy()
    n = len(sea)
    schemes, meta = {}, []
    # Primary: LR04 stage parity.
    mis_code = np.where(mis_number % 2 == 0, 0, 1)
    schemes["lr04_mis"] = (mis_code, MIS2)
    meta.append({"scheme": "lr04_mis", "definition":
                 "LR04 MIS boundaries; even stage = Glacial, odd = Interglacial",
                 "n_cycles": np.nan})
    # LR04-anchored cycles: boundary = sea-level maximum inside each odd stage.
    odd = mis_number % 2 == 1
    runs = np.flatnonzero(np.diff(np.r_[0, odd.astype(int), 0]))
    starts, stops = runs[::2], runs[1::2]
    peaks = [s + int(np.argmax(sea[s:e])) for s, e in zip(starts, stops)]
    bounds = np.unique(np.r_[0, peaks, n - 1])
    ph, iso, isopos, cid = cycle_classes(sea, d18, bounds)
    schemes["lr04cycle_isotope3"] = (iso, ISO3)
    schemes["lr04cycle_sealevel4"] = (ph, SEA4)
    meta.append({"scheme": "lr04cycle_*", "definition":
                 "cycles bounded by the sea-level maximum within each LR04 odd stage; "
                 "111 within-cycle normalisation", "n_cycles": len(bounds) - 1})
    clim["lr04_stage"] = None
    # Original definition (sensitivity, reproduces 111).
    pk, _ = find_peaks(sea, distance=15, prominence=old_prom)
    obounds = np.unique(np.r_[0, pk, n - 1])
    oph, oiso, oisopos, ocid = cycle_classes(sea, d18, obounds)
    tag = f"prom{old_prom:g}m"
    schemes[f"{tag}_isotope3"] = (oiso, ISO3)
    schemes[f"{tag}_sealevel4"] = (oph, SEA4)
    meta.append({"scheme": f"{tag}_*", "definition":
                 f"original 111 cycles (find_peaks prominence {old_prom:g} m, distance 15 kyr)",
                 "n_cycles": len(obounds) - 1})
    extra = {"lr04cycle_id": cid, "lr04cycle_d18O_position": isopos,
             f"{tag}_cycle_id": ocid, f"{tag}_d18O_position": oisopos}
    for name, (codes, _) in schemes.items():
        if np.any(codes < 0):
            sys.exit(f"scheme {name} leaves unclassified grid points")
    return schemes, pd.DataFrame(meta), extra


# ------------------------------------------------------------------- trees
def read_lineages(path):
    t = pd.read_csv(path, sep="\t")
    if not {"tip", "lineage"} <= set(t.columns):
        sys.exit("tip-lineage file needs columns tip, lineage")
    return dict(zip(t.tip.astype(str), t.lineage.astype(str)))


def tree_nodes(tree, lineage_of):
    depths = tree.depths()
    tips = tree.get_terminals()
    missing = [t.name for t in tips if t.name not in lineage_of]
    if missing:
        sys.exit(f"tips missing from tip-lineage map: {missing}")
    height = max(depths[t] for t in tips)
    out = []
    for node in tree.get_nonterminals(order="preorder"):
        names = frozenset(t.name for t in node.get_terminals())
        lins = {lineage_of[x] for x in names}
        lineage = f"{next(iter(lins))}-internal" if len(lins) == 1 else "Mixed-lineage"
        out.append({"tips": names, "age_kyr": (height - depths[node]) * 1000.0,
                    "lineage": lineage})
    return out


# ------------------------------------------------------------------- nulls
def reflect(x, top):
    x = np.abs(x)
    return np.where(x > top, 2 * top - x, x)


def node_weights(tree_ids):
    """Weight per node so that weights @ indicator = mean over trees of the
    per-tree class fraction (trees with no node in the subset are dropped)."""
    _, inv, counts = np.unique(tree_ids, return_inverse=True, return_counts=True)
    return 1.0 / (counts[inv] * len(counts)), len(counts)


def observed_stats(codes, idx, tree_ids, k):
    w, n_trees = node_weights(tree_ids)
    c = codes[idx]
    per_tree = pd.crosstab(tree_ids, c, normalize="index").reindex(columns=range(k), fill_value=0)
    return np.array([(c == j) @ w for j in range(k)]), per_tree, n_trees


def local_null(codes, idx, tree_ids, k, W, rng, n_null, chunk, top):
    w, _ = node_weights(tree_ids)
    lags = rng.integers(-W, W + 1, size=n_null)
    out = np.empty((n_null, k))
    for a in range(0, n_null, chunk):
        s = lags[a:a + chunk]
        c = codes[reflect(idx[None, :] + s[:, None], top)]
        for j in range(k):
            out[a:a + len(s), j] = (c == j) @ w
    return out


def global_null(codes, idx, tree_ids, roots, k, rng, n_null, chunk):
    """Original 111 null: common shift fraction, each tree's 0..root domain."""
    w, _ = node_weights(tree_ids)
    length = roots[tree_ids] + 1
    u = rng.random(n_null)
    out = np.empty((n_null, k))
    for a in range(0, n_null, chunk):
        shift = np.floor(u[a:a + chunk, None] * length[None, :]).astype(int)
        c = codes[(idx[None, :] + shift) % length[None, :]]
        for j in range(k):
            out[a:a + chunk, j] = (c == j) @ w
    return out


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    r = np.empty_like(q)
    r[o] = np.minimum(q, 1)
    return r


def holm(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    a = np.maximum.accumulate(p[o] * (m - np.arange(m)))
    r = np.empty_like(a)
    r[o] = np.minimum(a, 1)
    return r


# -------------------------------------------------------------------- main
def main():
    args = parse_args()
    out = Path(args.out)
    tab = out / "tables"
    tab.mkdir(parents=True, exist_ok=True)
    windows = [int(x) for x in args.windows.split(",")]
    if args.primary_window not in windows:
        sys.exit("primary window must be one of --windows")
    recent = [int(x) for x in args.recent_kyr.split(",")]

    clim = load_climate(args.climate)
    top = int(clim.age_kyr.iloc[-1])
    stage, mis_number = load_lr04(args.lr04, clim.age_kyr.to_numpy())
    schemes, meta, extra = build_schemes(clim, mis_number, args.old_prominence)
    if args.primary_scheme not in schemes:
        sys.exit(f"unknown primary scheme {args.primary_scheme}")
    grid = clim.copy()
    grid["lr04_stage"] = stage
    for name, (codes, labels) in schemes.items():
        grid[name] = [labels[c] for c in codes]
    for k, v in extra.items():
        grid[k] = v
    grid.to_csv(tab / "climate_grid_classified_v2.tsv", sep="\t", index=False)
    meta.to_csv(tab / "climate_scheme_definitions_v2.tsv", sep="\t", index=False)

    # Class time share by age (documents non-stationarity; FigS14c).
    share = []
    for name, (codes, labels) in schemes.items():
        for lo, hi in ((0, 100), (0, 500), (0, 1000), (500, 1000), (1000, 2600), (0, 2600), (0, top)):
            seg = codes[lo:hi + 1]
            share.append({"scheme": name, "from_kyr": lo, "to_kyr": hi,
                          "glacial_share": float(np.mean(seg == 0))})
    pd.DataFrame(share).to_csv(tab / "glacial_time_share_by_age_v2.tsv", sep="\t", index=False)

    lineage_of = read_lineages(args.tip_lineage)
    rng_master = np.random.default_rng(args.seed)
    results, per_tree_rows, coverage, ages_rows = [], [], [], []
    collapsed_nodes, collapsed_tests = [], []
    for spec in args.calibration:
        name, paths = spec.split("=", 1)
        post_path, mcc_path = paths.split(",")
        trees = list(Phylo.parse(post_path, "newick"))
        if not trees:
            sys.exit(f"no trees in {post_path}")
        per_tree = [tree_nodes(t, lineage_of) for t in trees]
        n_trees = len(per_tree)
        all_ages = np.array([x["age_kyr"] for rows in per_tree for x in rows])
        n_old = int(np.sum(all_ages > top))
        coverage.append({"calibration": name, "n_trees": n_trees,
                         "n_node_ages": len(all_ages),
                         "n_node_ages_older_than_record": n_old,
                         "max_node_age_kyr": float(all_ages.max()),
                         "record_max_kyr": top})
        if n_old:
            print(f"WARNING {name}: {n_old} node ages > {top} kyr excluded "
                  f"(max {all_ages.max():.0f} kyr)", file=sys.stderr)
        for ti, rows in enumerate(per_tree):
            for x in rows:
                ages_rows.append({"calibration": name, "tree": ti + 1,
                                  "age_kyr": x["age_kyr"], "lineage": x["lineage"],
                                  "n_descendants": len(x["tips"]),
                                  "within_record": x["age_kyr"] <= top})
        roots = np.array([min(top, max(1, int(round(max(x["age_kyr"] for x in rows)))))
                          for rows in per_tree])

        groups = ["All nodes"] + [f"Last {r/1000:g} Ma" for r in recent] + \
            sorted({x["lineage"] for rows in per_tree for x in rows})

        def subset(group):
            idx, tid = [], []
            for ti, rows in enumerate(per_tree):
                for x in rows:
                    a = x["age_kyr"]
                    if a > top:
                        continue
                    keep = (group == "All nodes" or
                            (group.startswith("Last ") and a <= float(group.split()[1]) * 1000) or
                            x["lineage"] == group)
                    if keep:
                        idx.append(int(round(a)))
                        tid.append(ti)
            return np.array(idx, int), np.array(tid, int)

        for scheme, (codes, labels) in schemes.items():
            k = len(labels)
            use_groups = groups if scheme == args.primary_scheme else ["All nodes"]
            for group in use_groups:
                idx, tid = subset(group)
                if not len(idx):
                    continue
                obs, ptab, n_used = observed_stats(codes, idx, tid, k)
                if scheme == args.primary_scheme:
                    for ti, row in ptab.iterrows():
                        for j, lab in enumerate(labels):
                            per_tree_rows.append({"calibration": name, "group": group,
                                                  "tree": ti + 1, "category": lab,
                                                  "observed_fraction": row[j]})
                nulls = {"global_0_root": global_null(codes, idx, tid, roots, k,
                                                      rng_master, args.n_null, args.chunk)}
                for W in windows:
                    nulls[f"local_W{W}"] = local_null(codes, idx, tid, k, W, rng_master,
                                                      args.n_null, args.chunk, top)
                for nname, null in nulls.items():
                    for j, lab in enumerate(labels):
                        m = null[:, j].mean()
                        results.append({
                            "scheme": scheme, "null": nname, "calibration": name,
                            "group": group, "category": lab,
                            "n_posterior_trees_used": n_used,
                            "median_nodes_per_tree": float(np.median(np.bincount(tid)[np.bincount(tid) > 0])),
                            "observed_mean_fraction": obs[j],
                            "observed_sd_fraction": float(ptab[j].std(ddof=1)) if n_used > 1 else np.nan,
                            "null_mean_fraction": m,
                            "null_sd_fraction": null[:, j].std(ddof=1),
                            "null_q025": np.quantile(null[:, j], .025),
                            "null_q975": np.quantile(null[:, j], .975),
                            "enrichment_ratio": obs[j] / m if m else np.nan,
                            "p_enriched_one_sided": (1 + np.sum(null[:, j] >= obs[j])) / (args.n_null + 1),
                            "p_depleted_one_sided": (1 + np.sum(null[:, j] <= obs[j])) / (args.n_null + 1)})
                print(f"done {name} {scheme} {group}", file=sys.stderr, flush=True)

        # Collapsed one-class-per-MCC-node analyses (replaces 113).
        mcc = Phylo.read(mcc_path, "newick")
        maps = [{x["tips"]: x["age_kyr"] for x in rows} for rows in per_tree]
        nodes = []
        for ni, node in enumerate(mcc.get_nonterminals(order="preorder"), 1):
            tips = frozenset(t.name for t in node.get_terminals())
            ages = np.array([m[tips] for m in maps if tips in m])
            n_old_c = int(np.sum(ages > top))
            ages_in = ages[ages <= top]
            rec = {"calibration": name, "node": f"N{ni}", "n_descendants": len(tips),
                   "descendants": ",".join(sorted(tips)),
                   "posterior_occurrences": len(ages),
                   "clade_frequency": len(ages) / n_trees,
                   "n_ages_older_than_record": n_old_c,
                   "median_age_kyr": float(np.median(ages)) if len(ages) else np.nan}
            collapsed_nodes.append(rec)
            if len(ages_in) and np.median(ages) <= top:
                nodes.append((rec, np.rint(ages_in).astype(int), int(round(np.median(ages)))))
        for scheme in (args.primary_scheme, "lr04cycle_sealevel4"):
            codes, labels = schemes[scheme]
            k = len(labels)
            med = np.array([n[2] for n in nodes])
            modal = []
            for rec, ai, mi in nodes:
                cnt = np.bincount(codes[ai], minlength=k)
                tied = np.flatnonzero(cnt == cnt.max())
                modal.append(int(codes[mi]) if codes[mi] in tied else int(tied[0]))
                rec[f"{scheme}_median_age_class"] = labels[codes[mi]]
                rec[f"{scheme}_modal_class"] = labels[modal[-1]]
                rec[f"{scheme}_modal_probability"] = cnt.max() / cnt.sum()
            modal = np.array(modal)
            W = args.primary_window
            lags = rng_master.integers(-W, W + 1, size=args.n_null_collapsed)
            mc = codes[reflect(med[None, :] + lags[:, None], top)]
            null_med = np.stack([np.mean(mc == j, axis=1) for j in range(k)], 1)
            null_modal = np.empty((len(lags), len(nodes)), int)
            for ni_, (rec, ai, mi) in enumerate(nodes):
                sc = codes[reflect(ai[None, :] + lags[:, None], top)]
                cnt = np.stack([np.sum(sc == j, 1) for j in range(k)], 1)
                best = cnt.argmax(1)
                fb = codes[reflect(mi + lags, top)]
                tied = cnt == cnt.max(1, keepdims=True)
                use = tied[np.arange(len(lags)), fb]
                best[use] = fb[use]
                null_modal[:, ni_] = best
            null_mod = np.stack([np.mean(null_modal == j, 1) for j in range(k)], 1)
            for approach, obs_codes, null in (("Median posterior age", codes[med], null_med),
                                              ("Highest posterior class", modal, null_mod)):
                obs = np.bincount(obs_codes, minlength=k) / len(nodes)
                ps = [(1 + np.sum(null[:, j] >= obs[j])) / (len(lags) + 1) for j in range(k)]
                q = bh(ps)
                for j, lab in enumerate(labels):
                    collapsed_tests.append({
                        "calibration": name, "scheme": scheme, "null": f"local_W{W}",
                        "approach": approach, "category": lab, "n_nodes": len(nodes),
                        "observed_count": int(np.sum(obs_codes == j)),
                        "observed_fraction": obs[j], "null_mean_fraction": null[:, j].mean(),
                        "enrichment_ratio": obs[j] / null[:, j].mean() if null[:, j].mean() else np.nan,
                        "p_enriched_one_sided": ps[j], "q_enriched_BH_categories": q[j]})

    res = pd.DataFrame(results)
    for col in ("p_enriched_one_sided", "p_depleted_one_sided"):
        qcol = col.replace("p_", "q_") + "_BH_within_scheme_null_calibration"
        res[qcol] = np.nan
        for _, ii in res.groupby(["scheme", "null", "calibration"]).groups.items():
            res.loc[ii, qcol] = bh(res.loc[ii, col].to_numpy())
    res.to_csv(tab / "node_climate_enrichment_all_v2.tsv", sep="\t", index=False)

    # Primary family: glacial enrichment, all nodes, primary scheme and window.
    prim = res[(res.scheme == args.primary_scheme) & (res.null == f"local_W{args.primary_window}") &
               (res.group == "All nodes") & (res.category == "Glacial")].copy()
    prim["p_holm_across_calibrations"] = holm(prim.p_enriched_one_sided.to_numpy())
    prim["p_intersection_union"] = prim.p_enriched_one_sided.max()
    prim.to_csv(tab / "primary_glacial_test_v2.tsv", sep="\t", index=False)

    # Sensitivity family: focal glacial/lowstand categories, all nodes, every
    # scheme x null x calibration, global BH.
    focal = res[(res.group == "All nodes") &
                (res.category.isin(["Glacial", "Glacial lowstand"]))].copy()
    focal["q_enriched_BH_global"] = bh(focal.p_enriched_one_sided.to_numpy())
    focal.to_csv(tab / "sensitivity_focal_tests_v2.tsv", sep="\t", index=False)

    pd.DataFrame(per_tree_rows).to_csv(tab / "primary_observed_by_posterior_tree_v2.tsv",
                                       sep="\t", index=False)
    pd.DataFrame(coverage).to_csv(tab / "node_age_record_coverage_v2.tsv", sep="\t", index=False)
    pd.DataFrame(ages_rows).to_csv(tab / "posterior_node_ages_v2.tsv", sep="\t", index=False)
    pd.DataFrame(collapsed_nodes).to_csv(tab / "mcc_nodes_collapsed_classes_v2.tsv", sep="\t", index=False)
    ct = pd.DataFrame(collapsed_tests)
    ct.to_csv(tab / "collapsed_node_enrichment_v2.tsv", sep="\t", index=False)
    (out / "run_config_v2.json").write_text(json.dumps(vars(args), indent=2))
    print(prim.to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
