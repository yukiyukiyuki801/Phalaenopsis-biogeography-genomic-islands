#!/usr/bin/env python3
"""Step 3 of the classifier check: can the RAD four-class classifier detect loci linked to
a balanced polymorphism, and at what false-positive cost, under the fitted demography?

For each replicate: simulate a neutral background of (n_obs - k) RAD loci with msprime
(script 158 machinery: same model, locus lengths, per-locus allele numbers), add k loci
drawn from the SLiM balanced-locus pool (script 159) for one scenario (s, age) and one
distance class, classify all loci at tail thresholds 25/10/5%, and record
  power  = fraction of the k balanced loci labelled balancing_selection
  fp     = number of background loci labelled balancing_selection
  class composition of the balanced loci.
The background is shared across scenarios and distances within a replicate.
Also writes a validation table comparing SLiM neutral (s = 0) loci with msprime loci
(mean FST, dXY, pi).
"""
import argparse, glob, importlib.util, json
from collections import defaultdict
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("m158", R / "scripts/158_simulate_class_null_thresholds.py")
m158 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m158)
import msprime


def locus_stats(h1, h2, L, an, rng):
    """h1, h2: lists of derived-position lists (one per haplosome); subsample to observed allele numbers."""
    h1 = [h1[i] for i in rng.choice(len(h1), min(an[0], len(h1)), replace=False)]
    h2 = [h2[i] for i in rng.choice(len(h2), min(an[1], len(h2)), replace=False)]
    pos = sorted({x for h in h1 + h2 for x in h})
    if not pos: return None
    idx = {x: i for i, x in enumerate(pos)}
    G1 = np.zeros((len(pos), len(h1)), int); G2 = np.zeros((len(pos), len(h2)), int)
    for j, h in enumerate(h1):
        for x in h: G1[idx[x], j] = 1
    for j, h in enumerate(h2):
        for x in h: G2[idx[x], j] = 1
    a1, a2 = G1.sum(1), G2.sum(1); an1, an2 = G1.shape[1], G2.shape[1]
    q1, q2 = a1 / an1, a2 / an2
    dxy = (q1 * (1 - q2) + q2 * (1 - q1)).sum()
    pi1 = (2 * q1 * (1 - q1) * an1 / (an1 - 1)).sum(); pi2 = (2 * q2 * (1 - q2) * an2 / (an2 - 1)).sum()
    inf = ((a1 + a2) > 0) & ((a1 + a2) < an1 + an2)
    if inf.sum() < 3 or dxy <= 0: return None
    return dict(fst=(dxy - (pi1 + pi2) / 2) / dxy, dxy=dxy / L, pi1=pi1 / L, pi2=pi2 / L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("--slimdir", required=True)
    ap.add_argument("--fitdirs", nargs="+", required=True); ap.add_argument("--locus-table", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--k", type=int, default=15, help="balanced loci inserted per replicate")
    ap.add_argument("--mode", default="homogeneous", help="background: homogeneous (plain model, matches SLiM)"); ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--bg-calibration", default=None,
                    help="158 *_asc_mucv_calibration.tsv: background uses its best mu-CV and mu scale, and each background "
                         "locus is redrawn until it passes the >=3 informative SNP filter (as in 158 --ascertain)")
    a = ap.parse_args()
    bg_cv, bg_scale, bg_tries = 0.0, 1.0, 1
    if a.bg_calibration:
        lines = [l for l in open(a.bg_calibration) if not l.startswith("#")]
        target = float(open(a.bg_calibration).readline().split("sd_log_dxy=")[1].split()[0])
        rowsc = [list(map(float, l.split("\t"))) for l in lines[1:] if l.strip()]
        best_c = min(rowsc, key=lambda r: abs(r[1] - target)); bg_cv, bg_scale, bg_tries = best_c[0], best_c[2], 100
    rng = np.random.default_rng(a.seed + sum(map(ord, a.pair)))
    # SLiM pools: scenario -> distance -> list of stats
    pools = defaultdict(lambda: defaultdict(list)); meta_model = set(); kept = defaultdict(int)
    for f in sorted(glob.glob(f"{a.slimdir}/{a.pair}_s*.json")):
        d = json.load(open(f)); meta_model.add(d["model"])
        scen = f"s{d['s']:g}_{d['age']}"
        for lc in d["loci"]:
            if d["s"] > 0 and not (0.05 < lc["bal_f1"] < 0.95 and 0.05 < lc["bal_f2"] < 0.95):
                continue          # balanced allele lost/fixed in a daughter: not a balanced locus
            st = locus_stats(lc["p1"], lc["p2"], lc["length"], lc["an_obs"], rng)
            if st: pools[scen][lc["distance"]].append(st); kept[scen] += 1
    model = meta_model.pop() if len(meta_model) == 1 else None
    aic, mname, best, src = m158.pick_model(a.fitdirs, a.pair, model, plain=True)
    p = best["params"]; mu = best["theta_per_site"] / (4 * m158.NREF)
    g1, g2 = a.pair.split("-"); n1, n2 = m158.N[g1], m158.N[g2]
    obs, lengths = m158.observed(a.locus_table, a.pair)
    het_m = a.mode == "heterogeneous" and "2m" in mname and not mname.startswith("SI")
    het_n = a.mode == "heterogeneous" and "2N" in mname
    demos = {(h, m): m158.demography(mname, p, hrf=(p["hrf"] if h else 1.0), migr=m)
             for h in ((False, True) if het_n else (False,)) for m in (("full", "reduced") if het_m else ("full",))}
    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    # validation: SLiM neutral vs msprime homogeneous (no reduced categories)
    val = []
    ms = []
    for L, k1, k2 in lengths[:300]:
        ts = msprime.sim_ancestry(samples={"p1": n1, "p2": n2}, demography=demos[(False, "full")], ploidy=2,
                                  sequence_length=L, recombination_rate=mu, random_seed=int(rng.integers(1, 2**31 - 1)))
        ts = msprime.sim_mutations(ts, rate=mu, random_seed=int(rng.integers(1, 2**31 - 1)))
        s = m158.stats(ts, n1, k1, k2, rng)
        if s: ms.append(s)
    for name, rows in [("msprime_neutral_core", ms)] + [(f"slim_{sc}_d{dd}", v) for sc in pools for dd, v in sorted(pools[sc].items())]:
        if rows:
            val.append((name, len(rows)) + tuple(float(np.mean([r[k] for r in rows])) for k in ("fst", "dxy", "pi1", "pi2")))
    with open(str(out) + ".validation.tsv", "w") as fv:
        fv.write(f"# model={mname} bg_mu_cv={bg_cv} bg_mu_scale={bg_scale} slim_loci_kept={dict(kept)}\nset\tn\tmean_fst\tmean_dxy\tmean_pi1\tmean_pi2\n")
        for v in val: fv.write("\t".join(map(str, v)) + "\n")
    scen_d = [(sc, dd) for sc in pools if not sc.startswith("s0_") for dd in sorted(pools[sc]) if len(pools[sc][dd]) >= a.k]
    with open(out, "w") as fo:
        fo.write("replicate\tscenario\tdistance\ttail\tk\tpower_balancing\tfp_background_balancing\tn_background\t"
                 + "\t".join(f"bal_as_{c}" for c in m158.CLASSES) + "\n")
        for rep in range(1, a.reps + 1):
            bg = []
            for L, k1, k2 in (lengths[i] for i in rng.permutation(len(lengths))[: len(lengths) - a.k]):
                h = bool(het_n and rng.random() < p["Q"]); m = "reduced" if (het_m and rng.random() > p["P"]) else "full"
                for _ in range(bg_tries):
                    ts = msprime.sim_ancestry(samples={"p1": n1, "p2": n2}, demography=demos[(h, m)], ploidy=2,
                                              sequence_length=L, recombination_rate=mu, random_seed=int(rng.integers(1, 2**31 - 1)))
                    mu_l = mu * bg_scale * (rng.gamma(1 / bg_cv**2, bg_cv**2) if bg_cv > 0 else 1.0)
                    ts = msprime.sim_mutations(ts, rate=mu_l, random_seed=int(rng.integers(1, 2**31 - 1)))
                    s = m158.stats(ts, n1, k1, k2, rng)
                    if s: bg.append(s); break
            for sc, dd in scen_d:
                pool = pools[sc][dd]; ins = [pool[i] for i in rng.choice(len(pool), a.k, replace=False)]
                rows = bg + ins
                for t in m158.TAILS:
                    c = m158.classify(rows, t); cb, ci = c[: len(bg)], c[len(bg):]
                    fo.write(f"{rep}\t{sc}\t{dd}\t{t}\t{a.k}\t{ci.count(m158.CLASSES[3]) / a.k:.4f}\t"
                             f"{cb.count(m158.CLASSES[3])}\t{len(bg)}\t" + "\t".join(str(ci.count(x)) for x in m158.CLASSES) + "\n")
            fo.flush()


if __name__ == "__main__":
    main()
