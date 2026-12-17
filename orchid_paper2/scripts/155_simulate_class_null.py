#!/usr/bin/env python3
"""Neutral expectation for RAD-locus signature classes under the best-fitting moments model.

For one species pair: read the AIC-best model (154_fit_moments_2pop.py JSON), convert
moments units (2*Nref generations, m = 2*Nref*m_ij, theta per site = 4*Nref*mu) to
msprime, simulate one locus per observed nuclear RAD locus (observed callable length),
with the full sample sizes (PAM 88, PAP 78, PSA 7 diploids), compute pi, dXY and Hudson
FST exactly as in 42_calculate_rad_locus_statistics.py, keep loci with >= 3 informative
SNPs, and apply the manuscript classifier (pair-specific quartiles; allopatric dXY in
Q37.5-Q62.5). Each replicate is one simulated locus set; the output is the replicate
distribution of class counts, to compare with the observed full-data nuclear counts.

Heterogeneous models: each locus is independently assigned to the reduced-migration
category with probability 1-P (2m) and the reduced-Ne category with probability Q (2N),
matching the mixture weights of the fitted SFS model.
Recombination within loci: r/mu ratio set by --rho-ratio (default 1; 0 = no recombination).
"""
import argparse, csv, json, math
from pathlib import Path
import numpy as np
import msprime

N = {"PAM": 88, "PAP": 78, "PSA": 7}
NREF = 10_000
CLASSES = ("divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection")


def best_model(fitdir, pair):
    rows = []
    for f in Path(fitdir).glob(f"{pair}_*.json"):
        d = json.load(open(f)); ok = [r for r in d["reps"] if "ll" in r]
        if not ok: continue
        b = max(ok, key=lambda r: r["ll"])
        rows.append((2 * d["n_params"] - 2 * b["ll"], d["model"], b))
    rows.sort(key=lambda x: x[0])
    return rows


def demography(model, p, hrf=1.0, migr="full"):
    core = model.split("_")[0]
    m12, m21 = p.get("m12", 0.0), p.get("m21", 0.0)
    if migr == "reduced": m12, m21 = p["me12"], p["me21"]
    d = msprime.Demography()
    d.add_population(name="p1", initial_size=p["nu1"] * NREF * hrf)
    d.add_population(name="p2", initial_size=p["nu2"] * NREF * hrf)
    d.add_population(name="anc", initial_size=NREF * hrf)
    g = lambda T: T * 2 * NREF
    rate = lambda m: m / (2 * NREF)
    if core == "SI":
        tsplit = g(p["T"])
    elif core == "IM":
        tsplit = g(p["T"]); d.set_migration_rate("p1", "p2", rate(m12)); d.set_migration_rate("p2", "p1", rate(m21))
    elif core == "AM":   # forward: migration for Tam, then isolation Ts (most recent)
        tsplit = g(p["Tam"] + p["Ts"])
        d.add_migration_rate_change(time=g(p["Ts"]), rate=rate(m12), source="p1", dest="p2")
        d.add_migration_rate_change(time=g(p["Ts"]), rate=rate(m21), source="p2", dest="p1")
    elif core == "SC":   # forward: isolation Ts, then contact Tsc (most recent)
        tsplit = g(p["Ts"] + p["Tsc"])
        d.set_migration_rate("p1", "p2", rate(m12)); d.set_migration_rate("p2", "p1", rate(m21))
        d.add_migration_rate_change(time=g(p["Tsc"]), rate=0, source="p1", dest="p2")
        d.add_migration_rate_change(time=g(p["Tsc"]), rate=0, source="p2", dest="p1")
    d.add_population_split(time=tsplit, derived=["p1", "p2"], ancestral="anc")
    d.sort_events()
    return d


def stats(ts, n1):
    G = ts.genotype_matrix()  # sites x haplotypes
    if G.size == 0: return None
    G = (G > 0).astype(int)
    a1 = G[:, :2 * n1].sum(1); a2 = G[:, 2 * n1:].sum(1); an1 = 2 * n1; an2 = G.shape[1] - an1
    q1, q2 = a1 / an1, a2 / an2
    L = ts.sequence_length
    dxy = (q1 * (1 - q2) + q2 * (1 - q1)).sum()
    pi1 = (2 * q1 * (1 - q1) * an1 / (an1 - 1)).sum(); pi2 = (2 * q2 * (1 - q2) * an2 / (an2 - 1)).sum()
    inf = ((a1 + a2) > 0) & ((a1 + a2) < an1 + an2)
    if inf.sum() < 3 or dxy <= 0: return None
    return dict(fst=(dxy - (pi1 + pi2) / 2) / dxy, dxy=dxy / L, pi1=pi1 / L, pi2=pi2 / L)


def qn(v, p):
    x = np.sort(np.asarray(v)); return x[max(0, math.ceil(p * len(x)) - 1)]


def classify(rows):
    f = [r["fst"] for r in rows]; d = [r["dxy"] for r in rows]
    f25, f75, d25, d75, a_lo, a_hi = qn(f, .25), qn(f, .75), qn(d, .25), qn(d, .75), qn(d, .375), qn(d, .625)
    pt = [(qn([r[k] for r in rows], .25), qn([r[k] for r in rows], .75)) for k in ("pi1", "pi2")]
    out = []
    for r in rows:
        c = "unclassified"
        for (p25, p75), k in zip(pt, ("pi1", "pi2")):
            pi, F, D = r[k], r["fst"], r["dxy"]
            if F >= f75 and D >= d75 and pi <= p25: c = CLASSES[0]
            elif F >= f75 and a_lo < D < a_hi and pi <= p25: c = CLASSES[1]
            elif F >= f75 and D <= d25 and pi <= p25: c = CLASSES[2]
            elif F <= f25 and D >= d75 and pi >= p75: c = CLASSES[3]
            if c != "unclassified": break
        out.append(c)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("--fitdir", required=True); ap.add_argument("--locus-table", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--reps", type=int, default=500)
    ap.add_argument("--rho-ratio", type=float, default=1.0); ap.add_argument("--model", default=None)
    ap.add_argument("--seed", type=int, default=20261213)
    a = ap.parse_args()
    ranked = best_model(a.fitdir, a.pair)
    aic, model, best = next((x for x in ranked if a.model in (None, x[1])))
    p = best["params"]; mu = best["theta_per_site"] / (4 * NREF)
    g1, g2 = a.pair.split("-"); n1, n2 = N[g1], N[g2]
    lengths = [int(r["callable_bases"]) for r in csv.DictReader(open(a.locus_table), delimiter="\t")
               if r["pair"] == a.pair and r["chrom"] != "NC_017609.1"]
    het_m, het_n = "2m" in model and not model.startswith("SI"), "2N" in model
    demos = {(h, m): demography(model, p, hrf=(p["hrf"] if h else 1.0), migr=m)
             for h in ((False, True) if het_n else (False,)) for m in (("full", "reduced") if het_m else ("full",))}
    rng = np.random.default_rng(a.seed)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as fo:
        fo.write(f"# pair={a.pair} model={model} AIC={aic:.2f} mu={mu:.3e} rho_ratio={a.rho_ratio} params={json.dumps(p)}\n")
        fo.write("replicate\tn_loci_passing\t" + "\t".join(CLASSES) + "\n")
        for rep in range(1, a.reps + 1):
            rows = []
            for L in lengths:
                h = bool(het_n and rng.random() < p["Q"]); m = "reduced" if (het_m and rng.random() > p["P"]) else "full"
                ts = msprime.sim_ancestry(samples={"p1": n1, "p2": n2}, demography=demos[(h, m)], ploidy=2,
                                          sequence_length=L, recombination_rate=mu * a.rho_ratio,
                                          random_seed=int(rng.integers(1, 2**31 - 1)))
                ts = msprime.sim_mutations(ts, rate=mu, random_seed=int(rng.integers(1, 2**31 - 1)))
                s = stats(ts, n1)
                if s: rows.append(s)
            cls = classify(rows)
            fo.write(f"{rep}\t{len(rows)}\t" + "\t".join(str(cls.count(c)) for c in CLASSES) + "\n"); fo.flush()


if __name__ == "__main__":
    main()
