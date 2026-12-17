#!/usr/bin/env python3
"""Expected RAD-locus signature classes without selection, at several thresholds.

Extends script 155 (same unit conversion, locus lengths, statistics and classifier).

Modes
  homogeneous   (step 1) every locus evolves under the AIC-best plain model (no 2m/2N
                components; SI, IM, AM or SC), which fits the average SFS without genomic
                heterogeneity. Pure demography.
  heterogeneous (step 2) each locus is independently assigned to the reduced-migration
                category (me12, me21) with probability 1-P and to the reduced-Ne
                category (Ne x hrf) with probability Q, i.e. the barrier and
                linked-selection fractions estimated by the fitted 2m/2N model.

Thresholds: tail fraction t in {0.25, 0.10, 0.05}. A locus is
  divergence_with_gene_flow  FST >= Q(1-t), dXY >= Q(1-t), pi <= Q(t)
  allopatric_selection       FST >= Q(1-t), Q(0.5-t/2) < dXY < Q(0.5+t/2), pi <= Q(t)
  recurrent_selection        FST >= Q(1-t), dXY <= Q(t), pi <= Q(t)
  balancing_selection        FST <= Q(t), dXY >= Q(1-t), pi >= Q(1-t)
with pi tested in either species (first match). t = 0.25 is the manuscript classifier
(script 45b); t = 0.05 matches the top/bottom-5% convention of Shang et al. (2023).

Model choice: AIC-best across all JSON files in the given fit directories (scripts 154
and 157). Growth models ("_G"): daughter sizes change exponentially from nu_b at the
split to nu at present.

Mutation-rate variation among loci: optional gamma multiplier (mean 1, CV --mu-cv),
calibrated so the among-locus spread of dXY matches the data.

Output: one row per replicate x threshold with class counts; plus the observed counts
from the real nuclear loci at each threshold (computed with the same function).
"""
import argparse, csv, json, math
from pathlib import Path
import numpy as np
import msprime

N = {"PAM": 88, "PAP": 78, "PSA": 7}
NREF = 10_000
PLASTID = "NC_017609.1"
CLASSES = ("divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection")
TAILS = (0.25, 0.10, 0.05)


def ranked_models(fitdirs, pair):
    rows = []
    for fd in fitdirs:
        for f in Path(fd).glob(f"{pair}_*.json"):
            d = json.load(open(f)); ok = [r for r in d["reps"] if "ll" in r and math.isfinite(r["ll"])]
            if not ok: continue
            b = max(ok, key=lambda r: r["ll"])
            rows.append((2 * d["n_params"] - 2 * b["ll"], d["model"], b, str(f)))
    rows.sort(key=lambda x: x[0])
    return rows


def is_plain(model):
    """No genomic heterogeneity components (2m / 2N)."""
    return "2m" not in model and "2N" not in model


def pick_model(fitdirs, pair, model=None, plain=False, no_growth=False):
    """AIC-best model; with plain=True, best among models without 2m/2N components;
    with no_growth=True, growth (_G) models are ignored."""
    for x in ranked_models(fitdirs, pair):
        if no_growth and x[1].endswith("_G"): continue
        if model is not None and x[1] != model: continue
        if plain and model is None and not is_plain(x[1]): continue
        return x
    raise SystemExit(f"no model found for {pair} (model={model}, plain={plain})")


def demography(model, p, hrf=1.0, migr="full"):
    core = model.split("_")[0]; growth = model.endswith("_G")
    m12, m21 = (p["me12"], p["me21"]) if migr == "reduced" else (p.get("m12", 0.0), p.get("m21", 0.0))
    g = lambda T: T * 2 * NREF
    rate = lambda m: m / (2 * NREF)
    tsplit = {"SI": lambda: p["T"], "IM": lambda: p["T"], "AM": lambda: p["Tam"] + p["Ts"],
              "SC": lambda: p["Ts"] + p["Tsc"]}[core]()
    tg = g(tsplit)
    r1 = r2 = 0.0
    if growth:   # size(t generations ago) = nu * exp(-r t); equals nu_b at the split
        r1 = math.log(p["nu1"] / p["nu1b"]) / tg; r2 = math.log(p["nu2"] / p["nu2b"]) / tg
    d = msprime.Demography()
    d.add_population(name="p1", initial_size=p["nu1"] * NREF * hrf, growth_rate=r1)
    d.add_population(name="p2", initial_size=p["nu2"] * NREF * hrf, growth_rate=r2)
    d.add_population(name="anc", initial_size=NREF)   # moments 2N models scale only the daughter sizes
    if core == "IM":
        d.set_migration_rate("p1", "p2", rate(m12)); d.set_migration_rate("p2", "p1", rate(m21))
    elif core == "AM":
        for s, t, m in (("p1", "p2", m12), ("p2", "p1", m21)):
            d.add_migration_rate_change(time=g(p["Ts"]), rate=rate(m), source=s, dest=t)
    elif core == "SC":
        d.set_migration_rate("p1", "p2", rate(m12)); d.set_migration_rate("p2", "p1", rate(m21))
        for s, t in (("p1", "p2"), ("p2", "p1")):
            d.add_migration_rate_change(time=g(p["Tsc"]), rate=0, source=s, dest=t)
    d.add_population_split(time=tg, derived=["p1", "p2"], ancestral="anc")
    d.sort_events()
    return d


def stats(ts, n1, keep1=None, keep2=None, rng=None):
    """keep1/keep2: number of sampled chromosomes to retain per population (observed
    minimum allele number at that locus, so missing data reduce the sample as in the data)."""
    G = ts.genotype_matrix()
    if G.size == 0: return None
    G = (G > 0).astype(int)
    G1, G2 = G[:, :2 * n1], G[:, 2 * n1:]
    if keep1 is not None:
        G1 = G1[:, rng.choice(G1.shape[1], min(keep1, G1.shape[1]), replace=False)]
        G2 = G2[:, rng.choice(G2.shape[1], min(keep2, G2.shape[1]), replace=False)]
    a1 = G1.sum(1); a2 = G2.sum(1); an1 = G1.shape[1]; an2 = G2.shape[1]
    q1, q2 = a1 / an1, a2 / an2; L = ts.sequence_length
    dxy = (q1 * (1 - q2) + q2 * (1 - q1)).sum()
    pi1 = (2 * q1 * (1 - q1) * an1 / (an1 - 1)).sum(); pi2 = (2 * q2 * (1 - q2) * an2 / (an2 - 1)).sum()
    inf = ((a1 + a2) > 0) & ((a1 + a2) < an1 + an2)
    if inf.sum() < 3 or dxy <= 0: return None
    return dict(fst=(dxy - (pi1 + pi2) / 2) / dxy, dxy=dxy / L, pi1=pi1 / L, pi2=pi2 / L)


def qn(v, p):
    x = np.sort(np.asarray(v)); return x[max(0, math.ceil(p * len(x)) - 1)]


def classify(rows, t):
    f = [r["fst"] for r in rows]; d = [r["dxy"] for r in rows]
    fl, fh, dl, dh = qn(f, t), qn(f, 1 - t), qn(d, t), qn(d, 1 - t)
    alo, ahi = qn(d, 0.5 - t / 2), qn(d, 0.5 + t / 2)
    pt = [(qn([r[k] for r in rows], t), qn([r[k] for r in rows], 1 - t)) for k in ("pi1", "pi2")]
    out = []
    for r in rows:
        c = "unclassified"
        for (pl, ph), k in zip(pt, ("pi1", "pi2")):
            pi, F, D = r[k], r["fst"], r["dxy"]
            if F >= fh and D >= dh and pi <= pl: c = CLASSES[0]
            elif F >= fh and alo < D < ahi and pi <= pl: c = CLASSES[1]
            elif F >= fh and D <= dl and pi <= pl: c = CLASSES[2]
            elif F <= fl and D >= dh and pi >= ph: c = CLASSES[3]
            if c != "unclassified": break
        out.append(c)
    return out


SUMS = ("mean_fst", "median_fst", "mean_dxy", "mean_pi1", "mean_pi2", "sd_log_dxy", "cor_dxy_pi1", "cor_dxy_fst")


def summary(rows):
    f = np.array([r["fst"] for r in rows]); d = np.array([r["dxy"] for r in rows])
    p1 = np.array([r["pi1"] for r in rows]); p2 = np.array([r["pi2"] for r in rows])
    rk = lambda x: np.argsort(np.argsort(x))
    return (f.mean(), np.median(f), d.mean(), p1.mean(), p2.mean(), np.log(d[d > 0]).std(),
            np.corrcoef(rk(d), rk(p1))[0, 1], np.corrcoef(rk(d), rk(f))[0, 1])


def observed(table, pair):
    rows, lengths = [], []
    for r in csv.DictReader(open(table), delimiter="\t"):
        if r["pair"] != pair or r["chrom"] == PLASTID: continue
        lengths.append((int(r["callable_bases"]), int(float(r["min_an_group1"])), int(float(r["min_an_group2"]))))
        if "NA" in (r["hudson_fst"], r["dxy"], r["pi_group1"], r["pi_group2"]): continue
        rows.append(dict(fst=float(r["hudson_fst"]), dxy=float(r["dxy"]), pi1=float(r["pi_group1"]), pi2=float(r["pi_group2"])))
    return rows, lengths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("--fitdirs", nargs="+", required=True)
    ap.add_argument("--locus-table", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--mode", choices=("homogeneous", "heterogeneous"), required=True)
    ap.add_argument("--reps", type=int, default=500); ap.add_argument("--rho-ratio", type=float, default=1.0)
    ap.add_argument("--model", default=None, help="force a model instead of the AIC best")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--no-growth", action="store_true",
                    help="ignore growth (_G) fits when choosing the AIC-best model (decision 2026-12-15: constant-size models only)")
    ap.add_argument("--mu-cv", type=float, default=0.0,
                    help="CV of a gamma (mean 1) multiplier on mu among loci; negative = calibrate to observed dXY spread")
    ap.add_argument("--cv-max", type=float, default=3.0, help="upper end of the mu-CV calibration grid (step 0.25)")
    ap.add_argument("--ascertain", action="store_true",
                    help="redraw a simulated locus until it passes the observed filter (>=3 informative SNPs), so the "
                         "number of loci equals the observed number; with --mu-cv<0 also rescale mu so mean dXY matches")
    ap.add_argument("--no-match-missing", dest="match_missing", action="store_false",
                    help="use full sample sizes instead of each locus's observed allele number")
    a = ap.parse_args()
    aic, model, best, src = pick_model(a.fitdirs, a.pair, a.model, plain=(a.mode == "homogeneous"), no_growth=a.no_growth)
    p = best["params"]; mu = best["theta_per_site"] / (4 * NREF)
    g1, g2 = a.pair.split("-"); n1, n2 = N[g1], N[g2]
    obs, lengths = observed(a.locus_table, a.pair)
    het_m = a.mode == "heterogeneous" and "2m" in model and not model.startswith("SI")
    het_n = a.mode == "heterogeneous" and "2N" in model
    demos = {(h, m): demography(model, p, hrf=(p["hrf"] if h else 1.0), migr=m)
             for h in ((False, True) if het_n else (False,)) for m in (("full", "reduced") if het_m else ("full",))}
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    mu_scale = 1.0
    def one_locus(L, k1, k2, cv):
            h = bool(het_n and rng.random() < p["Q"]); m = "reduced" if (het_m and rng.random() > p["P"]) else "full"
            ts = msprime.sim_ancestry(samples={"p1": n1, "p2": n2}, demography=demos[(h, m)], ploidy=2,
                                      sequence_length=L, recombination_rate=mu * a.rho_ratio,
                                      random_seed=int(rng.integers(1, 2**31 - 1)))
            mu_l = mu * mu_scale * (rng.gamma(1 / cv**2, cv**2) if cv > 0 else 1.0)
            ts = msprime.sim_mutations(ts, rate=mu_l, random_seed=int(rng.integers(1, 2**31 - 1)))
            return stats(ts, n1, k1, k2, rng) if a.match_missing else stats(ts, n1)
    def sim_rep(cv):
        rows = []
        for L, k1, k2 in lengths:
            for _ in range(100 if a.ascertain else 1):
                s = one_locus(L, k1, k2, cv)
                if s: rows.append(s); break
        return rows

    rng = np.random.default_rng(a.seed + sum(map(ord, a.pair + a.mode)) + 1)   # calibration stream
    auto_cv = a.mu_cv < 0
    if a.mu_cv < 0:   # auto: match the observed SD of log dXY among loci (10 replicates per grid value)
        target = summary(obs)[5]; target_mean = summary(obs)[2]; grid = np.round(np.arange(0.0, a.cv_max + 1e-9, 0.25), 2); fit = []
        for cv in grid:
            mu_scale = 1.0
            if a.ascertain:   # rescale mu so that mean dXY of retained loci matches the observed mean
                for _ in range(3):
                    mu_scale *= target_mean / np.mean([summary(sim_rep(cv))[2] for _ in range(3)])
            sims = [summary(sim_rep(cv)) for _ in range(10)]
            v = np.mean([x[5] for x in sims]); fit.append((abs(v - target), cv, v, mu_scale, np.mean([x[2] for x in sims])))
        best_fit = min(fit); a.mu_cv = float(best_fit[1]); mu_scale = float(best_fit[3])
        with open(out / f"{a.pair}_{a.mode}_rho{a.rho_ratio:g}{'_asc' if a.ascertain else ''}_mucv_calibration.tsv", "w") as fc:
            fc.write(f"# observed sd_log_dxy={target:.4f} mean_dxy={target_mean:.5g} chosen_cv={a.mu_cv:g} "
                     f"{'AT_GRID_EDGE_target_not_reached' if a.mu_cv >= grid[-1] else 'interior'}\nmu_cv\tsim_sd_log_dxy\tmu_scale\tsim_mean_dxy\n"
                     + "".join(f"{c}\t{v:.4f}\t{sc:.4f}\t{md:.5g}\n" for _, c, v, sc, md in sorted(fit, key=lambda x: x[1])))
    tag = f"{a.pair}_{a.mode}_rho{a.rho_ratio:g}" + (f"_{a.model}" if a.model else "") + ("" if a.match_missing else "_fulln") + ("_asc" if a.ascertain else "") + (f"_mucv{'auto' if auto_cv else ''}{a.mu_cv:g}" if a.mu_cv > 0 else "")
    with open(out / f"{tag}_observed.tsv", "w") as fo:
        fo.write("tail\tn_loci\t" + "\t".join(CLASSES) + "\t" + "\t".join(SUMS) + "\n")
        sm = summary(obs)
        for t in TAILS:
            c = classify(obs, t); fo.write(f"{t}\t{len(obs)}\t" + "\t".join(str(c.count(k)) for k in CLASSES) + "\t" + "\t".join(f"{x:.5g}" for x in sm) + "\n")
    rng = np.random.default_rng(a.seed + sum(map(ord, tag)))
    with open(out / f"{tag}_null.tsv", "w") as fo:
        fo.write(f"# pair={a.pair} mode={a.mode} model={model} AIC={aic:.2f} source={src} mu={mu:.3e} "
                 f"rho_ratio={a.rho_ratio} mu_cv={a.mu_cv} mu_scale={mu_scale:.4f} ascertain={a.ascertain} match_missing={a.match_missing} params={json.dumps(p)}\n")
        fo.write("replicate\ttail\tn_loci_passing\t" + "\t".join(CLASSES) + "\t" + "\t".join(SUMS) + "\n")
        for rep in range(1, a.reps + 1):
            rows = sim_rep(a.mu_cv)
            sm = summary(rows)
            for t in TAILS:
                c = classify(rows, t)
                fo.write(f"{rep}\t{t}\t{len(rows)}\t" + "\t".join(str(c.count(k)) for k in CLASSES) + "\t" + "\t".join(f"{x:.5g}" for x in sm) + "\n")
            fo.flush()


if __name__ == "__main__":
    main()
