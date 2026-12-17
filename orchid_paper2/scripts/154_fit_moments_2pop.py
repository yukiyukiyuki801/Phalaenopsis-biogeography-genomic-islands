#!/usr/bin/env python3
"""Two-population demographic models fitted to ANGSD folded 2D-SFS with moments.

Model set follows the RAD-based speciation-with-gene-flow framework of
Rougeux et al. (2017, GBE) / Tine et al. (2014) / Momigliano et al. (2021, MBE):
SI, IM, AM, SC, each optionally with heterogeneous effective migration (2m:
fraction P of the genome migrates at m, 1-P at reduced me) and heterogeneous
effective size (2N: fraction Q of the genome has Ne scaled by hrf, mimicking
linked selection). Theta is the optimal multinomial scaling; the SFS includes
invariant sites, so theta/L gives 4*Nanc*mu per site.

Usage: 154_fit_moments_2pop.py PAIR MODEL OUTDIR [--reps 20]
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import moments

NS = {"PAP-PSA": (156, 14), "PAM-PSA": (176, 14), "PAM-PAP": (176, 156)}
PROJ = {"PAP-PSA": (30, 14), "PAM-PSA": (30, 14), "PAM-PAP": (30, 30)}


def base(nu1, nu2, ns, epochs, hrf=1.0):
    """epochs: list of (T, m12, m21). Sizes scaled by hrf (2N models)."""
    fs = moments.Demographics1D.snm([sum(ns)])
    fs = moments.Manips.split_1D_to_2D(fs, ns[0], ns[1])
    for T, m12, m21 in epochs:
        if T > 0:
            fs.integrate([nu1 * hrf, nu2 * hrf], T, m=np.array([[0, m12], [m21, 0]]), theta=1.0)
    return fs


# param names per model "core"; extended with P,me12,me21 (2m) and Q,hrf (2N)
CORE = {
    "SI": ["nu1", "nu2", "T"],
    "IM": ["nu1", "nu2", "T", "m12", "m21"],
    "AM": ["nu1", "nu2", "Tam", "Ts", "m12", "m21"],   # migration Tam, then isolation Ts
    "SC": ["nu1", "nu2", "Ts", "Tsc", "m12", "m21"],   # isolation Ts, then contact Tsc
}


def epochs(core, p, m12, m21):
    if core == "SI": return [(p["T"], 0, 0)]
    if core == "IM": return [(p["T"], m12, m21)]
    if core == "AM": return [(p["Tam"], m12, m21), (p["Ts"], 0, 0)]
    if core == "SC": return [(p["Ts"], 0, 0), (p["Tsc"], m12, m21)]


def parse(model):
    core = model.split("_")[0]
    het_m = "2m" in model and core != "SI"
    het_n = "2N" in model
    names = list(CORE[core]) + (["P", "me12", "me21"] if het_m else []) + (["Q", "hrf"] if het_n else [])
    return core, het_m, het_n, names


def make_func(model):
    core, het_m, het_n, names = parse(model)

    def f(params, ns):
        p = dict(zip(names, params))
        m12, m21 = p.get("m12", 0), p.get("m21", 0)
        comps = [(1.0, m12, m21)]
        if het_m:
            comps = [(p["P"], m12, m21), (1 - p["P"], p["me12"], p["me21"])]
        out = 0
        for w, a, b in comps:
            if w <= 0: continue
            if het_n:
                out = out + w * p["Q"] * base(p["nu1"], p["nu2"], ns, epochs(core, p, a, b), p["hrf"]) \
                          + w * (1 - p["Q"]) * base(p["nu1"], p["nu2"], ns, epochs(core, p, a, b))
            else:
                out = out + w * base(p["nu1"], p["nu2"], ns, epochs(core, p, a, b))
        return out
    return f, names


BOUNDS = {"nu1": (1e-3, 100), "nu2": (1e-3, 100), "T": (1e-4, 10), "Tam": (1e-4, 10), "Ts": (1e-4, 10),
          "Tsc": (1e-4, 10), "m12": (0, 50), "m21": (0, 50), "me12": (0, 50), "me21": (0, 50),
          "P": (0.01, 0.99), "Q": (0.01, 0.99), "hrf": (0.01, 0.99)}
START = {"nu1": 1, "nu2": 0.3, "T": 0.5, "Tam": 0.3, "Ts": 0.3, "Tsc": 0.1, "m12": 1, "m21": 1,
         "me12": 0.1, "me21": 0.1, "P": 0.7, "Q": 0.7, "hrf": 0.3}


def load(pair):
    n1, n2 = NS[pair]
    a = np.loadtxt(Path(__file__).resolve().parents[1] / f"21_angsd_rad_landscapes/sfs/{pair}.folded.2dsfs").reshape(n1 + 1, n2 + 1)
    L = a.sum()
    fs = moments.Spectrum(a, mask_corners=True)
    fs = fs.fold()
    return fs.project(list(PROJ[pair])), L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("model"); ap.add_argument("outdir")
    ap.add_argument("--reps", type=int, default=20); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    data, L = load(a.pair); ns = data.sample_sizes
    func, names = make_func(a.model)
    lo = [BOUNDS[n][0] for n in names]; hi = [BOUNDS[n][1] for n in names]
    p0 = [START[n] for n in names]
    rng = np.random.default_rng(a.seed * 1000 + abs(hash((a.pair, a.model))) % 1000)
    results = []
    for rep in range(a.reps):
        t0 = time.time()
        start = moments.Misc.perturb_params(p0, fold=1.5, lower_bound=lo, upper_bound=hi)
        if rep:  # broader random starts after the first
            start = [np.exp(rng.uniform(np.log(max(l, 1e-3)), np.log(h))) if n not in ("P", "Q", "hrf") else rng.uniform(l, h)
                     for n, l, h in zip(names, lo, hi)]
        try:
            popt = moments.Inference.optimize_log_fmin(start, data, func, lower_bound=lo, upper_bound=hi,
                                                      maxiter=400, verbose=0)
            popt = moments.Inference.optimize_log(popt, data, func, lower_bound=lo, upper_bound=hi,
                                                  maxiter=200, verbose=0)
            model = func(popt, ns).fold()
            ll = moments.Inference.ll_multinom(model, data)
            theta = moments.Inference.optimal_sfs_scaling(model, data)
            results.append(dict(rep=rep, ll=float(ll), theta=float(theta), theta_per_site=float(theta / L),
                                params=dict(zip(names, map(float, popt))), sec=round(time.time() - t0, 1)))
        except Exception as e:  # record failed starts rather than hiding them
            results.append(dict(rep=rep, error=str(e)[:300]))
        json.dump(dict(pair=a.pair, model=a.model, n_params=len(names) + 1, L_sites=float(L),
                       projection=list(map(int, ns)), reps=results),
                  open(out / f"{a.pair}_{a.model}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
