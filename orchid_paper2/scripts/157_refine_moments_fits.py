#!/usr/bin/env python3
"""Refinement of the leading two-population moments models, with and without
population-size change after the split.

Why: in the first pass (script 154, 20 random starts per model) the best
likelihood of SC_2N2m and IM_2N2m was reached by only one start, and some
parameters sat at bounds (nu = 100, m = 0). Momigliano et al. (2021, MBE) also
showed that ignoring size change biases model choice toward secondary contact.

Procedure (after the round-based optimisation of Portik et al. 2017,
dadi_pipeline): three rounds of 20 starts; each round perturbs the best
parameters so far by fold 3, 2, then 1; optimize_log_fmin then optimize_log.
Round 1 of each non-growth model starts from its script-154 best fit; growth
("_G") models start from the best non-growth fit with nu1b = nu1 and nu2b = nu2
(i.e. constant size), plus perturbation. nu bounds widened to 1e-3–1e3 for all
refined models so they are compared on equal terms.

_G: each daughter population changes size exponentially from nu_b at the split
to nu at present (two extra parameters).

Usage: 157_refine_moments_fits.py PAIR MODEL OUTDIR   (MODEL e.g. SC_2N2m_G)
"""
import argparse, importlib.util, json, time
from pathlib import Path
import numpy as np
import moments

R = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("m154", R / "scripts/154_fit_moments_2pop.py")
m154 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m154)

BOUNDS = dict(m154.BOUNDS, nu1=(1e-3, 1e3), nu2=(1e-3, 1e3), nu1b=(1e-3, 1e3), nu2b=(1e-3, 1e3))


def base_g(nu1b, nu2b, nu1, nu2, ns, epochs, hrf=1.0):
    fs = moments.Demographics1D.snm([sum(ns)])
    fs = moments.Manips.split_1D_to_2D(fs, ns[0], ns[1])
    Ttot = sum(T for T, _, _ in epochs); t0 = 0.0
    for T, m12, m21 in epochs:
        if T > 0:
            def nuf(t, t0=t0):
                x = (t0 + t) / Ttot
                return [hrf * nu1b * (nu1 / nu1b) ** x, hrf * nu2b * (nu2 / nu2b) ** x]
            fs.integrate(nuf, T, m=np.array([[0, m12], [m21, 0]]), theta=1.0)
        t0 += T
    return fs


def make_func(model):
    growth = model.endswith("_G")
    core, het_m, het_n, names = m154.parse(model[:-2] if growth else model)
    if not growth:
        f, _ = m154.make_func(model)
        return f, names
    names = names + ["nu1b", "nu2b"]

    def f(params, ns):
        p = dict(zip(names, params))
        m12, m21 = p.get("m12", 0), p.get("m21", 0)
        comps = [(p["P"], m12, m21), (1 - p["P"], p["me12"], p["me21"])] if het_m else [(1.0, m12, m21)]
        out = 0
        for w, a, b in comps:
            ep = m154.epochs(core, p, a, b)
            if het_n:
                out = out + w * p["Q"] * base_g(p["nu1b"], p["nu2b"], p["nu1"], p["nu2"], ns, ep, p["hrf"]) \
                          + w * (1 - p["Q"]) * base_g(p["nu1b"], p["nu2b"], p["nu1"], p["nu2"], ns, ep)
            else:
                out = out + w * base_g(p["nu1b"], p["nu2b"], p["nu1"], p["nu2"], ns, ep)
        return out
    return f, names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("model"); ap.add_argument("outdir")
    ap.add_argument("--reps", type=int, default=20); ap.add_argument("--seed", type=int, default=20261214)
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    data, L = m154.load(a.pair); ns = data.sample_sizes
    func, names = make_func(a.model)
    lo = [BOUNDS[n][0] for n in names]; hi = [BOUNDS[n][1] for n in names]
    src = a.model[:-2] if a.model.endswith("_G") else a.model
    prev = json.load(open(R / f"25_robustness/moments_fits/{a.pair}_{src}.json"))
    b = max((r for r in prev["reps"] if "ll" in r), key=lambda r: r["ll"])["params"]
    b = dict(b, nu1b=b["nu1"], nu2b=b["nu2"])
    best = [min(max(b[n], l), h) for n, l, h in zip(names, lo, hi)]
    np.random.seed(a.seed + sum(map(ord, a.pair + a.model)))
    results = []
    for rnd, fold in enumerate((3, 2, 1), 1):
        for rep in range(a.reps):
            t0 = time.time()
            start = moments.Misc.perturb_params(best, fold=fold, lower_bound=lo, upper_bound=hi)
            try:
                popt = moments.Inference.optimize_log_fmin(start, data, func, lower_bound=lo, upper_bound=hi, maxiter=400, verbose=0)
                popt = moments.Inference.optimize_log(popt, data, func, lower_bound=lo, upper_bound=hi, maxiter=200, verbose=0)
                model = func(popt, ns).fold()
                ll = float(moments.Inference.ll_multinom(model, data))
                theta = float(moments.Inference.optimal_sfs_scaling(model, data))
                results.append(dict(round=rnd, rep=rep, ll=ll, theta=theta, theta_per_site=theta / L,
                                    params=dict(zip(names, map(float, popt))), sec=round(time.time() - t0, 1)))
            except Exception as e:
                results.append(dict(round=rnd, rep=rep, error=str(e)[:300]))
            json.dump(dict(pair=a.pair, model=a.model, n_params=len(names) + 1, L_sites=float(L),
                           projection=list(map(int, ns)), bounds=dict(zip(names, zip(lo, hi))), reps=results),
                      open(out / f"{a.pair}_{a.model}.json", "w"), indent=1)
        ok = [r for r in results if "ll" in r]
        if ok:
            best = list(max(ok, key=lambda r: r["ll"])["params"].values())


if __name__ == "__main__":
    main()
