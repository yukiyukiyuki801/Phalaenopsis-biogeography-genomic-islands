#!/usr/bin/env python3
"""Fig. S15: data vs model folded 2D-SFS and Anscombe residuals for the best
constant-size moments model per species pair (SC_2N2m in all three pairs; refined fits,
25_robustness/moments_refined; growth (_G) fits are ignored).

Two steps, because the moments environment has no matplotlib:
  compute (envs/popgen/bin/python): rebuild the model SFS from the best refined
      parameters with the model functions of scripts/154 (unchanged), check that the
      multinomial log-likelihood reproduces the stored value, save an .npz per pair.
  plot (miniconda python3 with matplotlib): draw the 3 x 3 panel figure.

Usage:
  envs/popgen/bin/python scripts/187_moments_sfs_residuals.py compute OUTDIR
  python3 scripts/187_moments_sfs_residuals.py plot OUTDIR FIGSTEM
No existing file is modified; OUTDIR must be new or contain only this script's outputs.
"""
import ast, json, sys
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1]
PAIRS = ["PAM-PAP", "PAM-PSA", "PAP-PSA"]
MODEL = "SC_2N2m"
LABEL = {"PAM": r"$\it{P.\ amabilis}$", "PAP": r"$\it{P.\ aphrodite}$", "PSA": r"$\it{P.\ sanderiana}$"}


def compute(outdir):
    import importlib.util, moments
    spec = importlib.util.spec_from_file_location("m154", R / "scripts/154_fit_moments_2pop.py")
    m154 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m154)
    rows = []
    for pair in PAIRS:
        j = json.load(open(R / f"25_robustness/moments_refined/{pair}_{MODEL}.json"))
        reps = j["reps"] if isinstance(j["reps"], list) else ast.literal_eval(j["reps"])
        best = max((r for r in reps if "ll" in r), key=lambda r: r["ll"])
        data, L = m154.load(pair)
        func, names = m154.make_func(MODEL)
        params = [best["params"][n] for n in names]
        model = func(params, data.sample_sizes).fold()
        ll = float(moments.Inference.ll_multinom(model, data))
        theta = float(moments.Inference.optimal_sfs_scaling(model, data))
        scaled = model * theta
        resid = moments.Inference.Anscombe_Poisson_residual(scaled, data, mask=1e-2)
        ok = abs(ll - best["ll"]) < 0.05
        rows.append(dict(pair=pair, model=MODEL, stored_ll=best["ll"], recomputed_ll=ll, reproduced=ok,
                         theta=theta, n_params=j["n_params"]))
        np.savez(Path(outdir) / f"{pair}_{MODEL}_sfs.npz", data=np.ma.filled(data, np.nan),
                 mask=np.ma.getmaskarray(data), model=np.ma.filled(scaled, np.nan),
                 resid=np.ma.filled(resid, np.nan), ll=ll, stored_ll=best["ll"])
        print(pair, MODEL, "stored", round(best["ll"], 3), "recomputed", round(ll, 3), "OK" if ok else "MISMATCH")
    with open(Path(outdir) / "moments_sfs_recompute_check.tsv", "w") as fh:
        fh.write("\t".join(rows[0]) + "\n")
        for r in rows: fh.write("\t".join(str(v) for v in r.values()) + "\n")


def plot(outdir, stem):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, TwoSlopeNorm
    plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(3, 3, figsize=(6.7, 6.6), constrained_layout=True)
    letters = iter("abcdefghi")
    for i, pair in enumerate(PAIRS):
        z = np.load(Path(outdir) / f"{pair}_{MODEL}_sfs.npz")
        mask = z["mask"] | ~np.isfinite(z["data"])
        data = np.ma.masked_where(mask | (z["data"] <= 0), z["data"])
        model = np.ma.masked_where(mask | (z["model"] <= 0), z["model"])
        resid = np.ma.masked_where(mask | ~np.isfinite(z["resid"]), z["resid"])
        vmin = max(1, float(min(data.min(), model.min()))); vmax = float(max(data.max(), model.max()))
        p1, p2 = pair.split("-")
        for j, (arr, title) in enumerate([(data, "Data"), (model, f"Model ({MODEL})"), (resid, "Anscombe residual")]):
            ax = axes[i, j]
            if j < 2:
                im = ax.pcolormesh(arr, norm=LogNorm(vmin=vmin, vmax=vmax), cmap="viridis")
            else:
                lim = 6
                im = ax.pcolormesh(np.clip(arr, -lim, lim), norm=TwoSlopeNorm(0, -lim, lim), cmap="RdBu_r")
            cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
            cb.ax.tick_params(labelsize=6)
            if j == 2: cb.set_label("residual (clipped at ±6)", fontsize=6)
            ax.set_title(f"{pair}: {title}", fontsize=7)
            ax.set_xlabel(f"{LABEL[p2]} minor-allele count", fontsize=6)
            ax.set_ylabel(f"{LABEL[p1]} minor-allele count", fontsize=6)
            ax.tick_params(labelsize=6); ax.set_aspect("auto")
            ax.text(-0.28, 1.08, next(letters), transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
        print(pair, "LL", float(z["ll"]), "max|resid|", float(np.abs(resid).max()))
    fig.savefig(f"{stem}.pdf"); fig.savefig(f"{stem}.png", dpi=300); plt.close(fig)


if __name__ == "__main__":
    mode, outdir = sys.argv[1], sys.argv[2]
    Path(outdir).mkdir(parents=True, exist_ok=True)
    compute(outdir) if mode == "compute" else plot(outdir, sys.argv[3])
