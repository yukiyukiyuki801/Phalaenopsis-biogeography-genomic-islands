#!/usr/bin/env python3
"""Summarize five BA3-SNP posterior traces and produce tables/figures."""

from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrowPatch

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "orchid_paper2/18_contemporary_migration"
RUN = BASE / "runs/all_ld_6596"
OUT = BASE / "results/all_ld_6596_burnin8M"
FIG = BASE / "figures/results_all_ld_6596"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
BURN = 8_000_000  # 2026-12-16: LogProb plateaus only after ~8M iterations


def read_chains():
    frames = []
    for c in range(1, 6):
        f = RUN / f"chain_{c}/orchid_18pop_all_ld_pruned.trace.txt"
        x = pd.read_csv(f, sep="\t")
        x = x.loc[x.State > BURN].copy()
        x["chain"] = c
        frames.append(x)
    cols = list(frames[0].columns)
    assert all(list(x.columns) == cols for x in frames)
    assert all(len(x) == 2000 for x in frames), [len(x) for x in frames]
    return frames


def split_rhat(a):
    # Rank-normalized split-Rhat (Vehtari et al.); return max(rank, folded).
    parts = np.concatenate([a[:, :a.shape[1]//2], a[:, a.shape[1]//2:]], axis=0)
    m, n = parts.shape
    def basic(z):
        means = z.mean(axis=1); W = z.var(axis=1, ddof=1).mean()
        B = n * means.var(ddof=1)
        return np.sqrt(((n-1)/n*W + B/n) / W) if W > 0 else np.nan
    flat = parts.ravel()
    z = norm.ppf((rankdata(flat, method="average") - 0.375) / (len(flat) + 0.25)).reshape(parts.shape)
    med = np.median(flat)
    folded = np.abs(parts - med).ravel()
    zf = norm.ppf((rankdata(folded, method="average") - 0.375) / (len(folded) + 0.25)).reshape(parts.shape)
    return max(basic(z), basic(zf))


def ess_bulk(a):
    # Multi-chain initial-positive-sequence ESS on rank-normalized values.
    m, n = a.shape
    flat = a.ravel()
    z = norm.ppf((rankdata(flat, method="average") - 0.375) / (len(flat) + 0.25)).reshape(a.shape)
    means = z.mean(axis=1)
    W = z.var(axis=1, ddof=1).mean()
    B = n * means.var(ddof=1)
    varp = (n-1)/n*W + B/n
    ac = []
    for row in z:
        y = row - row.mean()
        f = np.fft.rfft(y, n=2*n)
        v = np.fft.irfft(f*np.conjugate(f), n=2*n)[:n]
        v /= np.arange(n, 0, -1)
        ac.append(v)
    ac = np.asarray(ac).mean(axis=0)
    rho = 1 - (W - ac) / varp
    rho[0] = 1
    s = 0.0
    for t in range(1, n-1, 2):
        pair = rho[t] + rho[t+1]
        if pair < 0: break
        s += pair
    return min(m*n, m*n / max(1.0, 1 + 2*s))


def pop_order():
    f = RUN / "chain_1/chain_1.out.txt"
    txt = f.read_text(errors="replace")
    line = re.search(r"Population Index -> Population Label:\s*\n\s*([^\n]+)", txt).group(1)
    pairs = re.findall(r"(\d+)->(\S+)", line)
    pops = [x[1] for x in sorted(((int(i), p) for i, p in pairs))]
    assert len(pops) == 18
    return pops


def coords_and_species(pops):
    meta = pd.read_csv(ROOT / "phalaenopsis_mac20260730/full_170samples_popmap.csv", encoding="utf-8-sig")
    mp = pd.read_csv(BASE / "final_18_population_classification.tsv", sep="\t")
    loc = meta.groupby("pop", as_index=False).agg(longitude=("longitude","first"), latitude=("latitude","first"), n=("id","size"))
    loc = loc.merge(mp[["original_population","primary_ba3_population"]], left_on="pop", right_on="original_population")
    cent = loc.groupby("primary_ba3_population").apply(
        lambda d: pd.Series({"longitude":np.average(d.longitude,weights=d.n), "latitude":np.average(d.latitude,weights=d.n)}),
        include_groups=False).reset_index()
    inv = pd.read_csv(BASE / "figures/ba3_18_population_polygon_inventory.tsv", sep="\t")
    cent = cent.merge(inv[["primary_ba3_population","polygon_species"]]).set_index("primary_ba3_population").loc[pops].reset_index()
    return cent


def savefig(fig, stem, width=None):
    fig.tight_layout()
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.png", dpi=400, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    frames = read_chains(); pops = pop_order()
    migcols = [c for c in frames[0] if re.fullmatch(r"m\[\d+\]\[\d+\]", c)]
    params = ["LogProb"] + migcols
    arr = {p: np.stack([x[p].to_numpy(float) for x in frames]) for p in params}
    diagnostics = []
    for p in params:
        diagnostics.append({"parameter":p, "rhat_rank_split":split_rhat(arr[p]), "ess_bulk":ess_bulk(arr[p])})
    diag = pd.DataFrame(diagnostics)
    diag.to_csv(OUT / "convergence_diagnostics.tsv", sep="\t", index=False)

    pooled_rows=[]; chain_rows=[]
    for col in migcols:
        i,j = map(int,re.findall(r"\d+",col)); pooled=np.concatenate([x[col].to_numpy(float) for x in frames])
        drow=diag.loc[diag.parameter==col].iloc[0]
        meds=[]
        for c,x in enumerate(frames,1):
            v=x[col].to_numpy(float); meds.append(np.median(v))
            chain_rows.append({"chain":c,"parameter":col,"recipient":pops[i],"source":pops[j],"median":np.median(v),"mean":v.mean(),"q025":np.quantile(v,.025),"q975":np.quantile(v,.975)})
        pooled_rows.append({"parameter":col,"recipient":pops[i],"source":pops[j],"is_self":i==j,
            "median":np.median(pooled),"mean":pooled.mean(),"sd":pooled.std(ddof=1),"q025":np.quantile(pooled,.025),"q975":np.quantile(pooled,.975),
            "rhat_rank_split":drow.rhat_rank_split,"ess_bulk":drow.ess_bulk,"min_chain_median":min(meds),"max_chain_median":max(meds)})
    tab=pd.DataFrame(pooled_rows)
    tab["converged"]=(tab.rhat_rank_split<=1.05)&(tab.ess_bulk>=200)
    tab["robust_m_gt_0.01"]=(~tab.is_self)&tab.converged&(tab.q025>0.01)&(tab.min_chain_median>0.01)
    tab.to_csv(OUT/"pooled_migration_matrix_long.tsv",sep="\t",index=False)
    pd.DataFrame(chain_rows).to_csv(OUT/"chain_specific_migration_summaries.tsv",sep="\t",index=False)
    tab.loc[tab["robust_m_gt_0.01"]].sort_values("median",ascending=False).to_csv(OUT/"robust_migration_edges_q025_gt_0.01.tsv",sep="\t",index=False)

    mat=tab.pivot(index="recipient",columns="source",values="median").loc[pops,pops]
    mat.to_csv(OUT/"pooled_migration_median_matrix.tsv",sep="\t")
    # The diagonal is self-recruitment, not migration between populations.
    # Mask it so it cannot dominate or be mistaken for an off-diagonal edge.
    plot_mat=mat.copy()
    np.fill_diagonal(plot_mat.values,np.nan)
    fig,ax=plt.subplots(figsize=(11,9)); im=ax.imshow(plot_mat,cmap="magma",vmin=0,vmax=np.nanmax(plot_mat.values))
    ax.set_xticks(range(18),pops,rotation=60,ha="right",fontsize=8); ax.set_yticks(range(18),pops,fontsize=8)
    ax.set_xlabel("Source population"); ax.set_ylabel("Recipient population"); ax.set_title("BA3-SNP recent migration (off-diagonal posterior medians)")
    fig.colorbar(im,ax=ax,label="Migration proportion m"); savefig(fig,"ba3_pooled_migration_heatmap")

    # Trace diagnostics: log probability and strongest off-diagonal edges.
    strongest=tab.loc[~tab.is_self].nlargest(8,"median").parameter.tolist()
    fig,axes=plt.subplots(3,3,figsize=(15,10),sharex=True); show=["LogProb"]+strongest
    for ax,p in zip(axes.flat,show):
        for c,x in enumerate(frames,1): ax.plot(x.State,x[p],lw=.35,alpha=.75,label=f"chain {c}")
        ax.set_title(p); ax.ticklabel_format(axis="x",style="sci",scilimits=(6,6))
    axes.flat[0].legend(ncol=2,fontsize=7); savefig(fig,"ba3_trace_diagnostics_top_edges")

    # Geographic network; rows receive migrants from columns.
    geo=coords_and_species(pops); xy=geo.set_index("primary_ba3_population")
    colors={"PAM":"#F8766D","PAP":"#00BFC4","PSA":"#718B7A"}
    fig,ax=plt.subplots(figsize=(11,9)); ax.set_facecolor("#eef5f8")
    edges=tab.loc[tab["robust_m_gt_0.01"]].sort_values("median")
    for _,e in edges.iterrows():
        a=xy.loc[e.source]; b=xy.loc[e.recipient]
        arrow=FancyArrowPatch((a.longitude,a.latitude),(b.longitude,b.latitude),arrowstyle="-|>",mutation_scale=8+60*e["median"],
             linewidth=.5+10*e["median"],color="#383838",alpha=.65,connectionstyle="arc3,rad=0.08",shrinkA=7,shrinkB=7)
        ax.add_patch(arrow)
    for _,r in geo.iterrows():
        ax.scatter(r.longitude,r.latitude,s=65,c=colors[r.polygon_species],edgecolor="black",zorder=3)
        ax.text(r.longitude+.35,r.latitude+.25,r.primary_ba3_population,fontsize=7,zorder=4)
    ax.set_xlim(105,150); ax.set_ylim(-20,25); ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")
    ax.grid(color="white",lw=.8); ax.set_title("Robust contemporary migration edges (pooled q2.5 > 0.01)")
    savefig(fig,"ba3_robust_migration_network")

    # Concise audit.
    off=tab.loc[~tab.is_self]; robust=off.loc[off["robust_m_gt_0.01"]]
    with open(OUT/"summary.txt","w") as h:
        h.write(f"Chains: 5; retained samples/chain: 9000; pooled samples: 45000\n")
        h.write(f"Migration parameters converged (Rhat<=1.05 and ESS>=200): {off.converged.sum()}/{len(off)} off-diagonal\n")
        h.write(f"Robust edges (also pooled q2.5>0.01 and every chain median>0.01): {len(robust)}\n")
        h.write(f"Maximum off-diagonal Rhat: {off.rhat_rank_split.max():.4f}; minimum off-diagonal ESS: {off.ess_bulk.min():.1f}\n")
        for _,e in robust.sort_values("median",ascending=False).iterrows():
            h.write(f"{e.source} -> {e.recipient}: median={e['median']:.4f}, 95% CI={e.q025:.4f}-{e.q975:.4f}, Rhat={e.rhat_rank_split:.3f}, ESS={e.ess_bulk:.0f}\n")
    print((OUT/"summary.txt").read_text())

if __name__ == "__main__": main()
