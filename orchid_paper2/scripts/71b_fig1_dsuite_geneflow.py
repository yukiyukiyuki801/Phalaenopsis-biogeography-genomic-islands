#!/usr/bin/env python3
"""Fig. 1 (v2): NeighborNet (a), Dsuite interspecific excess allele sharing map (b), geography test (c).

Code review area 07 fix (2026-12-14). Replaces the BA3 map (71_plot_ba3_pooled_migration.py)
in main-text Fig. 1b; BA3 moves to the Supplement (74b_ba3_supplement_convergence.py).

Inputs:
  --per-trio   per-trio table written by 156b_dsuite_geography_test.py (n>=3 population run)
  --geo        156b summary for the same run (species strata), for rho and permutation p in c
  --meta       individual table with id, pop, species, longitude, latitude
  --neighbornet  SplitsTree native PDF for panel a (labels already coloured by species)
Links in b: FDR-significant (BH q < alpha, two-tailed Dsuite p) tree-consistent trios
((P1,P2),P3) in which P1 and P2 are conspecific and P3 belongs to another species. Each link joins
P2 (the population with excess sharing) and P3. Dsuite does not give the direction of gene flow,
so links are undirected. Line width = median f4-ratio over the significant trios for that pair;
when both orientations occur, the larger median is kept and the counts are summed.

Species palette = main-figure convention (FigS16, script 43): PAM #0072B2, PAP #D55E00, PSA #009E73.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

R = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--per-trio", default=str(R / "25_robustness/fix07/dsuite_geo/geo_min3_oldtree_per_trio.tsv"))
ap.add_argument("--geo", default=str(R / "25_robustness/fix07/dsuite_geo/geo_min3_oldtree_strata-species.tsv"))
ap.add_argument("--subset", default="P3_other_species")
ap.add_argument("--meta", default=str(R / "results/neighbornet/individual_metadata.tsv"))
ap.add_argument("--neighbornet", default=str(R / "results/neighbornet/splitstree_170_individuals_neighbornet_species_colored_native_style.pdf"))
ap.add_argument("--boundaries", default=str(R / "18_contemporary_migration/inputs/map_boundaries_geojson"))
ap.add_argument("--min-n", type=int, default=3, help="individuals per population used in the Dsuite run")
ap.add_argument("--alpha", type=float, default=0.05)
ap.add_argument("--outdir", default=str(R / "25_robustness/fix07/fig1"))
a = ap.parse_args()
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)

SPC = {"PAM": "#0072B2", "PAP": "#D55E00", "PSA": "#009E73"}
PAIRC = {"PAM-PAP": "#AA4499", "PAM-PSA": "#44AA99", "PAP-PSA": "#999933"}
MARK = {"PAM": "o", "PAP": "^", "PSA": "s"}
DS2ORIG = {"PAL": "PALam", "PALp": "PALap"}
LW0, LWK = 0.3, 9.0                       # drawn width = LW0 + LWK * f4  (legend uses the same function)
lw_of = lambda f4: LW0 + LWK * f4

# ---------- data ----------
meta = pd.read_csv(a.meta, sep="\t")
pops = meta.groupby("pop").agg(lon=("longitude", "mean"), lat=("latitude", "mean"), n=("id", "size"), sp=("species", "first"))
if pops.groupby(level=0).sp.nunique().max() > 1:
    raise SystemExit("a population mixes species")
t = pd.read_csv(a.per_trio, sep="\t")
for c in ("P1", "P2", "P3"):
    t[c] = t[c].map(lambda x: DS2ORIG.get(x, x))
analysed = set(t.P1) | set(t.P2) | set(t.P3)
bad = analysed - set(pops.index)
if bad:
    raise SystemExit(f"trio populations missing from metadata: {bad}")
if (pops.loc[sorted(analysed), "n"] < a.min_n).any():
    raise SystemExit("per-trio file contains populations below --min-n")
if not np.allclose(t.q_BH < a.alpha, t.sig_FDR05.astype(bool)):
    raise SystemExit("--alpha differs from the alpha used by 156b")

sel = t[(t[a.subset] == 1) & (t.sig_FDR05 == 1) & (t.sp1 == t.sp2)].copy()
sel["pair_key"] = [tuple(sorted((x, y))) for x, y in zip(sel.P2, sel.P3)]
links = []
for key, d in sel.groupby("pair_key"):
    meds = d.groupby(["P2", "P3"]).f4_ratio.median()
    sp = "-".join(sorted({pops.loc[key[0], "sp"], pops.loc[key[1], "sp"]}))
    tested = t[(t[a.subset] == 1) & (t.sp1 == t.sp2) & (((t.P2 == key[0]) & (t.P3 == key[1])) | ((t.P2 == key[1]) & (t.P3 == key[0])))]
    links.append({"pop_a": key[0], "pop_b": key[1], "species_pair": sp, "n_sig_trios": len(d), "n_tested_trios": len(tested),
                  "f4_median_max_orientation": meds.max(), "f4_max": d.f4_ratio.max(), "D_median": d.D.median(),
                  "orientations": ";".join(f"{p2}>{p3}" for p2, p3 in meds.index)})
links = pd.DataFrame(links).sort_values("f4_median_max_orientation")
links.to_csv(out / "Fig1b_dsuite_links.tsv", sep="\t", index=False, float_format="%.4g")
geo = pd.read_csv(a.geo, sep="\t").set_index("subset").loc[a.subset]

# ---------- panels b and c (v2b: drawn at final size for a 17-cm double-column figure) ----------
PT = 1 / 72
W = 482.0                                   # 17 cm in points
plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.default": "it"})
F4 = r"$f_4$-ratio"
BW, BH = 240.0, 300.0                       # panel b (map + legend strip)
fig = plt.figure(figsize=(BW * PT, BH * PT))
axb = fig.add_axes([0.13, 0.27, 0.85, 0.71])
axb.set_facecolor("#f7f7f7")
for gf in sorted(Path(a.boundaries).glob("*.json")):
    gj = json.loads(gf.read_text())
    for feat in gj.get("features", []):
        geom = feat.get("geometry") or {}
        polys = geom.get("coordinates", []) if geom.get("type") == "MultiPolygon" else [geom.get("coordinates", [])]
        for poly in polys:
            for ring in poly:
                r_ = np.asarray(ring)
                if r_.ndim == 2 and len(r_) > 1:
                    axb.fill(r_[:, 0], r_[:, 1], color="#e4e4e4", lw=0, zorder=0)
                    axb.plot(r_[:, 0], r_[:, 1], color="#8a8a8a", lw=0.2, zorder=1)
# PAM-PAP links (the majority) are drawn first and more transparent so PSA links stay visible.
ALPHA = {"PAM-PAP": 0.35, "PAM-PSA": 0.85, "PAP-PSA": 0.9}
ZO = {"PAM-PAP": 2, "PAM-PSA": 3, "PAP-PSA": 3}
for _, l in links.iterrows():
    A, B = pops.loc[l.pop_a], pops.loc[l.pop_b]
    axb.add_patch(FancyArrowPatch((A.lon, A.lat), (B.lon, B.lat), connectionstyle="arc3,rad=0.18", arrowstyle="-",
                                  lw=lw_of(l.f4_median_max_orientation), color=PAIRC[l.species_pair], alpha=ALPHA[l.species_pair],
                                  shrinkA=2, shrinkB=2, zorder=ZO[l.species_pair]))
for name, r in pops.iterrows():
    inc = name in analysed
    axb.scatter(r.lon, r.lat, s=18 if inc else 9, marker=MARK[r.sp], zorder=4, linewidths=0.4,
                facecolor=SPC[r.sp] if inc else "white", edgecolor="black" if inc else SPC[r.sp])
OFF = {"APY": (-12, 1), "CAG": (4, -4), "APL": (4, 0), "ILO": (-13, 4), "FUG": (3, 3), "BAT": (3, 1), "AUR": (4, 1),
       "CAS": (4, -5), "MAD": (-13, -2), "GAB": (-12, -3), "MDO": (-13, -3), "MAR": (3, -5), "BUE": (4, 1), "LAM": (-5, -7),
       "MDA": (-14, -2), "DO": (3, 1), "PALap": (-19, 2), "PALam": (-20, -2), "AMB": (-5, 4), "QL": (-6, 4)}
for name, r in pops.iterrows():
    dx, dy = OFF.get(name, (3, 2))
    axb.annotate(name, (r.lon, r.lat), xytext=(dx, dy), textcoords="offset points", fontsize=4.5,
                 color="black" if name in analysed else "0.45", zorder=5)
axb.set_xlim(104, 150); axb.set_ylim(-19, 24.5); axb.set_aspect(1.0)
axb.set_xlabel("Longitude (°E)", fontsize=6, labelpad=1); axb.set_ylabel("Latitude (°N)", fontsize=6, labelpad=1)
axb.tick_params(labelsize=5.5, length=2, pad=1)
sp_h = [Line2D([0], [0], marker=MARK[s], color="w", markerfacecolor=SPC[s], markeredgecolor="black", markersize=4, label=s) for s in SPC]
sp_h.append(Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="0.4", markersize=3.5, label=f"n < {a.min_n}, not tested"))
pr_h = [Line2D([0], [0], color=PAIRC[k], lw=1.8, alpha=ALPHA[k], label=k.replace("-", "–")) for k in PAIRC if k in set(links.species_pair)]
fvals = [0.05, 0.15, 0.30]
w_h = [Line2D([0], [0], color="0.35", lw=lw_of(v), label=f"{v:.2f}") for v in fvals]   # same width function as the links
kw = dict(fontsize=5.5, title_fontsize=5.8, frameon=False, handlelength=1.6, labelspacing=0.25, borderaxespad=0)
l1 = fig.legend(handles=sp_h, loc="upper left", bbox_to_anchor=(0.02, 0.20), title="Population", **kw)
l2 = fig.legend(handles=pr_h, loc="upper left", bbox_to_anchor=(0.40, 0.20), title="Species pair", **kw)
l3 = fig.legend(handles=w_h, loc="upper left", bbox_to_anchor=(0.72, 0.20), title=F4, **kw)
for l_ in (l1, l2, l3):
    l_._legend_box.align = "left"
fig.savefig(out / "Fig1b_dsuite_map_v2b.pdf"); fig.savefig(out / "Fig1b_dsuite_map_v2b.png", dpi=600, facecolor="white")
plt.close(fig)

CW, CH = W, 150.0
figc = plt.figure(figsize=(CW * PT, CH * PT))
axc = figc.add_axes([0.085, 0.22, 0.90, 0.72])
sub = t[(t[a.subset] == 1)]
ns = sub[sub.sig_FDR05 == 0]; ss = sub[sub.sig_FDR05 == 1]
axc.scatter(ns.log_d13_over_d23, ns.f4_ratio, s=4, color="0.75", lw=0)
sp_pair = ["-".join(sorted((x, y))) for x, y in zip(ss.sp2, ss.sp3)]
axc.scatter(ss.log_d13_over_d23, ss.f4_ratio, s=7, c=[PAIRC.get(k, "k") for k in sp_pair], lw=0)
axc.axvline(0, color="k", lw=0.5, ls=":", zorder=0)
axc.set_xlabel(r"log[$d$(P1,P3) / $d$(P2,P3)]   (> 0: P2 closer to P3)", fontsize=6.5)
axc.set_ylabel(F4 + " (P2 excess with P3)", fontsize=6.5)
axc.text(0.015, 0.97, rf"Spearman $\rho$ = {geo.spearman_rho:.2f}; permutation $p$ = {geo['p_rho(one-sided)']:.3f}" "\n"
                      f"{int(geo.n_trios)} trios, P3 from a third species; grey: $q$ ≥ 0.05",
         transform=axc.transAxes, va="top", fontsize=6, bbox=dict(fc="white", ec="none", alpha=0.9, pad=1.5), zorder=5)
axc.tick_params(labelsize=6, length=2, pad=1)
for s_ in ("top", "right"):
    axc.spines[s_].set_visible(False)
figc.savefig(out / "Fig1c_geography_test_v2b.pdf"); figc.savefig(out / "Fig1c_geography_test_v2b.png", dpi=600, facecolor="white")
plt.close(figc)

# ---------- panel a: SplitsTree network; individual labels replaced by species-coloured tip dots ----------
# At 17 cm the 170 native labels would be < 2 pt, so they are removed (redaction keeps line art)
# and a dot in the label's species colour is drawn at each label position.
na = pymupdf.open(a.neighbornet); pa = na[0]
spec_by_id = dict(zip(meta.id, meta.species))
tips = []
for b_ in pa.get_text("dict")["blocks"]:
    for ln in b_.get("lines", []):
        for sp_ in ln["spans"]:
            lab = sp_["text"].strip()
            if lab in spec_by_id:
                tips.append((lab, pymupdf.Rect(sp_["bbox"])))
if len(tips) != len(spec_by_id):
    raise SystemExit(f"found {len(tips)} tip labels in the NeighborNet PDF, expected {len(spec_by_id)}")
for _, r_ in tips:
    pa.add_redact_annot(r_)
pa.apply_redactions(images=0, graphics=0, text=0)
pix = pa.get_pixmap(matrix=pymupdf.Matrix(1, 1), alpha=False)
arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
yy, xx = np.where(np.any(arr[:, :, :3] < 242, axis=2))
pts = np.array([[(r_.x0 + r_.x1) / 2, (r_.y0 + r_.y1) / 2] for _, r_ in tips])
x0 = min(xx.min(), pts[:, 0].min()) - 6; x1 = max(xx.max(), pts[:, 0].max()) + 6
y0 = min(yy.min(), pts[:, 1].min()) - 6; y1 = max(yy.max(), pts[:, 1].max()) + 6
clip = pymupdf.Rect(max(0, x0), max(0, y0), min(pa.rect.width, x1), min(pa.rect.height, y1))

# ---------- composite at 17 cm ----------
M = 4.0; G = 6.0; TOP = 10.0
pb = pymupdf.open(out / "Fig1b_dsuite_map_v2b.pdf"); pc = pymupdf.open(out / "Fig1c_geography_test_v2b.pdf")
wa = W - BW - G - M
sa = min(wa / clip.width, (BH - 30) / clip.height)
H = TOP + BH + G + CH + M
doc = pymupdf.open(); page = doc.new_page(width=W, height=H)
ra = pymupdf.Rect(M, TOP + 4, M + clip.width * sa, TOP + 4 + clip.height * sa)
page.show_pdf_page(ra, na, 0, clip=clip)
def hexrgb(h): return tuple(int(h[i:i + 2], 16) / 255 for i in (1, 3, 5))
for lab, r_ in tips:
    cx = ra.x0 + ((r_.x0 + r_.x1) / 2 - clip.x0) * sa; cy = ra.y0 + ((r_.y0 + r_.y1) / 2 - clip.y0) * sa
    page.draw_circle((cx, cy), 1.5, color=None, fill=hexrgb(SPC[spec_by_id[lab]]), width=0)
# legend for a
lx, ly = M + 6, TOP + BH - 40
for k, s in enumerate(SPC):
    cy = ly + k * 10
    page.draw_circle((lx + 3, cy - 2.2), 2.4, color=None, fill=hexrgb(SPC[s]), width=0)
    n_s = sum(v == s for v in spec_by_id.values())
    page.insert_text((lx + 9, cy), f"{s} (n = {n_s})", fontsize=6, fontname="helv")
rb = pymupdf.Rect(W - BW, TOP, W, TOP + BH)
page.show_pdf_page(rb, pb, 0)
rc = pymupdf.Rect(0, TOP + BH + G, W, TOP + BH + G + CH)
page.show_pdf_page(rc, pc, 0)
for lab_, (x_, y_) in {"a": (M, TOP + 2), "b": (W - BW + 2, TOP + 2), "c": (M, TOP + BH + G + 6)}.items():
    page.insert_text((x_, y_), lab_, fontsize=10, fontname="hebo")
doc.save(out / "Fig1_v2b.pdf", garbage=4, deflate=True)
page.get_pixmap(matrix=pymupdf.Matrix(600 / 72, 600 / 72), alpha=False).save(out / "Fig1_v2b.png")
(out / "Fig1_v2b_layout.json").write_text(json.dumps({"page_pt": [W, H], "page_cm": [W / 72 * 2.54, H / 72 * 2.54],
    "panel_rects_pt": {"a": list(ra), "b": list(rb), "c": list(rc)},
    "panel_a_note": "native SplitsTree tip labels removed by redaction (line art kept); species-coloured dots at label positions",
    "sources": {"a": a.neighbornet, "b": str(out / "Fig1b_dsuite_map_v2b.pdf"), "c": str(out / "Fig1c_geography_test_v2b.pdf")}}, indent=2))
print(f"links: {len(links)} ({links.species_pair.value_counts().to_dict()}); significant trios used: {len(sel)}")
print(f"rho={geo.spearman_rho:.3f} p={geo['p_rho(one-sided)']:.4f} n_trios={int(geo.n_trios)}; page {W/72*2.54:.1f} x {H/72*2.54:.1f} cm")
