#!/usr/bin/env python3
"""Assemble the manuscript figure set (items owned by this script):
Fig. 1, 2, 3 (placeholder), S1-S7, S9, S10, S12 (placeholder), S14, S16, S19, S20, S21.
(Fig. S15 is drawn by scripts/187; Fig. 4, 5, S8, S11, S13, S17, S18 are built elsewhere.)

Approach follows plan_manuscript_section/assemble_manuscript_package_v2.py: source PDFs are
placed as vectors with PyMuPDF (show_pdf_page), no analysis is rerun. Changes from v2:
  * row layouts (panels in a row share one height), optional clipping of a source page
    (to drop titles inside the artwork or empty margins: 'auto' crops to inked content);
  * existing panel letters inside a source can be removed by text redaction (graphics and
    images untouched) and redrawn as bold lowercase letters, so that composite figures carry
    one continuous a, b, c ... sequence;
  * PNGs are rendered from the assembled PDF (300 dpi at 17 cm width, min. 2,000 px).

Usage: python3 scripts/188_assemble_figures.py [ITEM ...]   (default: all items)
Writes only to display_sources/{figures,qa}/ and appends rows to
display_sources/qa/figure_sources_188.tsv.
"""
import hashlib, io, json, shutil, sys
from pathlib import Path
import fitz
from PIL import Image

BASE = Path(__file__).resolve().parents[1]
PKG = BASE / "display_sources"
FIG = PKG / "figures"; QA = PKG / "qa"
FIG.mkdir(parents=True, exist_ok=True); QA.mkdir(parents=True, exist_ok=True)
PAGE_W = 1200.0            # pt; printed at 17 cm => scale 0.40
LABEL_PT = 24.0            # ~9.7 pt bold at 17 cm
GAP = 18.0; MARGIN = 10.0

BG = "29_newtree_reruns/biogeobears/"
TREE = "24_rad_beast_orc_nuclear/final_summary/"
ECO_OLD = "28_ecoevolity/superseded_v3_geographic_pairs/figures/"
SNV = "results/rad_locus_statistics_snvonly/plots/"
# journal-size re-renders of the 106c figures (scripts/189; same fits, same selected model)
RR = "display_sources/source_data/"
LEG2C = RR + "fig2c_compact_state_legend.pdf"


def make_fig2c_legend():
    """Compact colour key for Fig. 2c drawn from the 106c legend table (state colours) and the
    species palette used by 106c. Single-region colours are keyed on the map (Fig. 2b)."""
    import csv
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    tsv = BASE / RR / "biogeobears_givnish_all24/figures/newtree_givnish_graph_connected_all24_biogeobears_state_color_legend.tsv"
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    pal = list(csv.DictReader(open(BASE / "19_biogeobears/fix_v2_config/species_palette_figS16.tsv"), delimiter="\t"))
    names = {"PAM": "P. amabilis (PAM)", "PAP": "P. aphrodite (PAP)", "PSA": "P. sanderiana (PSA)"}
    single = [r for r in rows if r["state_type"] == "single region"]
    multi = [r for r in rows if r["state_type"] != "single region"]
    fig = plt.figure(figsize=(3.9, 2.45)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    fs = 6.5; dy = 0.058; st = dict(x=0.0, y=0.965)

    def head(t):
        ax.text(st["x"] + 0.01, st["y"], t, fontsize=fs + 0.5, fontweight="bold", va="center"); st["y"] -= dy * 1.1

    def box(col, lab):
        ax.add_patch(Rectangle((st["x"] + 0.02, st["y"] - 0.02), 0.04, 0.04, facecolor=col, edgecolor="black", lw=0.4))
        ax.text(st["x"] + 0.08, st["y"], lab, fontsize=fs, va="center"); st["y"] -= dy

    head("Single-region ranges")
    for r in single:
        box(r["color"], f"{r['state_code']}  {r['regions']}")
    box("#FFFFFF", "D  Greater Negros-Panay (not sampled)")
    st.update(x=0.585, y=0.965)
    head("Tip-label colour")
    for r in pal:
        ax.text(st["x"] + 0.02, st["y"], names[r["species"]], color=r["color"], fontsize=fs, fontweight="bold",
                va="center", style="italic"); st["y"] -= dy
    st["y"] -= dy * 0.3; head("Multi-region ranges")
    for r in multi:
        box(r["color"], "Other (< 0.01, pooled)" if r["state_code"] == "other" else r["state_code"])
    out = BASE / LEG2C
    fig.savefig(out); plt.close(fig)


def P(src, label="", clip=None, top=0.0, bottom=0.0, relabel=None, strip=(), right=0.0):
    """Panel spec. clip: None | 'auto' | (x0,y0,x1,y1) in source pt. top/bottom: pt removed
    before auto-cropping. relabel: {old_letter: new_letter} for letters already in the source
    (redacted and redrawn in bold at the same place). strip: additional text strings to redact."""
    return dict(src=src, label=label, clip=clip, top=top, bottom=bottom, relabel=relabel or {}, strip=strip, right=right)


SPECS = {
    # Fig. 1 (revised 2026-12-16, author decision): a = author's native-style SplitsTree network (scripts/58),
    # b = author's original BA3-SNPs pooled migration map (current migration), one row; Dsuite -> Appendix S1.
    "Fig1": dict(rows=[[P("results/neighbornet/splitstree_170_individuals_neighbornet_species_colored_native_style_palette2.pdf", "a", clip="auto"),
                        P(RR + "Fig1b_ba3_fig3style.pdf", "b", clip="auto")]]),   # scripts/218: original BA3 edges, Fig. 3a map style
    # Fig. 2 (2026-12-16, author decision): author's layout (fig2_layout_helpers) on the new tree, scripts/216;
    # source letters a-c are replaced by the uniform Helvetica-Bold panel letters.
    "Fig2": dict(rows=[[P(RR + "fig2_layout/Fig2_newtree.pdf", relabel={"a": "a", "b": "b", "c": "c"})]]),
    "Fig3_PLACEHOLDER_9pairs": dict(rows=[[P(ECO_OLD + "ecoevolity_pairs_map.pdf", relabel={"a": "a", "b": "b"})],
                                          [P(ECO_OLD + "ecoevolity_shared_divergence.pdf", relabel={"a": "c", "b": "d", "c": "e"})]],
                                    widths=[0.86, 0.74]),
    "FigS1": dict(rows=[[P("15_ortholog_phylogenomics/single_copy_dating/plots/single_copy_mcmctree_givnish_multipoint_geological_time.pdf", "a", clip="auto", top=44)],
                        [P("15_ortholog_phylogenomics/single_copy_dating/plots/single_copy_mcmctree_zhang_multipoint_geological_time.pdf", "b", clip="auto", top=44)]]),
    "FigS2": dict(copy=TREE + "figures/orc_nuclear_trace_density.pdf"),
    "FigS3": dict(rows=[[P(TREE + "figures/orc_nuclear_mcc_node_ages_hpd.pdf", relabel={"a": "a", "b": "b"}),
                         P(TREE + "figures/orc_nuclear_mcc_node_support.pdf", relabel={"a": "c", "b": "d"})]]),
    "FigS4": dict(copy=TREE + "figures/orc_nuclear_posterior_tree_cloud.pdf"),
    "FigS5": dict(copy=TREE + "tree_summaries/orc_nuclear_tanglegram.pdf"),
    "FigS6": dict(copy="29_newtree_reruns/plastid_vs_nuclear/beast_plastid_vs_nuclear_tanglegram_givnish.pdf"),
    "FigS7": dict(rows=[[P("19_biogeobears/graph_connected_max3_download_figures/allowed_graph_connected_2_region_ranges_panels.pdf", "a", clip="auto", top=36),
                         P("19_biogeobears/graph_connected_max3_download_figures/allowed_graph_connected_3_region_ranges_panels.pdf", "b", clip="auto", top=34)]],
                  png_width=4000),
    "FigS9": dict(rows=[[P(RR + "biogeobears_zhang_all24/figures/newtree_zhang_graph_connected_all24_biogeobears_pies_geology_sealevel.pdf", "a", clip="auto")],
                        [P(BG + "zhang/all24/figures/newtree_zhang_graph_connected_all24_biogeobears_state_color_legend.pdf", "b", clip="auto")]]),
    # 2026-12-16: maps redrawn under the all24 best model DIVALIKEJ_ADJW (scripts/191); the earlier
    # LGM3W source (givnish/modal_range_transition_maps/) is kept as figures/FigS10_LGM3W_superseded.*
    "FigS10": dict(copy=BG + "givnish/all24/modal_range_transition_maps_DIVALIKEJ_ADJW/givnish_modal_ancestral_range_transitions_time_panels_species_psa_retention_loop.pdf"),
    "FigS12_PLACEHOLDER_9pairs": dict(copy=ECO_OLD + "ecoevolity_times_all_priors.pdf"),
    "FigS14": dict(copy="25_robustness/fix07/ba3_supplement/FigS_BA3_convergence.pdf"),
    "FigS16": dict(copy=SNV + "manuscript/FigS16_snvonly_locus_statistics_violins.pdf"),
    "FigS19": dict(copy="19_local_genealogy/plots_v2/pap_psa_all650_genealogy_comparison_main_v3_snvonly.pdf"),
    "FigS20": dict(copy="19_local_genealogy/plots_v2/pap_psa_representative_rad_trees_all_classes_diagonal_v3_snvonly.pdf"),
    # geography test of Dsuite excess sharing, moved from Fig. 1c (2026-12-16)
    "FigS22": dict(copy="29_newtree_reruns/dsuite/fig1/Fig1c_geography_test_v2b.pdf"),
    "FigS21": dict(rows=[[P(SNV + "rad_locus_outlier_venn_pair_and_species_top5.pdf", relabel={c: c for c in "abcde"})],
                         [P(SNV + "rad_pair_species_outlier_overlap_permutation_barplot_95threshold.pdf",
                            relabel=dict(zip("abcde", "fghij")))]]),
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ink_bbox(page, region):
    """Bounding box (pt) of non-white pixels inside region."""
    z = 1.5
    pix = page.get_pixmap(matrix=fitz.Matrix(z, z), clip=region, alpha=False)
    im = Image.frombytes("RGB", [pix.width, pix.height], pix.samples).convert("L")
    bb = im.point(lambda v: 255 if v < 245 else 0).getbbox()
    if bb is None:
        return region
    pad = 4
    return fitz.Rect(region.x0 + bb[0] / z - pad, region.y0 + bb[1] / z - pad,
                     region.x0 + bb[2] / z + pad, region.y0 + bb[3] / z + pad) & region


def prepare(panel, log):
    """Return (doc_with_redactions, clip_rect, letters_to_draw[(Rect, letter, size)])."""
    src = fitz.open(BASE / panel["src"])
    assert len(src) == 1, (panel["src"], len(src))
    doc = fitz.open(); doc.insert_pdf(src); page = doc[0]
    letters = []
    if panel["relabel"] or panel["strip"]:
        words = page.get_text("words")
        # panel letters = single-letter words; take the ones in the top-left of their row,
        # identified as single lowercase letters whose bbox height >= 0.8 x the tallest such letter
        cands = [w for w in words if w[4] in panel["relabel"]]
        if cands:
            hmax = max(w[3] - w[1] for w in cands)
            cands = [w for w in cands if (w[3] - w[1]) >= 0.8 * hmax]
        found = {}
        for w in sorted(cands, key=lambda w: (w[1], w[0])):
            found.setdefault(w[4], []).append(w)
        for old, new in panel["relabel"].items():
            ws = found.get(old, [])
            assert len(ws) == 1, f"{panel['src']}: letter {old!r} found {len(ws)} times: {ws}"
            w = ws[0]; r = fitz.Rect(w[:4])
            page.add_redact_annot(r, fill=False)
            letters.append((r, new, r.height))
            log.append(f"relabel {panel['src']} {old}->{new} at {tuple(round(v,1) for v in w[:4])}")
        for s in panel["strip"]:
            for r in page.search_for(s):
                page.add_redact_annot(r, fill=False); log.append(f"strip {s!r} in {panel['src']}")
        page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                              text=fitz.PDF_REDACT_TEXT_REMOVE)
    full = page.rect
    region = fitz.Rect(full.x0, full.y0 + panel["top"], full.x1 - panel["right"], full.y1 - panel["bottom"])
    if panel["clip"] == "auto":
        clip = ink_bbox(page, region)
        for r, _, _ in letters:  # never crop away a relabelled letter
            clip |= r
    elif panel["clip"] is None:
        clip = region
    else:
        clip = fitz.Rect(panel["clip"])
    return doc, clip, letters


def build(name, spec, manifest, log):
    out_pdf = FIG / f"{name}.pdf"
    if "copy" in spec:
        src = BASE / spec["copy"]
        d = fitz.open(src); assert len(d) == 1, (name, len(d)); d.close()
        shutil.copy2(src, out_pdf)
        manifest.append((name, "", spec["copy"], sha(src)))
    else:
        rows = spec["rows"]; widths = spec.get("widths", [1.0] * len(rows))
        placed = []; y = MARGIN
        for row, wfrac in zip(rows, widths):
            preps = [prepare(p, log) for p in row]
            has_lab = any(p["label"] for p in row)
            lab_h = LABEL_PT * 1.15 if has_lab else 0
            avail = (PAGE_W - 2 * MARGIN) * wfrac - GAP * (len(row) - 1)
            h = avail / sum(c.width / c.height for _, c, _ in preps)
            x = MARGIN + ((PAGE_W - 2 * MARGIN) - (avail + GAP * (len(row) - 1))) / 2
            for p, (doc, clip, letters) in zip(row, preps):
                w = clip.width / clip.height * h
                rect = fitz.Rect(x, y + lab_h, x + w, y + lab_h + h)
                placed.append((p, doc, clip, letters, rect)); x += w + GAP
            y += lab_h + h + GAP
        page_h = y - GAP + MARGIN
        out = fitz.open(); page = out.new_page(width=PAGE_W, height=page_h)
        for p, doc, clip, letters, rect in placed:
            page.show_pdf_page(rect, doc, 0, clip=clip, keep_proportion=True)
            s = rect.width / clip.width
            if p["label"]:
                page.insert_text((rect.x0 - 2, rect.y0 - 6), p["label"], fontsize=LABEL_PT, fontname="hebo")
            for r, new, hgt in letters:
                fs = LABEL_PT  # uniform panel-letter size in every figure (author request 2026-12-16)
                bx = rect.x0 + (r.x0 - clip.x0) * s; by = rect.y0 + (r.y1 - clip.y0) * s
                page.insert_text((bx, by - 0.15 * hgt * s), new, fontsize=fs, fontname="hebo")
            manifest.append((name, p["label"] or ",".join(p["relabel"].values()), p["src"], sha(BASE / p["src"])))
        out.save(out_pdf, garbage=4, deflate=True); out.close()
    # PNG: 300 dpi at 17 cm print width (>= 2,000 px wide)
    d = fitz.open(out_pdf); pg = d[0]
    z = max(spec.get('png_width', 2008) / pg.rect.width, 1.0)
    pix = pg.get_pixmap(matrix=fitz.Matrix(z, z), alpha=False)
    pix.save(FIG / f"{name}.png")
    geom = dict(figure=name, width_pt=pg.rect.width, height_pt=pg.rect.height, png_px=[pix.width, pix.height],
                aspect_h_over_w=round(pg.rect.height / pg.rect.width, 3))
    d.close()
    return geom


def main():
    items = sys.argv[1:] or list(SPECS)
    if "Fig2" in items:
        make_fig2c_legend()
    manifest, log, geoms = [], [], []
    for name in items:
        print("building", name, flush=True)
        geoms.append(build(name, SPECS[name], manifest, log))
    with open(QA / "figure_sources_188.tsv", "a") as fh:
        for row in manifest:
            fh.write("\t".join(row) + "\n")
    with open(QA / "assembly_log_188.txt", "a") as fh:
        fh.write("\n".join(log) + "\n")
        fh.write("\n".join(json.dumps(g) for g in geoms) + "\n")
    print("\n".join(log))
    for g in geoms: print(g)


if __name__ == "__main__":
    main()
