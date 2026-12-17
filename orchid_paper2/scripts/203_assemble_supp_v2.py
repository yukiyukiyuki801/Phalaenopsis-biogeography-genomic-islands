#!/usr/bin/env python3
"""Assemble the supplementary figure set (2026-12-16) and run the nature-figure PDF audits.

FigS1-S4 are written directly by scripts/197-200 (R). This script:
  * FigS5: the author's-layout Zhang ancestral-range figure (scripts/216 output, used unchanged as vector),
    scaled to the 17-cm page; its panel letters are redrawn at the uniform 9.6-pt Helvetica-Bold size.
  * FigS6: dispersal-multiplier matrices a-c (scripts/201, R) stacked above the compact modal range-transition
    maps d-g (scripts/202, adapted copy of the author's 141b). Both sources are already 17 cm wide; vector kept.
  * PNG previews (400 dpi) of the composed PDFs; nature-figure audit_pdf_text / audit_figure_collisions on
    FigS1-S6 (JSON reports in figures_supp_v2/qa/).
Usage: python3 scripts/203_assemble_supp_v2.py
"""
import os
import subprocess, sys, json
from pathlib import Path
import pymupdf as fitz

R = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2")
OUT = R / "display_sources/figures_supp_v2"
SRC = OUT / "source"
SK = Path("/home/ps2327/.claude/skills/nature-figure/scripts")
PAGE_W = 17 / 2.54 * 72
LABEL_PT = 9.6


def save(doc, name):
    pdf = OUT / f"{name}.pdf"
    doc.save(pdf, garbage=3, deflate=True)
    pix = fitz.open(pdf)[0].get_pixmap(dpi=400, alpha=False)
    pix.save(OUT / f"{name}.png")
    print("wrote", pdf, f"{doc[0].rect.width / 72 * 2.54:.1f} x {doc[0].rect.height / 72 * 2.54:.1f} cm")


# ---- FigS5 -------------------------------------------------------------------------------------
s5 = R / "display_sources/source_data/fig2_layout/FigS5b_newtree_zhang.pdf"
src = fitz.open(s5)
p = src[0]
scale = PAGE_W / p.rect.width
letters = []
for b in p.get_text("dict")["blocks"]:
    for l in b.get("lines", []):
        for sp in l["spans"]:
            if sp["text"].strip() in ("a", "b", "c") and sp["size"] >= 20 and "Bold" in sp["font"]:
                letters.append((sp["text"].strip(), fitz.Rect(sp["bbox"]), sp["origin"]))
assert sorted(x[0] for x in letters) == ["a", "b", "c"], letters
for _, r, _ in letters:
    p.add_redact_annot(r, fill=None)
p.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                   text=fitz.PDF_REDACT_TEXT_REMOVE)
for t, r, o in letters:
    p.insert_text(fitz.Point(r.x0, o[1]), t, fontsize=LABEL_PT / scale, fontname="hebo")
doc = fitz.open()
pg = doc.new_page(width=PAGE_W, height=p.rect.height * scale)
pg.show_pdf_page(pg.rect, src, 0)
save(doc, "FigS5")

# ---- FigS6 -------------------------------------------------------------------------------------
top = fitz.open(SRC / "FigS6abc_dispersal_multipliers.pdf")
maps = fitz.open(SRC / "modal_maps_givnish/givnish_modal_ancestral_range_transitions_time_panels_species_psa_retention_loop.pdf")
h1 = top[0].rect.height * PAGE_W / top[0].rect.width
h2 = maps[0].rect.height * PAGE_W / maps[0].rect.width
gap = 4
doc = fitz.open()
pg = doc.new_page(width=PAGE_W, height=h1 + gap + h2)
pg.show_pdf_page(fitz.Rect(0, 0, PAGE_W, h1), top, 0)
pg.show_pdf_page(fitz.Rect(0, h1 + gap, PAGE_W, h1 + gap + h2), maps, 0)
save(doc, "FigS6")

# ---- audits ------------------------------------------------------------------------------------
summary = {}
for i in range(1, 7):
    f = OUT / f"FigS{i}.pdf"
    a = subprocess.run([sys.executable, str(SK / "audit_pdf_text.py"), str(f), "--min-pt", "6"],
                       capture_output=True, text=True)
    c = subprocess.run([sys.executable, str(SK / "audit_figure_collisions.py"), str(f),
                        "--json-out", str(OUT / f"qa/FigS{i}.collision-audit.json"),
                        "--overlay-pdf", str(OUT / f"qa/FigS{i}.collision-audit.pdf")], capture_output=True, text=True)
    spans = [(round(sp["size"], 2), sp["text"]) for b in fitz.open(f)[0].get_text("dict")["blocks"]
             for l in b.get("lines", []) for sp in l["spans"] if sp["text"].strip()]
    small = sorted({x for x in spans if x[0] < 6})
    summary[f"FigS{i}"] = dict(pymupdf_min_span_pt=min(x[0] for x in spans), pymupdf_spans_below_6pt=small[:40],text_exit=a.returncode, text=a.stdout.strip().splitlines()[-6:],
                               collision_exit=c.returncode, collision=c.stdout.strip().splitlines()[:8])
(OUT / "qa/audit_summary.json").write_text(json.dumps(summary, indent=1))
for k, v in summary.items():
    print(k, "text exit", v["text_exit"], "| collision exit", v["collision_exit"], "| min span pt", v["pymupdf_min_span_pt"],
          "| spans < 6 pt:", len(v["pymupdf_spans_below_6pt"]))
    print("   ", " / ".join(v["text"][-3:]))
    print("   ", " / ".join(v["collision"][:3]))
