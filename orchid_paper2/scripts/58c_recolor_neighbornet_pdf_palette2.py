#!/usr/bin/env python3
"""Swap the species label fill colours in the final native-style SplitsTree PDFs (scripts/58) to the author's
2026-12-16 palette: PAM #0072B2 -> #D55E00, PAP #D55E00 -> #009E73, PSA #009E73 -> #7B2CBF.
Only the three label 'rg' operators change; geometry, fonts and edges are untouched. Writes *_palette2.pdf/png."""
import os
import fitz
from pathlib import Path
R = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2/results/neighbornet")
f = lambda h: " ".join(f"{int(h[i:i+2],16)/255:.6g}" for i in (1, 3, 5)).encode() + b" rg"
SWAP = {b"0 0.447059 0.698039 rg": f("#D55E00"), b"0.835294 0.368627 0 rg": f("#009E73"), b"0 0.619608 0.45098 rg": f("#7B2CBF")}
for stem in ["splitstree_170_individuals_neighbornet_species_colored_native_style", "splitstree_29_populations_neighbornet_species_colored_native_style"]:
    d = fitz.open(R / f"{stem}.pdf")
    for pg in d:
        for x in pg.get_contents():
            s = d.xref_stream(x)
            for i, k in enumerate(SWAP): s = s.replace(k, b"@@%d@@" % i)   # two-step swap avoids chained replacement
            for i, v in enumerate(SWAP.values()): s = s.replace(b"@@%d@@" % i, v)
            d.update_stream(x, s)
    d.save(R / f"{stem}_palette2.pdf"); d[0].get_pixmap(dpi=300).save(R / f"{stem}_palette2.png"); print(stem)
