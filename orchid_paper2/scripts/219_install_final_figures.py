#!/usr/bin/env python3
"""Install the final figure set into display_sources/figures/ (2026-12-16).
Main figures are already written there by scripts 177/179/180/181/188/216. Supplementary figures are built in
figures_supp_v2/ by scripts 197-212 and 203 under working numbers; they are copied here under their final
numbers, ordered by first citation in Methods/Results. Old supplementary files are moved (never deleted) to
archive/figures_old_supp_numbering/."""
import os
import shutil, re
from pathlib import Path
J = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2/display_sources")
FIG, V2, ARC = J / "figures", J / "figures_supp_v2", J / "archive/figures_old_supp_numbering"
MAP = {"FigS1": "FigS1", "FigS2": "FigS2", "FigS3": "FigS3", "FigS4": "FigS4", "FigS9": "FigS5", "FigS6": "FigS6",
       "FigS5": "FigS7", "FigS7_PLACEHOLDER_ecoevolity": "FigS8_PLACEHOLDER_ecoevolity", "FigS8": "FigS9",
       "FigS10": "FigS10", "FigS11": "FigS11", "FigS12": "FigS12", "FigS13": "FigS13"}
ARC.mkdir(parents=True, exist_ok=True)
for f in FIG.glob("FigS*"):
    shutil.move(str(f), ARC / f.name)
for src, dst in MAP.items():
    for ext in ("pdf", "png"):
        shutil.copy2(V2 / f"{src}.{ext}", FIG / f"{dst}.{ext}")
(FIG / "README_numbering.tsv").write_text("final\tworking_file_in_figures_supp_v2\n" + "".join(f"{d}\t{s}\n" for s, d in MAP.items()))
print(sorted(p.name for p in FIG.iterdir()))
