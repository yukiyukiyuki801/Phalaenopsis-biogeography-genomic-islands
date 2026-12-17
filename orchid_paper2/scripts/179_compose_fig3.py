#!/usr/bin/env python3
"""Compose Fig. 3 (ecoevolity; panels a-e) and Fig. S12 from the FINAL sister-pair run.

Run after scripts/176 (summary) and scripts/177 (plots) have written
  28_ecoevolity/figures/ecoevolity_pairs_map.pdf          (panels a overview map, b Philippines inset)
  28_ecoevolity/figures/ecoevolity_shared_divergence.pdf  (panels a events, b times, c co-assignment)
  28_ecoevolity/figures/ecoevolity_times_all_priors.pdf   (Fig. S12)
The ggplot panel letters are redacted and redrawn in bold as a, b (map) and c, d, e
(shared-divergence figure), exactly as for the 9-pair placeholder
(scripts/188, item Fig3_PLACEHOLDER_9pairs). Output:
  display_sources/figures/Fig3.{pdf,png} and FigS12.{pdf,png}
The placeholder files are left in place; delete them by hand once Fig3 is checked.

If 177 changes the panel layout (e.g. no Philippines inset), adjust RELABEL_MAP below; the
script stops with an assertion if a letter is not found exactly once.
Usage: python3 scripts/179_compose_fig3.py
"""
import importlib.util, sys
from pathlib import Path

R = Path(__file__).resolve().parents[1]
ARGS = sys.argv[1:]   # optional: ECO figure dir, output-name suffix (placeholder runs)
spec = importlib.util.spec_from_file_location("a188", R / "scripts/188_assemble_figures.py")
a188 = importlib.util.module_from_spec(spec); sys.argv = sys.argv[:1]; spec.loader.exec_module(a188)

ECO = ARGS[0] if ARGS else "28_ecoevolity/figures/"
SUF = ARGS[1] if len(ARGS) > 1 else ""
RELABEL_MAP = {"a": "a", "b": "b"}
RELABEL_SHARED = {"a": "c", "b": "d", "c": "e"}
for f in ["ecoevolity_pairs_map.pdf", "ecoevolity_shared_divergence.pdf", "ecoevolity_times_all_priors.pdf"]:
    if not (R / ECO / f).exists():
        sys.exit(f"missing {ECO}{f}: run scripts/176 and scripts/177 on the final run first")

SPECS = {
    "Fig3" + SUF: dict(rows=[[a188.P(ECO + "ecoevolity_pairs_map.pdf", relabel=RELABEL_MAP)],
                       [a188.P(ECO + "ecoevolity_shared_divergence.pdf", relabel=RELABEL_SHARED)]],
                 widths=[0.86, 1.0]),
    # FigS12 copy removed 2026-12-16: final Fig. S8d-e come from scripts/205; FigS12 is now the null-simulation figure
}
manifest, log = [], []
for name, sp in SPECS.items():
    g = a188.build(name, sp, manifest, log)
    print(g)
print("\n".join(log))
with open(a188.QA / "figure_sources_179.tsv", "w") as fh:
    for row in manifest:
        fh.write("\t".join(row) + "\n")
print("Now update figure_table_manifest.tsv and captions_draft.md (Fig. 3, Fig. S12) for the final pairs.")
