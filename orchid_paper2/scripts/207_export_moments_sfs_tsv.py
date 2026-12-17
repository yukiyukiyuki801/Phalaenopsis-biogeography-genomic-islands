#!/usr/bin/env python3
"""Export the stored moments data/model/residual SFS arrays (written by scripts/187 `compute`,
display_sources/source_data/moments_sfs/<pair>_SC_2N2m_sfs.npz) to one long TSV
for plotting in R (scripts/208, Fig. S10 of the supplementary set v2). No plotting; numpy only.
Usage: python3 scripts/207_export_moments_sfs_tsv.py
"""
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1]
SRC = R / "display_sources/source_data/moments_sfs"
OUT = SRC / "moments_sfs_SC_2N2m_long.tsv"
with open(OUT, "w") as fh:
    fh.write("pair\ti\tj\tdata\tmodel\tresid\tmasked\tll\n")
    for pair in ["PAM-PAP", "PAM-PSA", "PAP-PSA"]:
        z = np.load(SRC / f"{pair}_SC_2N2m_sfs.npz")
        mask = z["mask"] | ~np.isfinite(z["data"])
        ll = float(z["ll"])
        for (i, j), d in np.ndenumerate(z["data"]):
            m, r = z["model"][i, j], z["resid"][i, j]
            fh.write(f"{pair}\t{i}\t{j}\t{d:.6g}\t{m:.6g}\t{r:.6g}\t{int(mask[i, j])}\t{ll:.4f}\n")
print("wrote", OUT)
