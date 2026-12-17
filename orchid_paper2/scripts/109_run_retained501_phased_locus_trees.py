#!/usr/bin/env python3
"""After the all-650 analysis, infer ML haplotype trees for all retained loci."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "orchid_paper2/19_local_genealogy"
IQTREE = Path("/home/ps2327/miniconda3/bin/iqtree")
OUT = BASE / "trees_retained501_phased_ml"
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "logs").mkdir(exist_ok=True)
metrics = pd.read_csv(BASE / "results/locus_balanced_distance_metrics.tsv", sep="\t")


def run(row):
    locus = row.locus_id
    alignment = BASE / f"alignments/{locus}.fa"
    prefix = OUT / locus
    log = OUT / f"logs/{locus}.driver.log"
    command = [str(IQTREE), "-s", str(alignment), "-pre", str(prefix),
               "-m", "HKY+F+G4", "-nt", "1", "-seed", "20261002",
               "-o", "REF_P_equestris", "-redo", "-quiet"]
    try:
        with log.open("w") as handle:
            completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT,
                                       timeout=3600)
        code, status = completed.returncode, "complete" if completed.returncode == 0 else "failed"
    except subprocess.TimeoutExpired:
        code, status = 124, "timeout_1h"
    return {"locus_id": locus, "model_class": row.model_class,
            "exit_code": code, "status": status,
            "treefile_exists": Path(f"{prefix}.treefile").exists()}


rows = []
with ThreadPoolExecutor(max_workers=30) as pool:
    futures = [pool.submit(run, row) for row in metrics.itertuples(index=False)]
    for future in as_completed(futures):
        rows.append(future.result())
pd.DataFrame(rows).sort_values("locus_id").to_csv(
    BASE / "results/iqtree_retained501_phased_ml_run_summary.tsv", sep="\t", index=False)

