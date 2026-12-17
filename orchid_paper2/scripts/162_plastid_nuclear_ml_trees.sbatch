#!/bin/bash
#SBATCH --job-name=cp_nuc_ml
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=orchid_paper2/25_robustness/plastid_nuclear_trees/logs/%x_%j.out
# Plastid-only vs nuclear-only ML trees from the BEAST concatenated matrix
# (16_rad_beast/inputs/rad29_peq_concat.fasta; 29 populations + PEQ outgroup).
# Plastid = the 8 NC_017609.1 loci (columns 73748-79225); nuclear = columns 1-73747.
# IQ-TREE 3.0.1: ModelFinder (MFP), 1000 UFBoot, 1000 SH-aLRT, outgroup PEQ.
# Then AU tests: each marker set evaluated on both ML topologies.
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
O=$R/25_robustness/plastid_nuclear_trees
cd $O
python3 - <<PY
from pathlib import Path
src=Path("$R/16_rad_beast/inputs/rad29_peq_concat.fasta").read_text().split(">")[1:]
recs=[(r.split("\n",1)[0].strip(), r.split("\n",1)[1].replace("\n","")) for r in src]
assert all(len(s)==79225 for _,s in recs)
for name,(a,b) in {"plastid":(73747,79225),"nuclear":(0,73747)}.items():
    with open(f"{name}.fasta","w") as f:
        for n,s in recs: f.write(f">{n}\n{s[a:b]}\n")
PY
for m in plastid nuclear; do
  iqtree -s $m.fasta -m MFP -B 1000 -alrt 1000 -o PEQ -T 8 --seed 162 --prefix $m -redo
done
cat plastid.treefile nuclear.treefile > both_ml.treefile
for m in plastid nuclear; do
  iqtree -s $m.fasta -m $(grep "Best-fit model according" $m.iqtree | awk -F': ' '{print $2}') -z both_ml.treefile -te $m.treefile \
    -zb 10000 -au -n 0 -T 8 --seed 162 --prefix au_${m}_data -redo
done
