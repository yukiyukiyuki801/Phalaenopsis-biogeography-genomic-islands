#!/usr/bin/env bash
#SBATCH --job-name=dsuite_geo_orc
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite_geo_orc_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite_geo_orc_%j.err
# Downstream of 153c (2026-12-16): geography test (156b, unchanged) and Fig. 1 (71b, unchanged) on the
# Dsuite trios oriented on the new ORC nuclear Givnish MCC. Same arguments as the fix07 runs
# (9,999 permutations, seed 20261214, alpha 0.05, species strata primary, lineage strata sensitivity);
# only the input trio files and output paths change.
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
D=$R/29_newtree_reruns/dsuite
META=$R/results/neighbornet/individual_metadata.tsv
mkdir -p $D/geo $D/fig1
for TAG in min3_orc orc29; do
  for S in species lineage; do
    PT=(); [[ $S == species ]] && PT=(--per-trio $D/geo/geo_${TAG}_per_trio.tsv)
    python3 $R/scripts/156b_dsuite_geography_test.py --trios $D/${TAG}_tree.txt --meta $META \
      --out $D/geo/geo_${TAG}_strata-$S.tsv --strata $S "${PT[@]}"
  done
done
python3 $R/scripts/71b_fig1_dsuite_geneflow.py --per-trio $D/geo/geo_min3_orc_per_trio.tsv \
  --geo $D/geo/geo_min3_orc_strata-species.tsv --outdir $D/fig1
