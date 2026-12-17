#!/bin/bash
#SBATCH --job-name=fix_04_nodeclim
#SBATCH --partition=ycga
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_04_nodeclim_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_04_nodeclim_%j.err
# Usage: sbatch 111b_node_climate_association_v2.sbatch TREE_DIR OUT_DIR
#   TREE_DIR must contain {zhang,givnish}_unconstrained_100_posterior_29tip.newick
#   and {zhang,givnish}_unconstrained_final_mcc_29tip.newick; edit the
#   --calibration arguments below for other file names (new BEAST tree).
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
T=${1:?tree directory}; OUT=${2:?output directory}
export OMP_NUM_THREADS=1
/home/ps2327/miniconda3/bin/python3 $R/scripts/111b_node_climate_association_v2.py \
  --calibration zhang=$T/zhang_unconstrained_100_posterior_29tip.newick,$T/zhang_unconstrained_final_mcc_29tip.newick \
  --calibration givnish=$T/givnish_unconstrained_100_posterior_29tip.newick,$T/givnish_unconstrained_final_mcc_29tip.newick \
  --tip-lineage $R/19_biogeobears/bioregions/tip_to_thesis_bioregion.tsv \
  --climate $R/results/biogeobears/sea_level/deboer2014-noaa.txt \
  --lr04 $R/20_divergence_sealevel_v2/external_lr04/LR04_MISboundaries.txt \
  --out "$OUT" --n-null 49999 --n-null-collapsed 9999
