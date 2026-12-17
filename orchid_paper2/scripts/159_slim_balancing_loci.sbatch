#!/usr/bin/env bash
#SBATCH --job-name=slimbal
#SBATCH --partition=ycga
#SBATCH --array=0-629%150
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/slimbal_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/slimbal_%A_%a.err
# Step 3: SLiM RAD loci linked to an overdominant site. 3 pairs x 7 scenarios x 30 runs.
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
PAIRS=(PAP-PSA PAM-PSA PAM-PAP)
SCEN=("0 ancient" "0.001 ancient" "0.005 ancient" "0.02 ancient" "0.001 atsplit" "0.005 atsplit" "0.02 atsplit")
i=$SLURM_ARRAY_TASK_ID; run=$((i % 30 + 1)); j=$((i / 30)); pair=${PAIRS[$((j / 7))]}; read s age <<< "${SCEN[$((j % 7))]}"
$R/envs/popgen/bin/python -W ignore $R/scripts/159_slim_balancing_loci.py "$pair" \
  --fitdirs $R/25_robustness/moments_fits $R/25_robustness/moments_refined \
  --locus-table $R/results/rad_locus_statistics/rad_locus_statistics.tsv \
  --outdir $R/25_robustness/slim_balancing --s $s --age $age --Q 10 --K 10 --run $run
