#!/usr/bin/env bash
#SBATCH --job-name=baldet_bgcal
#SBATCH --partition=ycga
#SBATCH --array=0-2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/baldet_bgcal_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/baldet_bgcal_%A_%a.err
# Step 3 detection with a background calibrated like the step-1 null (mu-CV, mu scale, ascertainment).
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PAIRS=(PAP-PSA PAM-PSA PAM-PAP); pair=${PAIRS[$SLURM_ARRAY_TASK_ID]}
$R/envs/popgen/bin/python -W ignore $R/scripts/160_balancing_detection.py "$pair" \
  --slimdir $R/25_robustness/slim_balancing \
  --fitdirs $R/25_robustness/moments_fits $R/25_robustness/moments_refined \
  --locus-table ${LOCUS:-$R/results/rad_locus_statistics/rad_locus_statistics.tsv} \
  --bg-calibration ${OUTDIR:-$R/25_robustness/class_null}/${pair}_homogeneous_rho1_asc_mucv_calibration.tsv \
  --out ${DETDIR:-$R/25_robustness/balancing_detection}/${pair}_detection_bgcal.tsv --reps 300 --k 15
