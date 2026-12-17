#!/usr/bin/env bash
#SBATCH --job-name=classnull
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/classnull_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/classnull_%A_%a.err
# Steps 1-2 of the classifier calibration: neutral (homogeneous) and barrier/linked-selection
# (heterogeneous) nulls under the AIC-best refined moments model, thresholds 25/10/5%.
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PAIRS=(PAP-PSA PAM-PSA PAM-PAP)
# mode rho mu_cv  (mu_cv -1 = calibrate to observed dXY spread)
# SET=homogeneous (step 1; plain model, runs now) or heterogeneous (step 2; after refinement)
if [ "${SET:-homogeneous}" = homogeneous ]; then CONF=("homogeneous 1 -1" "homogeneous 1 0" "homogeneous 0 -1")
else CONF=("heterogeneous 1 -1" "heterogeneous 1 0" "heterogeneous 0 -1"); fi
i=$SLURM_ARRAY_TASK_ID; pair=${PAIRS[$((i / 3))]}; read mode rho cv <<< "${CONF[$((i % 3))]}"
$R/envs/popgen/bin/python -W ignore $R/scripts/158_simulate_class_null_thresholds.py "$pair" \
  --fitdirs $R/25_robustness/moments_fits $R/25_robustness/moments_refined \
  --locus-table ${LOCUS:-$R/results/rad_locus_statistics/rad_locus_statistics.tsv} \
  --outdir ${OUTDIR:-$R/25_robustness/class_null} --mode $mode --rho-ratio $rho --mu-cv $cv --reps 1000 ${EXTRA:-}
