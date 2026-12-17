#!/usr/bin/env bash
#SBATCH --job-name=moments2p
#SBATCH --partition=ycga
#SBATCH --array=0-41
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/moments2p_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/moments2p_%A_%a.err
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PAIRS=(PAP-PSA PAM-PSA PAM-PAP)
MODELS=(SI SI_2N IM IM_2m IM_2N IM_2N2m AM AM_2m AM_2N AM_2N2m SC SC_2m SC_2N SC_2N2m)
i=$SLURM_ARRAY_TASK_ID
pair=${PAIRS[$((i / 14))]}; model=${MODELS[$((i % 14))]}
$R/envs/popgen/bin/python -W ignore $R/scripts/154_fit_moments_2pop.py "$pair" "$model" \
  $R/25_robustness/moments_fits --reps 20 --seed 20261213
