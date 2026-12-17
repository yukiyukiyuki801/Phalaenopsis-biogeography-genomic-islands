#!/usr/bin/env bash
#SBATCH --job-name=moments_refine
#SBATCH --partition=ycga
#SBATCH --array=0-11
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/moments_refine_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/moments_refine_%A_%a.err
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PAIRS=(PAP-PSA PAM-PSA PAM-PAP)
MODELS=(SC_2N2m IM_2N2m SC_2N2m_G IM_2N2m_G)
i=$SLURM_ARRAY_TASK_ID
pair=${PAIRS[$((i / 4))]}; model=${MODELS[$((i % 4))]}
$R/envs/popgen/bin/python -W ignore $R/scripts/157_refine_moments_fits.py "$pair" "$model" $R/25_robustness/moments_refined
