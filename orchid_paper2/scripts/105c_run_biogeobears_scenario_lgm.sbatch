#!/usr/bin/env bash
# 2026-12-16 copy of 105b for the new-tree rerun: calls 104c (6 standard + 6 LGM3 +w + 6 LGM2 +w models).
# One array task per tree (0 = MCC, 1..N = posterior trees).
# Submit via 105c_submit_biogeobears_scenario_lgm.sh, which sets BASE and --array.
#SBATCH --job-name=ntr_bgb_models
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_models_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_models_%A_%a.err
set -euo pipefail
: "${BASE:?export BASE=<scenario folder prepared by 103b>}"
module load R-bundle-CRAN/2024.06-foss-2022b
export R_LIBS_USER=/home/ps2327/R/4.4.1-foss-2022b
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
if (( SLURM_ARRAY_TASK_ID == 0 )); then tid=mcc; else tid=$SLURM_ARRAY_TASK_ID; fi
# optional: export MODELS=DEC_ADJW,... to fit a subset (completed fits with matching md5 are reused)
Rscript "$S/104c_run_biogeobears_scenario_lgm.R" --base="$BASE" --tree-id="$tid" ${MODELS:+--models="$MODELS"}
