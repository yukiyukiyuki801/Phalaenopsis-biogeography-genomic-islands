#!/usr/bin/env bash
#SBATCH --job-name=enm_maxent
#SBATCH --partition=ycga
#SBATCH --array=0-2
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/enm_v2_maxent/logs/%x_%A_%a.out
# Tuned MaxEnt (maxnet, ENMeval 2) for the complex, PAM and PAP+PSA; see header of 167_enm_maxent_enmeval.R
set -euo pipefail
module load R/4.4.1-foss-2022b
G=(all pam pap_psa)
Rscript /gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/scripts/167_enm_maxent_enmeval.R ${G[$SLURM_ARRAY_TASK_ID]}
