#!/usr/bin/env bash
#SBATCH --job-name=ibr_mlpe
#SBATCH --partition=ycga
#SBATCH --array=0-2
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=1-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/27_habitat_vs_landbridge/logs/%x_%A_%a.out
# 169 resistance distances on the group's ENM, then 170 MLPE (array index matches 167: all, pam, pap_psa)
set -euo pipefail
module load R/4.4.1-foss-2022b
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
G=(all pam pap_psa); g=${G[$SLURM_ARRAY_TASK_ID]}
Rscript $S/169_resistance_distances.R $g
Rscript $S/170_mlpe_habitat_vs_landbridge.R $g 1000
