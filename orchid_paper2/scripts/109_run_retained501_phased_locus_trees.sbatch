#!/bin/bash
#SBATCH --job-name=pap_psa_ret501_ml
#SBATCH --partition=ycga,day,scavenge
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=30
#SBATCH --mem=60G
#SBATCH --output=orchid_paper2/logs/pap_psa_ret501_ml_%j.out
#SBATCH --error=orchid_paper2/logs/pap_psa_ret501_ml_%j.err
set -euo pipefail
cd /gpfs/ycga/work/coughlan/ps2327/orchid_project
source orchid_paper2/envs/local_genealogy-pip/bin/activate
python orchid_paper2/scripts/109_run_retained501_phased_locus_trees.py

