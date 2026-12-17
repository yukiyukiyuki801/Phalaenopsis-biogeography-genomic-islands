#!/usr/bin/env bash
# 2026-12-16: summary of all 24 candidate models (6 standard + LGM3 +w + LGM2 +w + ADJ +w control)
# in <BASE>/all24, plus node tables for its selected model. Does not touch the primary summary.
#SBATCH --job-name=ntr_bgb_all24
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_all24_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_all24_%j.err
set -euo pipefail
: "${BASE:?export BASE=<scenario folder>}"
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
module load R-bundle-CRAN/2024.06-foss-2022b
export R_LIBS_USER=/home/ps2327/R/4.4.1-foss-2022b
Rscript "$S/106c_summarize_plot_biogeobears_scenario_lgm.R" --base="$BASE" --out="$BASE/all24" --models=all24 --tag=all24
Rscript "$S/108b_summarize_major_node_ranges.R" --base="$BASE" --out="$BASE/all24"
