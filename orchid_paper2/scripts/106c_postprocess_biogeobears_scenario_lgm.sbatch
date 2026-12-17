#!/usr/bin/env bash
# 2026-12-16 copy of 106b_postprocess for the new-tree rerun (29_newtree_reruns/biogeobears).
# Primary candidate set (6 standard + 6 LGM3 +w models): model comparison + pies (106c) in BASE,
# BSM under the selected model (107b, unchanged), node tables (108b, unchanged), modal maps
# (141b, unchanged). Then two extra summaries, each in its own subfolder:
#   standard6/  the six standard models only (directly comparable with the old-tree runs) + 108b
#   all18/      adds the two-level LGM2 +w sensitivity models + 108b
#SBATCH --job-name=ntr_bgb_post
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_post_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bgb_post_%j.err
set -euo pipefail
: "${BASE:?export BASE=<scenario folder>}"
: "${LABEL:?export LABEL=<scenario label, e.g. Givnish>}"
BINS=${BINS:-auto}
PALETTE=${PALETTE:-/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/19_biogeobears/fix_v2_config/species_palette_figS16.tsv}
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
module load R-bundle-CRAN/2024.06-foss-2022b
export R_LIBS_USER=/home/ps2327/R/4.4.1-foss-2022b
Rscript "$S/106c_summarize_plot_biogeobears_scenario_lgm.R" --base="$BASE" --species-palette="$PALETTE" --models=primary12
Rscript "$S/106c_summarize_plot_biogeobears_scenario_lgm.R" --base="$BASE" --out="$BASE/standard6" \
  --species-palette="$PALETTE" --models=standard6 --tag=standard6
Rscript "$S/108b_summarize_major_node_ranges.R" --base="$BASE" --out="$BASE/standard6"
Rscript "$S/106c_summarize_plot_biogeobears_scenario_lgm.R" --base="$BASE" --out="$BASE/all18" \
  --species-palette="$PALETTE" --models=all18 --tag=all18
Rscript "$S/108b_summarize_major_node_ranges.R" --base="$BASE" --out="$BASE/all18"
Rscript "$S/108b_summarize_major_node_ranges.R" --base="$BASE"
Rscript "$S/107b_run_bsm_scenario.R" --base="$BASE"
module purge
module load GDAL/3.6.2-foss-2022b
module load matplotlib/3.7.0-gfbf-2022b
python -u "$S/141b_plot_modal_range_transitions.py" --base "$BASE" --out "$BASE/modal_range_transition_maps" \
  --label "$LABEL" --bins "$BINS" --palette "$PALETTE" --psa-retention-loop
python -u "$S/141b_plot_modal_range_transitions.py" --base "$BASE" --out "$BASE/modal_range_transition_maps" \
  --label "$LABEL" --bins "$BINS" --palette "$PALETTE" --black-arrows
echo "Post-processing finished for $BASE"
