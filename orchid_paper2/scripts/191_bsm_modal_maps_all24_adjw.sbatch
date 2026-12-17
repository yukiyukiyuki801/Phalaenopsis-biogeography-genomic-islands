#!/usr/bin/env bash
# 2026-12-16: BSM (100 maps) and modal range-transition maps under the all24 MCC winner
# (DIVALIKEJ_ADJW) for the new-tree BioGeoBEARS rerun. The top-level bsm_100/ and
# modal_range_transition_maps/ were made under the primary-12 winner DIVALIKEJ_LGM3W and are kept.
# Wrapper only: 107b and 141b are run unchanged. <BASE>/all24 already holds selected_mcc_model.txt
# (DIVALIKEJ_ADJW) and the 108b node tables for that model; it is made a valid scenario folder by
# two relative symlinks (all24/inputs -> ../inputs, all24/runs -> ../runs), so 107b loads the
# existing fit runs/mcc/DIVALIKEJ_ADJW.RData (no refit) and writes all24/bsm_100/.
# Same settings as 106c_postprocess_biogeobears_scenario_lgm.sbatch (seed 20260807, 100 maps,
# auto bins, figS16 palette, --psa-retention-loop and --black-arrows variants).
# Usage: sbatch --export=ALL,BASE=<calibration folder>,LABEL=Givnish scripts/191_bsm_modal_maps_all24_adjw.sbatch
#SBATCH --job-name=ntr_bsm_adjw
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bsm_adjw_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/ntr_bsm_adjw_%j.err
set -euo pipefail
: "${BASE:?export BASE=<calibration folder>}"
: "${LABEL:?export LABEL=<scenario label, e.g. Givnish>}"
BINS=${BINS:-auto}
PALETTE=${PALETTE:-/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/19_biogeobears/fix_v2_config/species_palette_figS16.tsv}
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
A="$BASE/all24"
MODEL=$(head -n1 "$A/selected_mcc_model.txt" | tr -d '[:space:]')
[ "$MODEL" = "DIVALIKEJ_ADJW" ] || { echo "all24 selected model is $MODEL, expected DIVALIKEJ_ADJW" >&2; exit 1; }
[ -e "$A/inputs" ] || ln -s ../inputs "$A/inputs"
[ -e "$A/runs" ] || ln -s ../runs "$A/runs"
test -f "$A/runs/mcc/$MODEL.RData"
test -f "$A/all_internal_nodes_top3_ancestral_ranges.tsv"
module load R-bundle-CRAN/2024.06-foss-2022b
export R_LIBS_USER=/home/ps2327/R/4.4.1-foss-2022b
Rscript "$S/107b_run_bsm_scenario.R" --base="$A" --n-maps=100 --seed=20260807
module purge
module load GDAL/3.6.2-foss-2022b
module load matplotlib/3.7.0-gfbf-2022b
OUT="$A/modal_range_transition_maps_DIVALIKEJ_ADJW"
python -u "$S/141b_plot_modal_range_transitions.py" --base "$A" --out "$OUT" \
  --label "$LABEL" --bins "$BINS" --palette "$PALETTE" --psa-retention-loop
python -u "$S/141b_plot_modal_range_transitions.py" --base "$A" --out "$OUT" \
  --label "$LABEL" --bins "$BINS" --palette "$PALETTE" --black-arrows
echo "ADJW BSM + modal maps finished for $A"
