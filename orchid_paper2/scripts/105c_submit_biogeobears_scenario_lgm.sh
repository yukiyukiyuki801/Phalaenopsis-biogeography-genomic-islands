#!/usr/bin/env bash
# 2026-12-16 copy of 105b: prepare a fresh scenario folder with 103b (unchanged), add the LGM
# dispersal-multiplier matrices with 103c, then submit 105c (model array) and 106c (post-processing).
# Usage (from anywhere):
#   bash 105c_submit_biogeobears_scenario_lgm.sh <out_folder> <label> <mcc_tree> [posterior_trees] [n_posterior] [drop_tips]
# Example (new tree, Givnish calibration):
#   bash 105c_submit_biogeobears_scenario_lgm.sh \
#     /gpfs/.../orchid_paper2/29_newtree_reruns/biogeobears/givnish Givnish \
#     <29-tip MCC newick in Myr> <100-tree posterior newick in Myr> 100
set -euo pipefail
OUT=$1; LABEL=$2; MCC=$3; POST=${4:-}; NPOST=${5:-0}; DROP=${6:-}
S=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2/scripts
module load R-bundle-CRAN/2024.06-foss-2022b
export R_LIBS_USER=/home/ps2327/R/4.4.1-foss-2022b
args=(--out="$OUT" --scenario="$(echo "$LABEL" | tr 'A-Z ' 'a-z_')" --mcc="$MCC" --n-posterior="$NPOST")
[[ -n "$POST" ]] && args+=(--posterior="$POST")
[[ -n "$DROP" ]] && args+=(--drop-tips="$DROP")
Rscript "$S/103b_prepare_biogeobears_scenario.R" "${args[@]}"
Rscript "$S/103c_make_lgm_dispersal_multipliers.R" --base="$OUT"
jid=$(sbatch --parsable --array=0-"$NPOST" --export=ALL,BASE="$OUT" "$S/105c_run_biogeobears_scenario_lgm.sbatch")
pid=$(sbatch --parsable --dependency=afterok:"$jid" --export=ALL,BASE="$OUT",LABEL="$LABEL" \
      "$S/106c_postprocess_biogeobears_scenario_lgm.sbatch")
printf 'scenario\tmodels_job\tpost_job\n%s\t%s\t%s\n' "$OUT" "$jid" "$pid" | tee "$OUT/job_ids.tsv"
