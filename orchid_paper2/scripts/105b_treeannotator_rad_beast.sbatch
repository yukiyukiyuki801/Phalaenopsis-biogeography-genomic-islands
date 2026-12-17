#!/usr/bin/env bash
#SBATCH --job-name=fix_rad_mcc
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_rad_mcc_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_rad_mcc_%A_%a.err
# Replaces 105 + 108 (review area 02, F6). One array task per scenario.
# Writes BOTH summaries to separate files; nothing is overwritten:
#   <SUMMARY_DIR>/<scenario>_mcc_ca.tree            (common-ancestor heights; used for figures)
#   <SUMMARY_DIR>/<scenario>_mcc_medianheights.tree (median heights; may contain negative branches)
# Burn-in has already been removed per chain by 104b, so -burnin 0.
# Usage: sbatch --array=1-2 105b_treeannotator_rad_beast.sbatch SUMMARY_DIR givnish zhang
set -euo pipefail
summary_dir=${1:?SUMMARY_DIR}; shift
scenarios=("$@")
(( ${#scenarios[@]} > 0 )) || { echo "no scenarios given" >&2; exit 1; }
idx=$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))
s=${scenarios[$idx]:?array index beyond scenario list}
in="$summary_dir/${s}_merged_postburn.trees"
[[ -s "$in" ]] || { echo "missing $in" >&2; exit 1; }
for out in "$summary_dir/${s}_mcc_ca.tree" "$summary_dir/${s}_mcc_medianheights.tree"; do
  [[ -e "$out" ]] && { echo "refusing to overwrite $out" >&2; exit 1; }
done
module load Beast/2.7.4-GCC-12.2.0
export _JAVA_OPTIONS=-Xmx56g
# The module loads the BEAST.app/BEAST.base v2.7.8 packages, whose TreeAnnotator takes
# -height (not -heights) and returns exit status 0 even when it fails, so outputs are checked.
treeannotator -lowMem true -height CA -burnin 0 -limit 0.0 "$in" "$summary_dir/${s}_mcc_ca.tree"
grep -q '^tree ' "$summary_dir/${s}_mcc_ca.tree" || { echo "TreeAnnotator CA failed for $s" >&2; exit 1; }
grep -q 'CAheight_95%_HPD' "$summary_dir/${s}_mcc_ca.tree" || { echo "CA annotations missing for $s" >&2; exit 1; }
treeannotator -lowMem true -height median -burnin 0 -limit 0.0 "$in" "$summary_dir/${s}_mcc_medianheights.tree"
grep -q '^tree ' "$summary_dir/${s}_mcc_medianheights.tree" || { echo "TreeAnnotator median failed for $s" >&2; exit 1; }
echo "done $s"
