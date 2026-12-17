#!/usr/bin/env bash
# Postprocess the plastid-only ORC RAD-BEAST run (164/165; identical to 161 except paths and prefixes; 2 calibrations x 4 chains x 100M states).
# Run on the login node AFTER all 8 chains have reached state 100,000,000:
#   bash scripts/166_postprocess_rad_beast_orc_plastid.sh [OUT_DIR]
# Step 1 (104b) runs here, which takes under a minute. Steps 2-4 are Slurm jobs chained with dependencies.
# 104b refuses to run if any chain is short of 100M (no --allow-partial), so check first with:
#   for f in 26_rad_beast_orc_plastid/runs/*/chain*/*.log; do echo "$f $(tail -1 $f | cut -f1)"; done
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
OUT=${1:-$R/26_rad_beast_orc_plastid/final_summary}
CFG=$R/24_rad_beast_orc_nuclear/postprocess_config
[[ -e "$OUT/givnish_merged_postburn.trees" ]] && { echo "refusing to overwrite existing $OUT" >&2; exit 1; }
cd "$R"

# 1. truncate at 100M, de-duplicate, 10% burn-in per chain, Vehtari diagnostics, merged trees
python3 scripts/104b_finalize_rad_beast_chains.py \
  --run-dir "$R/26_rad_beast_orc_plastid/runs" --scenarios givnish zhang --chains 1 2 3 4 \
  --burnin-frac 0.1 --max-state 100000000 --log-every 10000 --out-dir "$OUT"

# 2. TreeAnnotator, CA and median heights to separate files
ta=$(sbatch --parsable --array=1-2 scripts/105b_treeannotator_rad_beast.sbatch "$OUT" givnish zhang)

# 3. tree summaries + tanglegram (Zhang left, Givnish right, as in FigS7)
ts=$(sbatch --parsable --dependency=afterok:$ta --job-name=fix_rad_trees --partition=ycga --cpus-per-task=1 \
  --mem=16G --time=03:00:00 --output=$R/logs/fix_rad_trees_%j.out --error=$R/logs/fix_rad_trees_%j.err \
  --wrap="python3 $R/scripts/106b_summarize_rad_beast_trees.py --summary-dir $OUT --scenarios zhang givnish \
  --lineages $CFG/population_lineages.tsv --palette $CFG/palette.tsv --outgroup PEQ --groups PAP_PSA=PAP,PSA \
  --clade-every 10 --out-dir $OUT/tree_summaries --prefix orc_plastid")

# 4. figures: traces (FigS3), MCC ages/HPD (FigS4), cloud (FigS5), support (FigS6)
sbatch --dependency=afterok:$ts --job-name=fix_rad_figs --partition=ycga --cpus-per-task=1 --mem=8G \
  --time=01:00:00 --output=$R/logs/fix_rad_figs_%j.out --error=$R/logs/fix_rad_figs_%j.err \
  --wrap="python3 $R/scripts/107b_plot_rad_beast_traces.py --summary-dir $OUT --scenarios givnish zhang \
  --out-dir $OUT/figures --prefix orc_plastid && \
  python3 $R/scripts/110b_plot_rad_beast_mcc.py --summary-dir $OUT --scenarios givnish zhang \
  --mcc-template '{dir}/{scenario}_mcc_ca.tree' \
  --cloud-template '{dir}/tree_summaries/orc_plastid_{scenario}_100_posterior_full.newick' \
  --lineages $CFG/population_lineages.tsv --palette $CFG/palette.tsv --out-dir $OUT/figures --prefix orc_plastid"
echo "submitted: treeannotator $ta, tree summaries $ts; outputs in $OUT"
