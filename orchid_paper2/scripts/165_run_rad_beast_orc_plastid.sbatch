#!/usr/bin/env bash
#SBATCH --job-name=rad_orc_cp
#SBATCH --partition=ycga
#SBATCH --array=1-8
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/rad_orc_cp_%A_%a.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/rad_orc_cp_%A_%a.err
# Plastid-only (same settings as 151, nuclear-only), ORC relaxed clock, HKY+G4+I; 4 chains x 2 calibration scenarios x 100M states.
# Resubmitting the same array resumes from each chain's state file.
set -euo pipefail
ROOT=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
module load Beast/2.7.4-GCC-12.2.0
if (( SLURM_ARRAY_TASK_ID <= 4 )); then scenario=givnish; chain=$SLURM_ARRAY_TASK_ID
else scenario=zhang; chain=$((SLURM_ARRAY_TASK_ID-4)); fi
run="$ROOT/26_rad_beast_orc_plastid/runs/${scenario}/chain${chain}"
mkdir -p "$run"; cd "$run"
seed=$((202612150 + SLURM_ARRAY_TASK_ID))
xml="$ROOT/26_rad_beast_orc_plastid/xml/rad29_peq_${scenario}_orc_plastid_100m.xml"
state="rad29_peq_${scenario}_orc_plastid_100m.xml.state"
if [[ -s "$state" ]]; then
  beast -threads "$SLURM_CPUS_PER_TASK" -seed "$seed" -resume -statefile "$state" "$xml"
else
  beast -threads "$SLURM_CPUS_PER_TASK" -seed "$seed" -statefile "$state" "$xml"
fi
