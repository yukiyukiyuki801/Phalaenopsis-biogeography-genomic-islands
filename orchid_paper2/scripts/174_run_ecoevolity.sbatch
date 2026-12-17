#!/bin/bash
#SBATCH --job-name=ecoevolity
#SBATCH --partition=ycga,ycga_long
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=2-00:00:00
#SBATCH --array=0-30
#SBATCH --output=28_ecoevolity/logs/%x_%A_%a.out
# 5 prior configurations x 6 chains (tasks 0-29) + 1 prior-only (--ignore-data) chain of the main config (task 30).
# Oaks, Siler & Brown (2019): 150,000 generations, sample every 100; --relax-triallelic-sites
# recodes polyallelic sites as biallelic, --relax-missing-sites ignores sites with no data in a population.
set -euo pipefail
module load GCC/13.3.0
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
ECO=$R/software/ecoevolity/install/bin/ecoevolity
CONFIGS=(main time0005 time01 dpmean dpone)
i=$SLURM_ARRAY_TASK_ID
if [ "$i" -lt 30 ]; then
  name=${CONFIGS[$((i / 6))]}; chain=$((i % 6 + 1)); extra=""; tag="chain$chain"
else
  name=main; chain=1; extra="--ignore-data"; tag="prior"
fi
out=$R/28_ecoevolity/runs/$name; mkdir -p "$out"; cd "$out"
seed=$((20261215 + 100 * i))
echo "config=$name chain=$tag seed=$seed"
$ECO --seed $seed --nthreads 2 --prefix "${tag}-" $extra \
     --relax-triallelic-sites --relax-missing-sites $R/28_ecoevolity/configs/$name.yml
