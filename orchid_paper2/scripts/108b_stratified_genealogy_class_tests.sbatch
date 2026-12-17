#!/usr/bin/env bash
#SBATCH --job-name=fix_05_108b
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_05_108b_%j.out
# Usage: sbatch 108b_stratified_genealogy_class_tests.sbatch [extra args for the .py, e.g. --class-table X --outdir Y]
set -euo pipefail
ROOT=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
/home/ps2327/miniconda3/bin/python3 "$ROOT/scripts/108b_stratified_genealogy_class_tests.py" "$@"
