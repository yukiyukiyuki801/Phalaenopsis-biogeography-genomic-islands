#!/usr/bin/env bash
#SBATCH --job-name=fix_rad_stats_snv
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_rad_stats_snv_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/fix_rad_stats_snv_%j.err
# Versioned copy of 44: single-base-record locus statistics (script 42b).
set -euo pipefail
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
out=$R/results/rad_locus_statistics_snvonly
python3 $R/scripts/42b_calculate_rad_locus_statistics_snvonly.py \
  --vcf $R/05_all_sites_vcf/filtered/orchid_173.paper1_like.biallelic_snps_invariant.vcf.gz \
  --callable-bed $R/05_all_sites_vcf/callable/cohort_callable.bed \
  --call-rate 0.70 --min-bases 100 --min-snps 3 --outdir "$out"
