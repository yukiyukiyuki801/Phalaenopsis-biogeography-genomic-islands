#!/usr/bin/env bash
#SBATCH --job-name=dsuite29
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite29_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite29_%j.err
# Dtrios + Fbranch across the 29 populations; Paper 1 SNP matrix (170 ind, 14,797 SNPs);
# outgroup = P. equestris reference allele added as a homozygous-REF sample (as in Sun et al. 2026).
# TREE defaults to the previous Givnish MCC topology; rerun with TREE=<new MCC> after the ORC rerun.
set -euo pipefail
module load GCC/12.2.0
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
D=$R/25_robustness/dsuite
TREE=${TREE:-$D/tree_givnish_old_mcc.nwk}; TAG=${TAG:-oldtree}; POPMAP=${POPMAP:-popmap.txt}
V=$R/../phalaenopsis_mac20260730/Phalaenopsis_eq_final_snps.recode.vcf
[[ -s $D/snps_with_ref.vcf.gz ]] || awk -F'\t' 'BEGIN{OFS="\t"} /^##/{print;next} /^#CHROM/{print $0,"REF_PEQ";next} {print $0,"0/0"}' $V | gzip > $D/snps_with_ref.vcf.gz
cd $D
# block size: 14,797 SNPs / 20 jackknife blocks
$R/software/Dsuite_src/Build/Dsuite Dtrios -k 20 -t $TREE -o $TAG snps_with_ref.vcf.gz $POPMAP
$R/software/Dsuite_src/Build/Dsuite Fbranch -p 0.01 $TREE ${TAG}_tree.txt > ${TAG}_fbranch.txt
