#!/usr/bin/env bash
#SBATCH --job-name=dsuite_orc
#SBATCH --partition=ycga
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite_orc_%j.out
#SBATCH --error=/gpfs/ycga/work/coughlan/ps2327/orchid_project/orchid_paper2/logs/dsuite_orc_%j.err
# Versioned copy of 153_run_dsuite_29pop.sbatch (2026-12-16): identical settings, only the guide
# tree changes to the new ORC nuclear BEAST Givnish MCC (prepared by 153c_prepare_newtree_dsuite.py).
# Input VCF = the same snps_with_ref.vcf.gz built by 153 (Paper 1 SNP matrix, 170 ind, 14,797 SNPs,
# + REF_PEQ homozygous-REF outgroup sample), symlinked from 25_robustness/dsuite/.
# Usage: TREE=tree_orc_givnish_mcc.nwk TAG=orc29 POPMAP=popmap.txt sbatch 153c_run_dsuite_newtree.sbatch
#        TREE=tree_min3_orc.nwk TAG=min3_orc POPMAP=popmap_min3.txt sbatch 153c_run_dsuite_newtree.sbatch
set -euo pipefail
module load GCC/12.2.0
R=${ORCHID_PROJECT_ROOT:-/gpfs/ycga/work/coughlan/ps2327/orchid_project}/orchid_paper2
D=$R/29_newtree_reruns/dsuite
: "${TREE:?}" "${TAG:?}" "${POPMAP:?}"
cd $D
[[ -s snps_with_ref.vcf.gz ]]
$R/software/Dsuite_src/Build/Dsuite Dtrios -k 20 -t $TREE -o $TAG snps_with_ref.vcf.gz $POPMAP
$R/software/Dsuite_src/Build/Dsuite Fbranch -p 0.01 $TREE ${TAG}_tree.txt > ${TAG}_fbranch.txt
