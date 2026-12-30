#!/bin/bash -l
#SBATCH --job-name=treemix_in
#SBATCH --cpus-per-task=1
# TreeMix input from the core-sample complete-data VCF:
#   VCF -> TPED -> LD pruning (plink --indep-pairwise 50 1 0.5) -> stratified allele frequencies -> TreeMix format.
# Prerequisite: 02_variant_calling/08_core_sample_vcf.sh <lvl> treemix
# Usage: sbatch 07_gene_flow/treemix/01_prepare_treemix_input.sh <s|a>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

LVL=${1:?s|a}
COV=${POP_DIR}/treemix/${LVL}-pop.cov
OUT=${WORK_DIR}/07_gene_flow/treemix/${LVL}; mkdir -p "${OUT}"; cd "${OUT}"
file=snp.${LVL}.sample09
ln -sf "${VCF_DIR}/core_treemix/${file}.recode.vcf" ${file}.vcf

# step 2: TPED / BED
vcftools --vcf $file.vcf --plink-tped --out $file
plink --tfile $file --make-bed --out $file
# step 3: LD pruning
plink --bfile $file --indep-pairwise 50 1 0.5 -out $file.pruning
plink --bfile $file --extract $file.pruning.prune.in --make-bed --out $file.pruned
plink --bfile $file.pruned --recode tab transpose --out $file.pruned.subset
mv $file.pruned.subset.tfam $file.pruned.subset.tfam.old
# replace FID with population label (cov: POP<TAB>SAMPLE<TAB>POP)
python2 "${REPO_DIR}/07_gene_flow/treemix/change_FID.py" "${COV}" $file.pruned.subset.tfam.old $file.pruned.subset.tfam
# step 4: stratified allele frequencies
plink --tfile $file.pruned.subset --freq --noweb --missing --within "${COV}" --out $file.pruned.subset
gzip -f $file.pruned.subset.frq.strat
# step 5: TreeMix format
python2 "${PLINK2TREEMIX}" $file.pruned.subset.frq.strat.gz $file.pruned.subset.treemix.gz
