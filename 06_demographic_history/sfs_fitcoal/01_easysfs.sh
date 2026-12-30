#!/bin/bash -l
#SBATCH --job-name=easysfs
#SBATCH --cpus-per-task=1
# Folded SFS per group with easySFS (-a all sites, -f force), projection sizes in projections.tsv.
# Input: core-sample complete-data VCF (02_variant_calling/08_core_sample_vcf.sh <lvl> treemix).
# Usage: sbatch 06_demographic_history/sfs_fitcoal/01_easysfs.sh <s|a> <POP>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate easysfs

LVL=${1:?s|a}; POP=${2:?pop}
PROJ=$(awk -v l=${LVL} -v p=${POP} '$1==l && $2==p {print $3}' "${REPO_DIR}/06_demographic_history/sfs_fitcoal/projections.tsv")
IN=${VCF_DIR}/core_treemix/snp.${LVL}.sample09.recode.vcf
OUT=${WORK_DIR}/06_demographic_history/sfs/${LVL}/${POP}; mkdir -p "${OUT}"; cd "${OUT}"
awk -v p=${POP} '$1==p {print $2}' "${POP_DIR}/treemix/${LVL}-pop.cov" > ${POP}_id.txt
awk -v p=${POP} '{print $1"\t"p}' ${POP}_id.txt > ${POP}-sfs.tsv
vcftools --vcf "${IN}" --recode --recode-INFO-all --stdout --keep ${POP}_id.txt > ${POP}0.9.vcf
python "${EASYSFS}" -i ${POP}0.9.vcf -p ${POP}-sfs.tsv -a -f --proj ${PROJ}
