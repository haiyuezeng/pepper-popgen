#!/bin/bash -l
#SBATCH --job-name=gwas_snp
#SBATCH --cpus-per-task=4
#SBATCH --array=1-12
# Build the "GWAS/selection" SNP set (max-missing 0.8, MAF >= 0.01, biallelic) per chromosome,
# and the matching PLINK binary files used by GCTA.
#   input : <per_chr_dir>/{CHR}_filtered-snp.vcf.gz (FILT_VCF split by chromosome)
#   output: {CHR}_gwas-snp.vcf.gz (+ .tbi) and {CHR}_snp.bed/bim/fam
# After all 12 tasks finish run:  bash 02_variant_calling/06_gwas_snp_set.sh merge
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

PER_CHR_DIR=$(dirname "${GWAS_CHR_VCF_PATTERN}")
mkdir -p "${PER_CHR_DIR}"; cd "${PER_CHR_DIR}"

if [ "${1:-}" = "merge" ]; then
    INPUTS=()
    for c in ${CHR_NUMS}; do INPUTS+=(-I "${c}_gwas-snp.vcf.gz"); done
    gatk MergeVcfs "${INPUTS[@]}" -O "${GWAS_VCF}"
    exit 0
fi

c=$(printf "%02d" "${SLURM_ARRAY_TASK_ID:?run as a Slurm array (1-12) or with 'merge'}")
# split FILT_VCF by chromosome (the original per-chromosome files were produced during filtering)
[ -s "${c}_filtered-snp.vcf.gz" ] || bcftools view -r "DH${c}" "${FILT_VCF}" -Oz -o "${c}_filtered-snp.vcf.gz"
vcftools --gzvcf "${c}_filtered-snp.vcf.gz" --max-missing 0.8 --maf 0.01 --recode --stdout \
    | gzip -c > "${c}_gwas-snp.vcf.gz"
plink2 --vcf "${c}_gwas-snp.vcf.gz" --allow-extra-chr --make-bed --max-alleles 2 --out "${c}_snp"
tabix -p vcf "${c}_gwas-snp.vcf.gz"
