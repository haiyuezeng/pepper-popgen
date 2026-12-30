#!/bin/bash -l
#SBATCH --job-name=4D_sites
#SBATCH --cpus-per-task=1
# Restrict the filtered SNP set to four-fold degenerate (4D) sites.
# Two equivalent implementations were used; the pysam filter produced 2071.4D.vcf.gz.
# NOTE: generation of DH.4Dsite.txt (4D positions from the DH T2T annotation) is not archived - see README.
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

mkdir -p "$(dirname "${FOURD_VCF}")"
python "${REPO_DIR}/02_variant_calling/filter_vcf_by_4d.py" "${FILT_VCF}" "${FOURD_VCF}" "${FOURD_SITES}"
# alternative used for some analyses:
# bcftools view -R "${FOURD_SITES}" "${FILT_VCF}" -Oz -o 4D_snp_2071.vcf.gz
