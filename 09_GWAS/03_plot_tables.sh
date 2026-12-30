#!/bin/bash -l
#SBATCH --job-name=gwas_plot
#SBATCH --cpus-per-task=1
# Reformat fastGWA output to SNP/CHR/POS/P tables and draw QQ + Manhattan plots (CMplot).
# Genome-wide thresholds: 0.01 and 0.05 Bonferroni-corrected for the 156,348,860 biallelic
# SNPs with MAF > 0.01 retained in the GWAS SNP set.
# Usage: bash 03_plot_tables.sh <constant|quality> [n_traits]
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate r_plot

TYPE=${1:?constant|quality}
if [ "${TYPE}" = constant ]; then N=${2:-170}; TAG=cons; else N=${2:-254}; TAG=quali; fi
cd "${WORK_DIR}/09_GWAS/${TYPE}"; mkdir -p gwas_table
for i in $(seq 1 ${N}); do
    awk '{print $2,$1,$3,$10}' ${TYPE}_GWAS_${i}.fastGWA > ./gwas_table/GWAS_${TAG}_${i}.csv
    Rscript "${REPO_DIR}/09_GWAS/scripts/gwas_cmplot.R" ./gwas_table/GWAS_${TAG}_${i}.csv ./gwas_table/GWAS_${TAG}_${i}.pdf
done
