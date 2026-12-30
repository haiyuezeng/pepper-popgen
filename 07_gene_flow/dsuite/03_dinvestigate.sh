#!/bin/bash -l
#SBATCH --job-name=dinvest
#SBATCH --cpus-per-task=1
# Sliding-window f_dM (Dsuite Dinvestigate, 50 informative SNPs, step 5) for every trio of groups.
#   species level : all 3-combinations of PU BA FR CH AG AN
#   subgroup level: all 3-combinations of AG1 AG1-O AG2 AG2-O AN1-AN5
# Usage: sbatch 07_gene_flow/dsuite/03_dinvestigate.sh <s|a>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"

LVL=${1:?s|a}
if [ "${LVL}" = s ]; then groups=(PU BA FR CH AG AN); else groups=(AG1 AG1-O AG2 AG2-O AN1 AN2 AN3 AN4 AN5); fi
D=${WORK_DIR}/07_gene_flow/dsuite/${LVL}; mkdir -p "${D}/group3_list" "${D}/localFstats"
cd "${D}/group3_list"
for ((i=0;i<${#groups[@]};i++)); do for ((j=i+1;j<${#groups[@]};j++)); do for ((k=j+1;k<${#groups[@]};k++)); do
    echo -e "${groups[i]}\t${groups[j]}\t${groups[k]}" > "${groups[i]}_${groups[j]}_${groups[k]}.tsv"
done; done; done
cd "${D}/localFstats"
for file in ../group3_list/*.tsv; do
    "${DSUITE}" Dinvestigate -w 50,5 ../snp.${LVL}.sample09.recode.vcf ../${LVL}-dsuit-pop.tsv "${file}"
done
