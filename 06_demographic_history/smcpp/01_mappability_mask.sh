#!/bin/bash -l
#SBATCH --job-name=smc_mask
#SBATCH --cpus-per-task=19
# Genome mappability mask (SNPable, k = 35, r = 0.5) for SMC++.
# Requires seqbility-20091110 (H. Li) and makeMappabilityMask.py (msmc-tools, python2).
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

OUT=${WORK_DIR}/06_demographic_history/smcpp/mask; mkdir -p "${OUT}"; cd "${OUT}"
ln -sf "${REF}" ref.fa
"${SEQBILITY_DIR}/splitfa" ref.fa 35 > ref.fq
bwa index -a bwtsw ref.fa
bwa aln -R 1000000 -O 3 -E 3 -t "${SLURM_CPUS_PER_TASK:-19}" ref.fa ref.fq | bwa samse ref.fa - ref.fq > ref.sam
"${SEQBILITY_DIR}/gen_raw_mask.pl" ref.sam > ref.sam.mask
"${SEQBILITY_DIR}/gen_mask" -l 35 -r 0.5 ref.sam.mask > ref.sam.mask.fa
python2 "${MAKE_MAPPABILITY_MASK}" ref.sam.mask.fa ref.{}.mask.bed.gz
cat ref.*.mask.bed.gz > ref.mask.bed.gz
rm -f ref.sam ref.fq ref.sam.mask
