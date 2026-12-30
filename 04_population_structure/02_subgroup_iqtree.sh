#!/bin/bash -l
#SBATCH --job-name=sub_iqtree
#SBATCH --cpus-per-task=128
# ML trees for the wild C. annuum groups (AG, AG1, AG2) from 4D-site SNPs.
# Usage: sbatch 04_population_structure/02_subgroup_iqtree.sh AG1
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

POP=${1:?population, e.g. AG / AG1 / AG2}
OUT=${WORK_DIR}/04_population_structure/iqtree_${POP}; mkdir -p "${OUT}"; cd "${OUT}"
bcftools view --threads "${SLURM_CPUS_PER_TASK:-128}" -Oz -S "${POP_DIR}/iqtree_wild/${POP}.txt" "${FOURD_VCF}" > "${POP}.vcf.gz"
# TODO (authors): VCF -> PHYLIP conversion of ${POP}.vcf.gz into ${POP}-4D.phy was done
# with vcf2phylip but the exact command was not archived. Fill in here, e.g.
#   python "${VCF2PHYLIP}" -i "${POP}.vcf.gz" ...  && mv <output>.phy "${POP}-4D.phy"
[ -s "${POP}-4D.phy" ] || { echo "missing ${POP}-4D.phy (see TODO above)" >&2; exit 1; }
iqtree -s "${POP}-4D.phy" -m MFP -B 2000 -nt "${SLURM_CPUS_PER_TASK:-128}" --bnni -T AUTO
