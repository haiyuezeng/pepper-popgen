#!/bin/bash -l
#SBATCH --job-name=sel_fst_pi
#SBATCH --cpus-per-task=1
# Fst and pi in 20 kb windows / 2 kb step for one population pair (same windows as XP-CLR),
# followed by the pi ratio (popA / popB) over shared windows.
# Usage: sbatch 08_selective_sweeps/02_fst_pi.sh <popA> <popB>
set -eo pipefail
REPO_DIR=${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}
source "${REPO_DIR}/config/config.sh"
conda activate popgen

A=${1:?popA}; B=${2:?popB}
OUT=${WORK_DIR}/08_selective_sweeps; mkdir -p "${OUT}/fst" "${OUT}/pi"
cd "${OUT}/fst"
vcftools --gzvcf "${GWAS_VCF}" --fst-window-size 20000 --fst-window-step 2000 \
    --weir-fst-pop "${POP_DIR}/selection_q0.9/${A}.txt" --weir-fst-pop "${POP_DIR}/selection_q0.9/${B}.txt" \
    --out Fst-pop${A}-pop${B}
cd "${OUT}/pi"
for P in ${A} ${B}; do
    [ -s ${P}_pi.windowed.pi ] || vcftools --gzvcf "${GWAS_VCF}" --window-pi 20000 --window-pi-step 2000 \
        --keep "${POP_DIR}/selection_q0.9/${P}.txt" --out ${P}_pi
done
# ---- pi ratio over common windows (key = CHR_START_END)
popA=${A}_pi.windowed.pi; popB=${B}_pi.windowed.pi
grep -v BIN "$popA" | awk '{print $1"_"$2"_"$3}' | sort > A.keys
grep -v BIN "$popB" | awk '{print $1"_"$2"_"$3}' | sort > B.keys
comm -12 A.keys B.keys > common.keys
awk '{print $1"_"$2"_"$3, $0}' "$popA" > A.tag
awk '{print $1"_"$2"_"$3, $0}' "$popB" > B.tag
# original: `while read k; do grep -w "$k" A.tag; done < common.keys` (quadratic);
# replaced by an equivalent hash join that keeps the order of common.keys
awk 'NR==FNR{row[$1]=$0; next} ($1 in row){print row[$1]}' A.tag common.keys > A.common
awk 'NR==FNR{row[$1]=$0; next} ($1 in row){print row[$1]}' B.tag common.keys > B.common
# CHR START END PI_A PI_B PIratio
paste A.common B.common | awk '{print $2, $3, $4, $6, $12, $6/$12}' > ${A}-${B}.piratio
rm -f A.keys B.keys common.keys A.tag B.tag A.common B.common
