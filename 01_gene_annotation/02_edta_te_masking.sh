#!/bin/bash -l
#SBATCH --job-name=edta
#SBATCH --cpus-per-task=64
# De novo TE library (EDTA 2.2, sensitive mode, with reference CDS), reclassification of
# LTR/unknown elements with DeepTE (plant model), soft-masking with RepeatMasker, and LAI.
# Usage: sbatch 01_gene_annotation/02_edta_te_masking.sh <id>
source "${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}/01_gene_annotation/lib.sh"

sample_id=${1:?sample id}
genome=${GENOME_DIR}/$(sample_field "$sample_id" genome)
cds=${REF_DB_DIR}/$(sample_field "$sample_id" edta_cds)
workdir=${ANN_OUT}/1-mask-TE/${sample_id}
mkdir -p "${workdir}"; cd "${workdir}"
base=$(basename "${genome}")
T=${SLURM_CPUS_PER_TASK:-64}

conda activate EDTA2.2
EDTA.pl --genome "${genome}" --species others --threads ${T} --step all --overwrite 0 \
        --sensitive 1 --anno 1 --cds "${cds}" --u ${MU}
# split library into LTR/unknown and the rest
grep "LTR/unknown" ${base}.mod.EDTA.anno/${base}.mod.EDTA.TElib.fa | sed 's/>//' | \
    seqtk subseq ${base}.mod.EDTA.anno/${base}.mod.EDTA.TElib.fa - > ${sample_id}_LTR_unknown.fa
grep -v "LTR/unknown" ${base}.mod.EDTA.anno/${base}.mod.EDTA.TElib.fa | sed 's/>//' | \
    seqtk subseq ${base}.mod.EDTA.anno/${base}.mod.EDTA.TElib.fa - > ${sample_id}_LTR_known.fa

conda activate DeepTE
python "${DEEPTE_DIR}/DeepTE.py" -i ${sample_id}_LTR_unknown.fa -sp P -m_dir "${DEEPTE_DIR}/Plants_model" -fam LTR
sed 's/LTR\/unknown__ClassI_LTR_Copia/LTR\/Copia/' opt_DeepTE.fasta | \
    sed 's/LTR\/unknown__ClassI_LTR_Gypsy/LTR\/Gypsy/' | \
    sed 's/LTR\/unknown__ClassI_LTR/LTR\/unknown/' > ${sample_id}_LTR_unknown_DeepTE.fa
cat ${sample_id}_LTR_known.fa ${sample_id}_LTR_unknown_DeepTE.fa > ${sample_id}.EDTA.TElib.final.fa

conda activate EDTA2.2
RepeatMasker -e rmblast -pa 20 -s -lib ${sample_id}.EDTA.TElib.final.fa "${genome}" -xsmall   # -> ${genome}.masked
LAI -t ${T} -genome "${genome}" -intact ${base}.mod.EDTA.raw/LTR/${base}.mod.pass.list \
    -all ${base}.mod.EDTA.anno/${base}.mod.out > ${sample_id}_lai.out
