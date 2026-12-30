#!/bin/bash
# =============================================================================
# Global configuration — sourced by every script in this repository.
# Edit the paths below to match your system before running anything.
#
# Scripts locate this file through REPO_DIR. Submit jobs from the repository
# root (e.g. `sbatch 05_genetic_diversity/01_fst_windows.sh`) or export
# REPO_DIR=/path/to/pepper-popgen beforehand.
# =============================================================================

# ---- Project layout ----------------------------------------------------------
export WORK_DIR=${WORK_DIR:-/path/to/workdir}          # all outputs are written below this directory
export POP_DIR=${REPO_DIR}/config/populations

# ---- Reference genome (C. annuum DH T2T assembly) ---------------------------
export REF=${REF:-/path/to/ref/DH.genome.T2T.fasta}
export REF_FAI=${REF}.fai
export REF_GFF=${REF_GFF:-/path/to/ref/Capsicum_annuum_genome.gff}
export GENE_LOC=${GENE_LOC:-/path/to/ref/Ca_gene_loc.tsv}  # chr  start  end  ID=gene;...
export FOURD_SITES=${FOURD_SITES:-/path/to/ref/DH.4Dsite.txt}  # chr<TAB>pos of four-fold degenerate sites
export CHROMS="DH01 DH02 DH03 DH04 DH05 DH06 DH07 DH08 DH09 DH10 DH11 DH12"
export CHR_NUMS="01 02 03 04 05 06 07 08 09 10 11 12"

# ---- Core variant sets (names used throughout the paper) --------------------
# FILT_VCF : hard-filtered SNPs of the 2,071 accessions
# GWAS_VCF : FILT_VCF + --max-missing 0.8 --maf 0.01 (biallelic), per-chromosome files merged
# FOURD_VCF: FILT_VCF restricted to four-fold degenerate sites
export VCF_DIR=${VCF_DIR:-${WORK_DIR}/vcf}
export FILT_VCF=${VCF_DIR}/all-2071-filted.vcf.gz
export GWAS_VCF=${VCF_DIR}/selection-gwas-2071-filted.vcf.gz
export GWAS_CHR_VCF_PATTERN=${VCF_DIR}/per_chr/{CHR}_gwas-snp.vcf.gz   # {CHR} = 01..12
export FOURD_VCF=${VCF_DIR}/2071.4D.vcf.gz

# ---- Population-genetic constants -------------------------------------------
export MU=6.96e-9          # mutation rate per site per generation
export GEN_TIME=1          # generation time (years)

# ---- Third-party software not available through conda -----------------------
export GTX=${GTX:-/path/to/gtx/bin/gtx}                       # GTX.CPU (commercial, licence required)
export RHWL_LICENSE_SERVER=${RHWL_LICENSE_SERVER:-host:port}  # GTX licence server
export POPLDDECAY_DIR=${POPLDDECAY_DIR:-/path/to/PopLDdecay}
export DSUITE=${DSUITE:-/path/to/Dsuite/Build/Dsuite}
export DTOOLS=${DTOOLS:-/path/to/Dsuite/utils/dtools.py}
export EASYSFS=${EASYSFS:-/path/to/easySFS/easySFS.py}
export FITCOAL_JAR=${FITCOAL_JAR:-/path/to/FitCoal1.1/FitCoal.jar}
export ANNOVAR_DIR=${ANNOVAR_DIR:-/path/to/annovar}
export VCF2PCACLUSTER=${VCF2PCACLUSTER:-/path/to/VCF2PCACluster/bin/VCF2PCACluster}
export VCF2PHYLIP=${VCF2PHYLIP:-/path/to/vcf2phylip.py}       # https://github.com/edgardomortiz/vcf2phylip (v2.9)
export PLINK2TREEMIX=${PLINK2TREEMIX:-/path/to/plink2treemix.py}  # shipped with TreeMix
export SEQBILITY_DIR=${SEQBILITY_DIR:-/path/to/seqbility-20091110} # https://lh3lh3.users.sourceforge.net/snpable.shtml
export MAKE_MAPPABILITY_MASK=${MAKE_MAPPABILITY_MASK:-/path/to/msmc-tools/makeMappabilityMask.py}

# Gene-annotation tools (see envs/annotation.yml)
export PASA_HOME=${PASA_HOME:-/path/to/PASApipeline}
export DEEPTE_DIR=${DEEPTE_DIR:-/path/to/DeepTE}
export GTF2FASTA=${GTF2FASTA:-/path/to/TransDecoder/util/gtf_genome_to_cdna_fasta.pl}
export GFFREAD=${GFFREAD:-gffread}

# ---- Conda environments (see envs/) ------------------------------------------
# Each script activates the environment it needs with `conda activate <name>`.
