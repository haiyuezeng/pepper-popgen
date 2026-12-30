#!/bin/bash -l
#SBATCH --job-name=snp_filter
#SBATCH --cpus-per-task=8
# -----------------------------------------------------------------------------
# TODO (authors): the hard-filtering step that produced
#   all-2071-filted.vcf.gz   (SNPs)  and  all-2071-filtered.indel.vcf.gz (InDels)
# from 2071_joint.vcf.gz was run interactively and no script was archived.
# Please add the exact commands / thresholds reported in the Methods here, e.g.
#   gatk SelectVariants -select-type SNP ...
#   gatk VariantFiltration --filter-expression "QD < 2.0 || FS > 60.0 || ..." ...
# The output must be bgzip-compressed and tabix-indexed:
#   tabix -p vcf all-2071-filted.vcf.gz
# -----------------------------------------------------------------------------
echo "05_hard_filter.sh is a placeholder - see comments in the script." >&2
exit 1
