# Software environments

| env (used in scripts) | definition | main tools |
|---|---|---|
| `popgen`  | `popgen.yml`  | vcftools, bcftools, PLINK 1.9/2, GATK4, ADMIXTURE, IQ-TREE 2, FastTree, TreeMix, GCTA, bedtools |
| `xpclr`   | `xpclr.yml`   | xpclr 1.1.2 |
| `smcpp`   | `smcpp.yml`   | SMC++ 1.15.5 |
| `easysfs` | –             | easySFS (python3, dadi) |
| `archetypal` | –          | archetypal-analysis (Gimbernat-Mayol et al. 2022) |
| `r_plot`  | –             | R 4.4 with CMplot, ggplot2, dplyr |
| annotation envs | `annotation.yml` (list) | EDTA, DeepTE, HISAT2/StringTie, PASA, BRAKER3, Liftoff, EVM, AGAT, BUSCO |

Tools not installed through conda are configured as paths in `config/config.sh`
(GTX, PopLDdecay, Dsuite, easySFS, FitCoal, ANNOVAR, VCF2PCACluster, vcf2phylip,
plink2treemix.py, seqbility, makeMappabilityMask.py, PASApipeline, DeepTE).
