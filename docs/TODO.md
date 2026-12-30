# Steps not covered by archived scripts

These steps were run interactively or outside the cluster. Please add scripts, or describe the
commands in the Methods, before publishing.

| # | step | where it belongs | status |
|---|---|---|---|
| 1 | Hard filtering of the joint VCF -> `all-2071-filted.vcf.gz` (SNP) and `all-2071-filtered.indel.vcf.gz` | `02_variant_calling/05_hard_filter.sh` | placeholder |
| 2 | Generation of the 4D-site list `DH.4Dsite.txt` from the DH T2T annotation | `02_variant_calling/07_fourfold_sites.sh` | missing |
| 3 | Building the ANNOVAR database (`genome_refGene.txt`, `genome_refGeneMrna.fa`) from the DH T2T GFF | `03_variant_annotation/` | missing |
| 4 | VCF -> PHYLIP conversion for the wild *C. annuum* IQ-TREE runs (`AG*-4D.phy`) | `04_population_structure/02_subgroup_iqtree.sh` | TODO in script |
| 5 | LD pruning producing `all.LDfilter.bed` (archetypal analysis input) | `04_population_structure/05_archetypal_analysis.sh` | missing |
| 6 | ReMIXTURE analysis (R) on the IBS matrices | `04_population_structure/` | missing |
| 7 | Plotting of trees, PCA, ADMIXTURE, Fst/π, LD, SMC++, TreeMix (R) | per module | missing |
| 8 | Conversion of easySFS output into the FitCoal SFS input (`<POP>-sfs.tsv`) | `06_demographic_history/sfs_fitcoal/02_fitcoal.sh` | missing |
| 9 | Exact Dsuite `Fbranch` / `dtools.py` command line (reconstructed) | `07_gene_flow/dsuite/02_fbranch.sh` | please verify |
| 10 | Overlap of XP-CLR / Fst / π-ratio top windows and extraction of candidate genes (`highly-selected-annotation/`); the π-ratio top-5 % extraction was reconstructed in `03_top_windows.sh` and reproduces the archived window set | `08_selective_sweeps/` | missing |
