# Pepper (*Capsicum*) population genomics — analysis code

Code accompanying the population-genomic analysis of **2,071 resequenced *Capsicum* accessions**
and the gene annotation of the pan-genome assemblies.

> Citation: _to be added after publication_ (journal, DOI)

All variant-based analyses use the *C. annuum* **DH T2T** assembly as reference
(12 chromosomes `DH01`–`DH12`). Scripts are written for a Slurm cluster but run with plain
`bash` as well (array tasks take the index from `SLURM_ARRAY_TASK_ID`).

## Workflow

```
 pan-genome assemblies ──► 01 gene annotation (EDTA → RNA-seq/PASA → BRAKER3 → Liftoff/GMAP → EVM → PASA update)

 clean reads ─► 02 GTX wgs (GVCF) ─► gtx joint (per chr) ─► merge ─► hard filter ─► all-2071-filted.vcf.gz  (FILT_VCF)
                                                                          │
               ┌──────────────────────────────┬───────────────────────────┼──────────────────────────┐
         4D sites (FOURD_VCF)        MAF≥0.01, miss≤0.2 (GWAS_VCF)     core q≥0.9 complete-data VCF    03 ANNOVAR
               │                              │                          │
   04 trees / PCA / ADMIXTURE       05 Fst  08 XP-CLR/Fst/π           06 easySFS → FitCoal
      Archetypal / IBS              09 GCTA fastGWA                   07 TreeMix, Dsuite (D, f-branch, f_dM)
                                    05 π, Tajima's D, LD (FILT_VCF)   06 SMC++ (FILT_VCF subsamples)
                                    10 QTL-region trees
```

## Repository layout

| folder | analysis | key tools |
|---|---|---|
| `config/` | paths (`config.sh`) and sample/population lists | – |
| `01_gene_annotation/` | TE annotation and masking, transcript and homology evidence, ab initio prediction, consensus models | BUSCO 6, EDTA 2.2.2, DeepTE, RepeatMasker, LAI, HISAT2, StringTie, PASA, TransDecoder 5.5, BRAKER 3.0.8, Liftoff 1.6.3, GMAP, EVM 2.1, AGAT 1.6.1 |
| `02_variant_calling/` | read mapping, GVCF, joint genotyping, SNP sets | GTX, GATK4, vcftools, PLINK 2 |
| `03_variant_annotation/` | SNP/InDel functional annotation | ANNOVAR |
| `04_population_structure/` | phylogeny, PCA, ADMIXTURE, archetypal analysis, IBS | vcf2phylip, FastTree 2.1.11, IQ-TREE 2.3.6, PLINK, ADMIXTURE 1.3, VCF2PCACluster |
| `05_genetic_diversity/` | Fst, π, Tajima's D, LD decay | vcftools 0.1.16, PopLDdecay |
| `06_demographic_history/` | SMC++ (20 × 8-sample replicates), SFS + FitCoal | SMC++ 1.15.5, easySFS, FitCoal 1.1 |
| `07_gene_flow/` | TreeMix (m = 0–8), Dsuite Dtrios / Fbranch / Dinvestigate | TreeMix, Dsuite |
| `08_selective_sweeps/` | XP-CLR + Fst + π-ratio top-5 % windows, CM334 RBH annotation | xpclr 1.1.2, vcftools, BLAST+ |
| `09_GWAS/` | GRM, sparse GRM, fastGWA (170 quantitative + 254 binary traits), Manhattan plots | GCTA 1.94.1, CMplot |
| `10_candidate_loci/` | local trees of fruit-trait QTL (Fl3.1, Fl10.1, FW1.1) | vcf2phylip, FastTree |
| `envs/` | conda environment definitions | – |
| `docs/provenance.tsv` | mapping of every script to the original working scripts | – |
| `docs/TODO.md` | steps whose scripts were not archived | – |

## Groups and sample sets

Groups: species level — *C. pubescens* (PU), *C. baccatum* (BA), *C. frutescens* (FR),
*C. chinense* (CH), *C. annuum* wild (AG) and cultivated (AN); *C. annuum* subgroups — AG1, AG1-O,
AG2, AG2-O, AN1–AN5. Sample lists in `config/populations/`:

| set | used by |
|---|---|
| `all_members/` — all accessions assigned to a group | π, Tajima's D, LD decay, species-level Fst |
| `core_q0.9/` — accessions with ADMIXTURE membership ≥ 0.9 | subgroup-level Fst, SMC++, easySFS/FitCoal |
| `treemix/`, `dsuite/` — core samples (+ outgroup 2302 for Dsuite) | TreeMix, Dsuite, easySFS |
| `selection_q0.9/` — core samples (AG = AG1 + AG2) | XP-CLR, selection Fst/π |
| `iqtree_wild/` | IQ-TREE trees of wild *C. annuum* |

Key constants: mutation rate μ = 6.96 × 10⁻⁹ per site per generation, generation time = 1 year.

## Usage

1. Install the environments in `envs/` and the non-conda tools listed in `envs/README.md`.
2. Edit `config/config.sh` (reference genome, working directory, tool paths).
3. Run the numbered scripts of each module **from the repository root**, e.g.

```bash
cd pepper-popgen
sbatch 02_variant_calling/03_gtx_joint_by_chr.sh gvcf.list joint_vcf/
sbatch 05_genetic_diversity/01_fst_windows.sh s                     # 15 species pairs
sbatch --array=1-36 05_genetic_diversity/01_fst_windows.sh a        # 36 subgroup pairs
while read A B; do sbatch 08_selective_sweeps/01_xpclr.sh $A $B; done < <(grep -v '^#' 08_selective_sweeps/pairs.tsv)
```

Each script documents its inputs, outputs and parameters in its header.
Batch scripts that were originally generated per chromosome, per sample or per population pair
(e.g. 72 XP-CLR job files) are provided as one template plus an array or loop; tool parameters are unchanged.

## Notes

* GTX (`gtx wgs`, `gtx joint`) is a commercial, FPGA/CPU-accelerated implementation of
  BWA-MEM + GATK HaplotypeCaller/GenotypeGVCFs; it needs a licence server (`RHWL_LICENSE_SERVER`).
* Raw reads were delivered as clean (adapter- and quality-trimmed) FASTQ by the sequencing provider.
* Third-party helper scripts are not redistributed: vcf2phylip.py (E. M. Ortiz), plink2treemix.py
  (TreeMix), seqbility (H. Li), makeMappabilityMask.py (msmc-tools). `06_demographic_history/smcpp/runsmcpp.bash`
  is a locally modified copy of a public SMC++ wrapper (author credited in its header).
* Steps whose scripts are missing from the archive are listed in `docs/TODO.md` and marked `TODO` in the scripts.

## License

MIT — see `LICENSE`.
