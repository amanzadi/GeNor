# Reading partitioned h2 (S-LDSC) and cell-type enrichment (LDSC-SEG)

## Partitioned h2 (`genor ldsc partitioned`)

- **Enrichment** = Prop._h2 / Prop._SNPs. It counts h2 the category shares with every overlapping
  category (a coding SNP is also conserved, also in a promoter flank). `Enrichment_p` tests whether
  per-SNP h2 differs inside and outside the category.
- **Coefficient z-score** tests tau, the category's contribution *conditional on the other 96
  annotations*. Report both: an enriched category with a coefficient z near 0 is explained by its
  overlap with other annotations. The question "does this annotation add anything" is answered by
  the coefficient (Gazal et al. 2017 normalise it as tau* to compare traits), not by enrichment.
- **Multiple testing.** 97 categories: Bonferroni 0.05 / 97 is about 5e-4.
- **Across traits.** Do not rank traits by enrichment or raw coefficients. Enrichment SEs grow as
  total h2 falls; raw tau scales with per-SNP h2. Compare tau* or enrichment with its SE, and only
  for traits with a well-estimated total h2 (h2 z-score clearly above 4; GeNor warns below 4).
- **Negative values** of Prop._h2 or enrichment in small categories are sampling noise
  (`ldsc_negative_enrichment`). With total h2 <= 0 nothing but coefficient z can be read
  (`ldsc_partitioned_h2_nonpositive`).
- `base` holds every SNP: Prop._SNPs and Prop._h2 are 1 and it has no enrichment p.
- MAF bins and LD-related annotations (MAFbin*, LLD_AFR, Recomb_Rate_10kb, Nucleotide_Diversity,
  Backgrd_Selection_Stat, CpG_Content, alleleage) are there to model the LD- and frequency-dependent
  architecture; they are covariates, not biological findings in themselves.
- The total h2 differs slightly from `ldsc h2` (different model and estimator).

## Cell types (`genor ldsc cts`)

- One test per line of the `.ldcts`: the cell-type annotation against its control (for gene
  expression sets, all genes) conditional on baseline v1.2. p is one-sided (more h2 than expected).
- Finucane et al. 2018 call a cell type significant at FDR < 5% within one set; the summary's
  `bonferroni_p` is stricter. Say which threshold you used.
- Related tissues share signal (brain regions, immune subsets): several hits in one system are one
  finding, not independent replications.
- Enrichment of specifically expressed genes points to tissues where trait-relevant genes are
  expressed. It does not name the causal cell type or prove the trait acts there.
- Cell-type LD scores must be the 1000G Phase 3 EUR HapMap3 set matching baseline v1.2
  (`cts_ldscores_missing_snps` otherwise).
