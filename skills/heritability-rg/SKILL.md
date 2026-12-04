---
name: heritability-rg
description: SNP heritability (h2), genetic correlation (rg), partitioned h2 and cell-type enrichment with LD score regression in GeNor (genor ldsc h2 / rg / partitioned / cts). Use when the user asks for heritability, liability-scale h2 of a disease, genetic correlation between traits, the LDSC intercept or ratio (confounding vs polygenicity), evidence of sample overlap before Mendelian randomisation, or which functional annotations, tissues or cell types are enriched for heritability (S-LDSC, LDSC-SEG).
---

# Heritability and genetic correlation (LDSC)

## When to use

- How much trait variance common SNPs explain (h2), on the observed or liability scale.
- Whether inflation is confounding or polygenicity (intercept, ratio).
- Genetic correlation between two traits, and the cross-trait intercept as evidence of sample
  overlap for MR.
- Opt-in, EUR only: h2 partitioned over the 97 baselineLD v2.2 annotations (`ldsc partitioned`),
  and enrichment in cell-type or tissue annotations (`ldsc cts`, LDSC-SEG). Run them only when the
  user asks (they are not in `genor plan --mode automatic`).

## Inputs and prerequisites

- Genome-wide traits loaded with `genor sumstats load` (not hit lists), with N. For binary traits,
  case and control counts and the population prevalence.
- Same ancestry as the LD scores. GeNor picks them from the trait's recorded `--ancestry`:
  **EUR** (`genor setup ldsc`, 25 MB) or **EAS** (`genor setup ldsc-eas`, 278 MB download: the
  all-SNP `baseL2` column of the 1000G EAS S-LDSC baseline v1.2 archive plus EAS HapMap3 weights).
  Both are 1000G Phase 3, GRCh37, HapMap3 SNPs. **AFR, AMR, SAS** (`genor setup ldsc-afr` /
  `ldsc-amr` / `ldsc-sas`, one 77 MB archive for all three): Pan-UKB LD scores computed
  **in-sample from UK Biobank participants**, best matched to UKB-like samples; SAS uses the
  Pan-UKB CSA scores (serious warning `ldscores_proxy_population`). No MID or other LD scores
  (`no_ldscores_for_ancestry`). Matching is by rsID when more than half the IDs are rsIDs;
  otherwise positions must be GRCh37.
- Reference data (tell the user the size before fetching):

```bash
genor setup ldsc --yes          # EUR; ldsc-eas for EAS. MCP: setup(["ldsc"], confirmed_by_user=true)
```

## Steps

```bash
genor ldsc h2 runs/bmi --out runs/h2_bmi --json
genor ldsc h2 runs/mdd --pop-prev 0.15 --out runs/h2_mdd --json
genor ldsc rg runs/bmi runs/mdd --pop-prev2 0.15 --out runs/rg_bmi_mdd --json
```

MCP: `run_analysis("ldsc.h2", {"trait": ..., "pop_prev": 0.15, "out": ...})`,
`run_analysis("ldsc.rg", {"trait1": ..., "trait2": ..., "pop_prev1": ..., "pop_prev2": ..., "out": ...})`.
`ldsc rg` estimates both h2 values too, so a separate `h2` run is optional when you need both.

Partitioned h2 and cell types (EUR only; ask before the downloads: `ldsc-partitioned` is 739 MB,
1.1 GB on disk; `ldsc-cts` 619 MB):

```bash
genor setup ldsc-partitioned --yes
genor ldsc partitioned runs/bmi --out runs/partitioned_bmi --json      # --pop-prev K for binary traits
genor setup ldsc-cts --yes
genor ldsc cts runs/bmi --cts-ref /data/Multi_tissue_gene_expr.ldcts --out runs/cts_bmi --json
```

MCP: `run_analysis("ldsc.partitioned", {"trait": ..., "pop_prev": null, "out": ...})`,
`run_analysis("ldsc.cts", {"trait": ..., "cts_ref": ".../x.ldcts", "out": ...})`. The cell-type LD
scores are **supplied by the user**: the published LDSC-SEG sets sit in a requester-pays Google
bucket that GeNor does not fetch from; `genor sumstats sources ldsc-seg` says where they are. Paths
in the `.ldcts` file are relative to its folder.

Options: `--intercept 1` constrains the h2 intercept (only when the user has reason to; see
below). `--ref` / `--w` override the ancestry-based choice with other refdata names; the
ancestry check still applies.

## Defaults and why

Following the reference LDSC implementation (Bulik-Sullivan et al. 2015, Nat Genet 47:291;
rg: Bulik-Sullivan et al. 2015, Nat Genet 47:1236):

- Munging as `munge_sumstats.py`: SNVs only, strand-ambiguous SNPs removed, INFO >= 0.9 and
  MAF > 0.01 when present, SNPs with N < 90th percentile / 1.5 removed (`ldsc_low_n_removed`).
- HapMap3 SNPs via the LD scores; MHC excluded through the regression weights.
- Free intercept, two-step estimator (chi2 cutoff 30), 200 block jackknife for SEs.
- h2 refers to SNPs with MAF > 5% (`M_5_50`), the LDSC convention.
- Liability scale (Lee et al. 2011, AJHG 88:294): h2_liab = h2_obs x K^2 (1-K)^2 / (P (1-P) z^2),
  with K the population prevalence, P the sample prevalence (cases / (cases + controls)) and z
  the standard normal density at the liability threshold. GeNor needs both P (from
  `--n-cases/--n-controls` at load time) and K (`--pop-prev`, or `--population-prevalence` at load).

- `ldsc partitioned`: baselineLD v2.2 (Gazal et al. 2017, Nat Genet 49:1421), as
  `ldsc.py --h2 --overlap-annot --frqfile-chr --print-coefficients` (Finucane et al. 2015, Nat Genet
  47:1228): chi2 < max(0.001 x max N, 80), no two-step estimator, 200 blocks; shares and overlaps
  over 1000G EUR SNPs with 0.05 < MAF < 0.95. baselineLD v2.2 is the model its authors recommend
  for enrichment.
- `ldsc cts`: as `ldsc.py --h2-cts` (Finucane et al. 2018, Nat Genet 50:621): each cell type with
  its control and the 53 baseline v1.2 annotations, one-sided p of the cell-type coefficient.
  Baseline v1.2 is the model its authors recommend for ranking cell types.

## Decision points

- **Ask the user** for the population prevalence K of each binary trait. Do not use the GWAS case
  fraction. If unsure, report the observed-scale h2 and liability h2 under the user's stated range of K.
- **Ask the user** before constraining the intercept (`--intercept 1`). It narrows SEs only if
  there is truly no confounding and no sample overlap; it is wrong for GC-corrected files.
- **Tell the user**, for AFR, AMR or SAS GWAS, that the LD scores are UK Biobank in-sample
  (Pan-UKB), and for SAS that CSA stands in; ask whether that fits their cohort. For MID or other
  GWAS GeNor has no LD scores, and a different-ancestry reference gives biased estimates: stop
  rather than substitute. LDSC also assumes a homogeneous population; in recently admixed samples
  (many AFR and AMR cohorts) its estimates are unreliable even with matched LD scores.
- **Ask the user** before `ldsc partitioned` / `ldsc cts` downloads, and which cell-type LD score
  set to use for `ldsc cts` (they supply it). Both refuse non-EUR traits (`sldsc_eur_only`): stop,
  do not substitute.
- For rg between different ancestries GeNor warns (`rg_cross_ancestry`); a cross-ancestry method
  such as Popcorn is needed and is not in GeNor yet.

## Reading the output

`ldsc h2` summary: `h2_observed`, `h2_observed_se`, `h2_z`, `intercept`, `intercept_se`,
`lambda_gc`, `mean_chi2`, `n_snps`, `ratio`, `ratio_se` (when mean chi2 > 1), and for binary traits
`h2_liability`, `h2_liability_se`, `sample_prevalence`, `population_prevalence`.

`ldsc rg` summary: `rg`, `rg_se`, `z`, `p`, `gencov`, `gencov_se`, `gencov_intercept`,
`gencov_intercept_se`, `gencov_intercept_p`, `n_snps`, `h2_trait1{...}`, `h2_trait2{...}`.

`ldsc partitioned`: `partitioned.tsv` (one row per category: `Category`, `Prop._SNPs`, `Prop._h2`,
`Prop._h2_std_error`, `Enrichment`, `Enrichment_std_error`, `Enrichment_p`, `Coefficient`,
`Coefficient_std_error`, `Coefficient_z-score`) and a summary with the `ldsc h2` keys for the total,
`n_categories` and `top` (10 smallest enrichment p, `base` excluded). `ldsc cts`: `cell_types.tsv`
(`Name`, `Coefficient`, `Coefficient_std_error`, `Coefficient_P_value`, by p) and `n_tested`,
`bonferroni_p`, `top`. Reading them: [references/partitioned-and-cell-types.md](references/partitioned-and-cell-types.md).

Interpretation (detail in [references/ldsc-interpretation.md](references/ldsc-interpretation.md)):

- **Intercept** near 1: inflation is polygenic signal. Above 1: confounding (stratification,
  cryptic relatedness), or attenuation in very large GWAS. Below 1: probably GC-corrected.
- **Ratio** = (intercept - 1) / (mean chi2 - 1): share of inflation not explained by polygenicity.
  Near 0 is good; 0.1-0.2 is common in large GWAS; high ratios warrant caution.
- **h2 z < 4**: h2 is too imprecise for a meaningful rg with this trait (atlas recommendation).
- **mean chi2 < 1.02**: LDSC is unreliable; do not report h2 or rg as findings.
- **rg** is the same on observed and liability scales; prevalences only affect the h2 entries.
- **rg outside [-1, 1]** (GeNor flags |rg| > 1.2): almost always a low or noisy h2. Do not interpret.
- **Cross-trait intercept** (`gencov_intercept`) is approximately N_s x rho_p / sqrt(N1 N2), where
  N_s is the number of overlapping participants and rho_p their phenotypic correlation. Clearly
  non-zero (GeNor flags |z| > 3 as `sample_overlap_signal`; `gencov_intercept_p` gives the test):
  evidence of sample overlap (or shared confounding). Pass this to the MR decision on `--overlap`.
  Near zero does not prove no overlap (rho_p may be small).

## Failure signatures

| Code | Meaning | Fix |
|---|---|---|
| `refdata_missing` | LD scores / weights not downloaded | Tell the user the size, then `genor setup ldsc` (EUR), `ldsc-eas`, `ldsc-afr`, `ldsc-amr` or `ldsc-sas`. |
| `needs_user_decision` (exit 3) | ancestry unknown or `multi` | Ask; reload with `--ancestry`, or accept EUR for a mostly-EUR multi-ancestry GWAS. |
| `no_ldscores_for_ancestry` | GeNor has no LD scores for the trait's ancestry (EUR, EAS, AFR, AMR, SAS only) | Stop and say so; do not substitute EUR. |
| `ancestry_mismatch` | `--ref` given for another ancestry | Use the matching set or drop `--ref`/`--w`. |
| `n_missing` | trait has no N | Reload with `--n` or `--n-cases/--n-controls`. |
| `cannot_match_ldscores` | no rsIDs and positions not GRCh37 | Lift over to GRCh37, or load a file with rsIDs. |
| `ldsc_too_few_shared` | < 1,000 SNPs shared between traits in rg | Check that both are genome-wide and use rsIDs. |
| `refdata_corrupt`, `refdata_no_m` | incomplete LD score files (or `.annot`/`.frq` of different lengths) | `genor refdata remove <name>` then fetch again. |
| `sldsc_eur_only` | `ldsc partitioned` / `ldsc cts` on a non-EUR trait | Stop and say so; GeNor's S-LDSC data are EUR only. Do not substitute. |
| `cts_ref_missing` | the `.ldcts` file, or a prefix in it, does not exist | Check the path; prefixes are relative to the `.ldcts` folder. |
| `cts_ref_empty` | the `.ldcts` file has no lines | Use the set's own `.ldcts` file. |
| `cts_ldscores_missing_snps` | the cell-type LD scores lack baseline SNPs | They were made for another SNP set; use 1000G Phase 3 EUR HapMap3 LD scores. |

Warnings: `ldsc_low_chi2` (serious), `ldsc_h2_weak` (h2 z < 4), `ldsc_intercept_high` (> 1.1,
serious), `ldsc_intercept_low` (< 0.95), `ldsc_few_snps` (< 200,000 SNPs overlap the LD scores;
LDSC expects about 1M HapMap3 SNPs), `ldsc_low_n_removed`, `rsid_from_position`,
`rg_cross_ancestry` (serious), `rg_negative_h2` (h2 <= 0 for one trait; rg undefined),
`rg_out_of_bounds` (serious), `sample_overlap_signal`, `ldscores_proxy_population` (serious: SAS
GWAS run on the Pan-UKB CSA scores; report it); for `ldsc partitioned` also
`ldsc_partitioned_h2_nonpositive` (serious: total h2 <= 0, shares and enrichments meaningless) and
`ldsc_negative_enrichment` (info: negative enrichment estimates are noise).

The `ask_user` "What is the population prevalence of <trait>?" also appears when K was given
but case and control counts were not loaded; liability conversion needs both.

## What not to conclude

- h2 is SNP heritability of common HapMap3 variants, not twin or total heritability.
- A non-zero rg is not causation and says nothing about direction (that is MR's question).
- rg is genome-wide; local shared signals can exist with rg near 0 (see `pleiotropy-condfdr`).
- A significant rg with tiny h2 or out-of-bounds values is not a finding.
- An enriched annotation or cell type is not a causal mechanism or the causal cell; see
  [references/partitioned-and-cell-types.md](references/partitioned-and-cell-types.md).

## Related skills

`genomic-sem` (three or more traits: genetic covariance matrix and factor models), `sumstats-qc`,
`mendelian-randomisation` (uses the cross-trait intercept), `pleiotropy-condfdr`,
`gwas-concepts`, `interpretation-and-reporting`.
