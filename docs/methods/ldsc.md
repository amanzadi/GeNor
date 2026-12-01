# LDSC heritability and genetic correlation

## What it answers

LD score regression (LDSC) estimates how much of the variation in a trait is explained by common
SNPs (**SNP heritability, h2**) and how strongly the genetic effects of two traits are correlated
(**genetic correlation, rg**). The regression intercept tells polygenic signal apart from
confounding such as population stratification, and the cross-trait intercept of `ldsc rg` is
evidence for sample overlap between two GWAS, which matters for
[Mendelian randomisation](mendelian-randomisation.md).

Do not use it for causal direction (that is MR), for a single locus (see
[colocalisation](colocalisation.md)), for files that are not genome-wide, or for ancestries other
than EUR and EAS.

## Requirements

| Item | What it must contain |
|---|---|
| Input traits | Genome-wide traits from [`genor sumstats load`](sumstats.md) with `z` and `n`. For liability-scale h2 of a binary trait: case and control counts at load time and the population prevalence. |
| Variant IDs | rsIDs (more than half of `variant_id` starting with `rs`). Otherwise the trait must be on GRCh37, and rsIDs are assigned from the LD-score positions (`rsid_from_position`). |
| Ancestry | `EUR` or `EAS`, recorded at load time. GeNor picks the LD scores from it and never substitutes another ancestry. |
| Build | The LD scores are GRCh37. |

Reference data (one-off, from `genor setup`; sizes are download / on disk):

| Component | Installs | Download | On disk | Ancestry |
|---|---|---|---|---|
| `ldsc` | `ldsc-ldscores-eur`, `ldsc-weights-eur` | 25 MB | 25 MB | EUR |
| `ldsc-eas` | `ldsc-ldscores-eas`, `ldsc-weights-eas` | 278 MB | 281 MB | EAS |

Both are 1000 Genomes Phase 3, GRCh37, HapMap3 SNPs, from Zenodo record 10515792 (CC BY 4.0). The
EAS scores are the all-SNP `baseL2` column of the S-LDSC baseline v1.2 EAS archive. There are no LD
scores for AFR, AMR, SAS or other ancestries: GeNor stops with `no_ldscores_for_ancestry`. No
external tool is needed; the regression code is vendored unmodified from the Python 3 port of LDSC.

## How to run it

```bash
genor ldsc h2 TRAIT_DIR [--pop-prev K] [--intercept VALUE] [--ref NAME --w NAME] [--out DIR]
genor ldsc rg TRAIT_DIR1 TRAIT_DIR2 [--pop-prev1 K1] [--pop-prev2 K2] [--ref NAME --w NAME] [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--out`, `-o` | `genor_runs/h2_<trait dir>` or `genor_runs/rg_<dir1>_<dir2>` | Run directory to write. |
| `--pop-prev`, `--pop-prev1`, `--pop-prev2` | the value given at load time | Population prevalence of a binary trait. |
| `--intercept` (h2 only) | free | Constrain the intercept (for example to 1). Only with a reason: see below. |
| `--ref`, `--w` | by the trait's ancestry (for `rg`, trait 1's) | Names of the LD score and weight datasets (`genor refdata list`). The ancestry check still applies. |

MCP: `run_analysis("ldsc.h2", {"trait": ..., "pop_prev": 0.15, "intercept": null, "out": ...})` and
`run_analysis("ldsc.rg", {"trait1": ..., "trait2": ..., "pop_prev1": ..., "pop_prev2": ..., "out": ...})`.
Install the data with `setup(["ldsc"], confirmed_by_user=true)` after the user agrees.

### Worked example

```bash
genor setup ldsc --yes                      # 25 MB, once
genor ldsc h2 runs/mdd --out runs/h2_mdd
genor ldsc rg runs/bmi runs/mdd --out runs/rg
```

`runs/mdd` was loaded with `--population-prevalence 0.15` and case/control counts, so the h2 result
includes the liability scale (abridged from a real run):

```json
{"command": "ldsc.h2",
 "summary": {"trait": "MDD_sim", "h2_observed": 0.0641, "h2_observed_se": 0.0031, "h2_z": 20.6,
             "intercept": 0.9947, "intercept_se": 0.0115, "lambda_gc": 1.2245, "mean_chi2": 1.2599,
             "n_snps": 97810, "ratio": -0.0205, "ratio_se": 0.0444,
             "h2_liability": 0.0913, "h2_liability_se": 0.0044,
             "sample_prevalence": 0.3, "population_prevalence": 0.15},
 "warnings": [{"code": "ldsc_few_snps", "severity": "warning"}]}
```

and the genetic correlation (the simulation truth is 0.15):

```json
{"command": "ldsc.rg",
 "summary": {"trait1": "BMI_sim", "trait2": "MDD_sim", "n_snps": 97810,
             "rg": 0.1419, "rg_se": 0.0316, "z": 4.49, "p": 7.2e-06,
             "gencov": 0.0163, "gencov_se": 0.0035,
             "gencov_intercept": 0.0192, "gencov_intercept_se": 0.0141, "gencov_intercept_p": 0.17,
             "h2_trait1": {"h2_observed": 0.205, "intercept": 1.064, "...": "..."},
             "h2_trait2": {"h2_observed": 0.0643, "h2_liability": 0.0915, "...": "..."}}}
```

`ldsc_few_snps` appears because the example holds about 98,000 SNPs instead of the roughly one
million HapMap3 SNPs of a real GWAS.

## Inputs in detail

GeNor reproduces the data handling of LDSC's `munge_sumstats.py` before the regression:

- SNVs only; strand-ambiguous (A/T, C/G) SNPs removed.
- INFO of 0.9 or more when an INFO column exists (variants below 0.9 are removed).
- MAF above 0.01 when a frequency column exists.
- SNPs with N below the 90th percentile of N divided by 1.5 removed (`ldsc_low_n_removed`).
- Duplicate SNP IDs removed (first kept); only SNPs in the HapMap3 LD score set remain.
- The MHC is excluded through the regression weights.

The regression uses 200 block-jackknife blocks in LD-score reference order. h2 uses LDSC's
two-step estimator (chi-squared cut-off 30) when the intercept is free; the genetic-correlation
command does not use the two-step estimator (as `ldsc.py --rg` does not), so the h2 values reported
inside `rg` can differ a little from a separate `ldsc h2` run, and cover only the SNPs shared by
both traits.

## Outputs in detail

| File | Contents |
|---|---|
| `h2.json` (h2 run) | The `summary` below without `trait`. |
| `rg.json` (rg run) | The `summary` below. |
| `manifest.json`, `result.json` | Provenance (input checksums, LD score datasets with SHA-256, warnings, citations) and the short result. |

`ldsc h2` summary keys:

| Key | Meaning |
|---|---|
| `h2_observed`, `h2_observed_se` | SNP heritability on the observed scale and its jackknife SE. |
| `h2_z` | `h2_observed / h2_observed_se`. |
| `intercept`, `intercept_se` | LDSC intercept: 1 means all inflation is polygenic signal. |
| `lambda_gc`, `mean_chi2` | Computed on the SNPs used in the regression. |
| `n_snps` | SNPs used. |
| `ratio`, `ratio_se` | `(intercept - 1) / (mean_chi2 - 1)`, only if `mean_chi2` > 1: the share of inflation not explained by polygenicity. |
| `h2_liability`, `h2_liability_se`, `sample_prevalence`, `population_prevalence` | Binary traits with both prevalences known. |

`ldsc rg` summary keys:

| Key | Meaning |
|---|---|
| `trait1`, `trait2`, `n_snps` | Names and SNPs shared after allele alignment (at least 1,000 are needed). |
| `rg`, `rg_se`, `z`, `p` | Genetic correlation, SE, Z and two-sided P. When either h2 is not positive, `rg`, `rg_se` and `p` are `null` and `z` is absent. |
| `gencov`, `gencov_se` | Genetic covariance and its SE. |
| `gencov_intercept`, `gencov_intercept_se`, `gencov_intercept_p` | Cross-trait intercept, its SE and its test against 0. |
| `h2_trait1`, `h2_trait2` | The h2 dictionary above, for each trait. |

## How to read the result

- **Scale.** `h2_observed` is on the scale of the analysed phenotype (for a case-control trait it
  depends on the case fraction in the sample). `h2_liability` is comparable across studies and
  needs both the sample prevalence P (from the case and control counts) and the population
  prevalence K: h2_liability = h2_observed x K^2 (1-K)^2 / (P (1-P) z^2), with z the standard
  normal density at the liability threshold (Lee et al. 2011). `rg` is the same on both scales.
- **Heritability** refers to common SNPs (MAF above 5%) on the HapMap3 set. It is not twin or total
  heritability.
- **Intercept.** Near 1: inflation is polygenic signal. Clearly above 1: confounding (stratification,
  cryptic relatedness) or a wrong N. Below 1: usually a file that was already GC-corrected. Use the
  intercept, not `lambda_gc`, to judge confounding.
- **Ratio.** Near 0 is good; 0.1-0.2 is common in large GWAS; a high ratio calls for caution. It is
  noisy when `mean_chi2` is close to 1.
- **`h2_z`.** Below 4, the h2 is too imprecise for a meaningful rg with this trait.
- **`rg`.** A non-zero rg is not causation and gives no direction. Values far outside [-1, 1]
  almost always mean a low or noisy h2; do not interpret them.
- **Cross-trait intercept.** It is approximately N_s x rho / sqrt(N1 N2), where N_s is the number
  of shared participants and rho their phenotypic correlation. A clearly non-zero value is evidence
  of sample overlap (or shared confounding); a value near 0 does not prove there is no overlap.
- In the example, the rg of 0.142 (SE 0.032) is close to the simulated truth of 0.15 and the
  cross-trait intercept does not differ from 0 (P = 0.17). The standalone `ldsc h2` of BMI_sim
  gives 0.226 against a simulated 0.20; the h2 inside `rg` gives 0.205.

## What to be aware of

**Decisions left to you.**

- The population prevalence of each binary trait (not the case fraction of the GWAS). If you are
  unsure, report the observed-scale h2 and the liability h2 over your stated range of K.
- Whether to constrain the intercept (`--intercept 1`). It narrows the SE only if there is no
  confounding and no sample overlap, and it is wrong for GC-corrected files.
- What to do for AFR, AMR, SAS, MID or other ancestries: stop rather than substitute. LDSC also
  assumes a homogeneous population; it is unreliable in recently admixed samples even with matched
  scores.
- When `ldsc h2` finishes on a binary trait without a liability estimate, GeNor adds an `ask_user`
  question for the missing case/control counts or population prevalence.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `ldsc_low_chi2` | serious | Mean chi-squared below 1.02: too little signal for LDSC. Do not report h2 or rg. |
| `ldsc_h2_weak` | warning | `h2_z` below 4: genetic correlations with this trait will be imprecise. |
| `ldsc_intercept_high` | serious | Intercept above 1.1: confounding, cryptic relatedness or a misspecified N. |
| `ldsc_intercept_low` | warning | Intercept below 0.95: the file may be GC-corrected already. |
| `ldsc_few_snps` | warning | Fewer than 200,000 SNPs overlap the LD scores; SEs will be larger. |
| `ldsc_low_n_removed` | info | SNPs with N below N90/1.5 were removed (munge default). |
| `rsid_from_position` | info | No rsIDs: rsIDs were assigned from GRCh37 positions. |
| `rg_cross_ancestry` | serious | The two traits have different ancestries; standard LDSC rg assumes shared LD. |
| `rg_negative_h2` | serious | One trait has h2 of 0 or less; rg is undefined (reported as `null`). |
| `rg_out_of_bounds` | serious | `abs(rg)` above 1.2. Usually a low h2; do not interpret. |
| `sample_overlap_signal` | warning | The cross-trait intercept differs from 0 by more than 3 SE: evidence of overlap or shared confounding. Pass it to the MR `--overlap` decision. |

**Errors:** `refdata_missing` (LD scores not installed; the hint gives the command),
`no_ldscores_for_ancestry`, `ancestry_mismatch` (`--ref` of another ancestry), `n_missing`,
`cannot_match_ldscores` (no rsIDs and not GRCh37), `ldsc_too_few_shared`, `refdata_corrupt` and
`refdata_no_m` (incomplete LD score files: `genor refdata remove <name>` and fetch again),
`needs_user_decision` (exit code 3: ancestry unknown or `multi`).

**Common mistakes.** Passing a list of hits instead of a genome-wide file; using the case fraction
as the population prevalence; reading `lambda_gc` as confounding; comparing observed-scale h2
across studies with different case fractions. Partitioned LDSC, cross-ancestry rg (Popcorn) and
heritability enrichment are not in GeNor.

## Validation

GeNor's h2, rg, standard errors and intercepts agree with the original `ldsc.py --h2` / `--rg`
(CBIIT/ldsc `ldsc313` at 128f996) to a relative tolerance of 1e-6 on the same munged input
(`tests/test_ldsc_golden.py`, marked `slow`: it downloads 25 MB). The data-handling step
reproduces `munge_sumstats.py`. On the bundled simulated data the rg is 0.142 against a truth of
0.15. See [Validation](../validation.md).

## References

- Bulik-Sullivan BK, et al. LD Score regression distinguishes confounding from polygenicity in
  genome-wide association studies. Nat Genet 2015;47:291-295.
  doi:[10.1038/ng.3211](https://doi.org/10.1038/ng.3211)
- Bulik-Sullivan B, et al. An atlas of genetic correlations across human diseases and traits. Nat
  Genet 2015;47:1236-1241. doi:[10.1038/ng.3406](https://doi.org/10.1038/ng.3406)
- S-LDSC reference files (1000 Genomes Phase 3). Zenodo record 10515792, CC BY 4.0.
  doi:[10.5281/zenodo.10515792](https://doi.org/10.5281/zenodo.10515792)
- Lee SH, et al. Estimating missing heritability for disease from genome-wide association studies.
  Am J Hum Genet 2011;88:294-305
  doi:[10.1016/j.ajhg.2011.02.002](https://doi.org/10.1016/j.ajhg.2011.02.002) (the liability-scale
  conversion; in `citations.toml` as `liability-scale`, but `ldsc h2` does not yet record it in run manifests).

See also: [Reference data and tools](../reference-data.md), [CLI reference](../cli.md).
