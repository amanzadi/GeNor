# Mendelian randomisation (two-sample)

## What it answers

Two-sample Mendelian randomisation (MR) asks whether a trait (the **exposure**) has a causal effect
on another trait (the **outcome**), using genetic variants associated with the exposure as
instruments and the two GWAS summary statistics sets. GeNor selects and clumps the instruments,
harmonises the alleles, runs a main estimator and five sensitivity estimators, computes the
diagnostics, draws four plots and fills a STROBE-MR checklist.

MR estimates the effect of lifelong, genetically predicted differences in the exposure. It is valid
only under three instrumental-variable assumptions (relevance, independence, exclusion
restriction), and it does not prove causation. Do not use it to estimate the effect of an
intervention, for traits without genome-wide significant variants, or across ancestries without
checking that effects transport.

## Requirements

| Item | What it must contain |
|---|---|
| Exposure and outcome | Two traits from [`genor sumstats load`](sumstats.md), both with `beta` and `standard_error` (a Z/P-only or sample-size meta-analysed trait stops the run with `mr_needs_beta_se`), ideally with allele frequencies and N. Same ancestry. |
| Variant matching | Shared rsIDs (more than half of the exposure's IDs are rsIDs and some overlap), else chromosome and position in both. |
| Build, ancestry | For LD clumping the exposure must be on GRCh37 with rsIDs and a recorded ancestry. |
| LD panel and PLINK 2 | For `--clump-mode plink` (default): `genor setup clump-eur` (277 MB download, 1.5 GB on disk), `clump-eas` (310 MB, 1.7 GB), or `clump-afr` / `clump-amr` / `clump-sas` (1.5 GB, 7.3 GB). Details in [Clumping](clumping.md). Not needed with `--clump-mode distance` or `--instruments`. |
| Facts only you can give | Which trait is the exposure and which the outcome, in what units, and whether the two GWAS share participants. |

Run [`genor ldsc rg`](ldsc.md) first if you can: its cross-trait intercept is evidence on sample
overlap.

## How to run it

```bash
genor mr run --exposure EXPOSURE_DIR --outcome OUTCOME_DIR [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--exposure`, `--outcome` | required | Trait directories. |
| `--out`, `-o` | `genor_runs/mr_<exposure>_<outcome>` | Run directory to write. |
| `--p-threshold` | 5e-8 | Instrument P threshold in the exposure GWAS. |
| `--clump-mode` | `plink` | `plink` (LD panel) or `distance` (no LD; approximate, serious warning). |
| `--panel` | by ancestry | LD panel dataset name, for example `g1000-eur`. |
| `--clump-r2` | 0.001 | LD r-squared threshold for clumping. |
| `--clump-kb` | 10000 | Clumping window in kb. |
| `--instruments` | none | File whose first column lists the variant IDs to use. Skips the threshold and clumping; GeNor does not re-check their significance or independence. |
| `--exclude-mhc` | off | Drop instruments in chr6:25-34 Mb. |
| `--overlap` | not stated | Your statement on sample overlap: `none`, `partial`, `substantial` or `unknown`. If absent the run finishes with an `ask_user` question. The value is recorded, not used in the estimates. |
| `--nboot` | 1000 | Bootstrap replicates for the weighted median and mode SEs. |
| `--seed` | 1 | Random seed. |

MCP: `run_analysis("mr", {"exposure": "runs/bmi", "outcome": "runs/mdd", "overlap": "none", "out": "runs/mr"})`.
Runs with bootstraps can exceed the MCP wait: poll `job_status` and `job_result`. The parameters
`clump_r2` and `clump_kb` are accepted although the `list_methods` text does not list them.

### Worked example

PLINK 2 and the LD panels are not installed where this example was produced, so it uses
`--clump-mode distance`; with LD clumping you would get a different instrument set (see the end of
this section). The overlap is `none` because the simulated GWAS are independent.

```bash
genor mr run --exposure runs/bmi --outcome runs/mdd --clump-mode distance --overlap none --out runs/mr
```

Result (abridged from a real run):

```json
{"status": "ok", "command": "mr", "run_dir": "runs/mr",
 "summary": {
   "exposure": "BMI_sim", "outcome": "MDD_sim", "n_candidates": 260,
   "clump": {"mode": "distance", "preset": "mr", "p1": 5e-08, "r2": 0.001, "kb": 10000, "n_index": 108},
   "n_instruments_clumped": 108, "nsnp": 108, "n_missing_in_outcome": 0,
   "harmonisation": {"matched_on": "variant_id", "n_shared": 108, "aligned": 62, "swapped": 46,
                     "strand_flipped": 0, "palindromic": 0, "palindromic_dropped": 0,
                     "allele_mismatch_dropped": 0, "n_kept": 108},
   "heterogeneity_ivw": {"Q": 264.5, "Q_df": 107, "Q_pval": 2.4e-15},
   "pleiotropy_egger": {"intercept": -0.00281, "se": 0.00138, "pval": 0.0434},
   "I2_GX": 0.954, "F": {"F_mean": 115.5, "F_min": 30.3, "n_weak_F_lt_10": 0},
   "steiger": {"r2_exposure": 0.0416, "r2_outcome": 0.0021, "correct_causal_direction": true},
   "estimates": [{"method": "IVW", "b": 0.1533, "se": 0.0188, "pval": 3.7e-16},
                 {"method": "MR-Egger", "b": 0.2324, "se": 0.0429, "pval": 3.8e-07},
                 {"method": "Weighted median", "b": 0.1471, "se": 0.0184},
                 {"method": "Weighted mode", "b": 0.1495, "se": 0.0230}],
   "main_or": 1.166, "main_or_95ci": [1.123, 1.209],
   "direction_consistent_across_methods": true, "sample_overlap": "none",
   "strobe_mr": {"filled": 7, "partial": 7, "human": 6}},
 "warnings": [{"code": "distance_clumping", "severity": "serious"},
              {"code": "mr_heterogeneity", "severity": "warning"},
              {"code": "mr_directional_pleiotropy", "severity": "serious"},
              {"code": "steiger_binary_approx", "severity": "info"}]}
```

The simulated truth is a causal effect of 0.15, with three planted pleiotropic instruments, which
the heterogeneity and Egger-intercept warnings pick up. With LD clumping against the EUR panel,
the README and [Validation](../validation.md) report 141 instruments and an IVW estimate of 0.136
(SE 0.018); that run is not reproduced here. Distance pruning keeps fewer, differently chosen
instruments.

## Inputs in detail

- **Instruments.** Exposure variants with P below `--p-threshold`, clumped with the `mr` preset (see
  [Clumping](clumping.md)). `summary.n_candidates` counts the variants passing the threshold,
  `n_instruments_clumped` those left after clumping (and after `--exclude-mhc`).
- **Harmonisation** follows TwoSampleMR `action = 2`: the outcome is aligned to the exposure effect
  allele; swapped alleles flip the outcome sign; strand flips are accepted; palindromic SNPs are
  resolved by allele frequency and dropped when the minor allele frequency is above 0.42 or a
  frequency is missing. Instruments absent from the outcome are dropped; GeNor does not search for
  LD proxies.
- **Sample size** per variant (`n_exp`, `n_out`) falls back to the trait-level N.

## Outputs in detail

| File | Contents |
|---|---|
| `harmonised.tsv` | The instruments used: `SNP`, `effect_allele`, `other_allele`, `beta_exp`, `se_exp`, `p_exp`, `beta_out`, `se_out`, `p_out`, `n_exp`, `n_out` (outcome aligned to the exposure effect allele). |
| `mr_results.tsv` | One row per estimator: `method`, `b`, `se`, `pval`, `nsnp`, and where defined `Q`, `Q_df`, `Q_pval` (IVW and Egger), `intercept`, `intercept_se`, `intercept_pval`, `I2_GX` (Egger). |
| `single_snp.tsv` | Wald ratio per instrument: `SNP`, `b`, `se`, `pval`, `nsnp`. |
| `leave_one_out.tsv` | IVW refitted without each instrument (3 or more instruments): `SNP_left_out`, `b`, `se`, `pval`, `nsnp`, `Q`, `Q_df`, `Q_pval`. |
| `scatter.png`, `forest.png`, `funnel.png` | Exposure-outcome scatter with the fitted lines, single-SNP forest plot, funnel plot (2 or more instruments). |
| `leave_one_out.png` | Forest plot of the leave-one-out estimates. |
| `strobe_mr.md`, `strobe_mr.json` | The STROBE-MR checklist (below). |
| `manifest.json`, `result.json` | Provenance and the short result. |

Estimators (all outcome effects are aligned to the exposure effect allele; `b` is per unit of the
exposure on the outcome's scale):

| `method` | What it is | Needs |
|---|---|---|
| `Wald ratio` | Outcome effect divided by exposure effect, SE = SE(outcome) / abs(exposure effect). | Exactly 1 instrument. |
| `IVW` | **Main estimate.** Inverse-variance weighted regression through the origin, multiplicative random effects: the SE is inflated by the residual standard error when that exceeds 1. Normal P. | 2 or more. |
| `IVW (fixed effects)` | Same estimate, SE without inflation. Report only next to the main IVW. | 2 or more. |
| `MR-Egger` | Regression with an intercept, instruments oriented to positive exposure effects; the intercept tests directional pleiotropy. t-distribution with k-2 degrees of freedom. | 3 or more. |
| `Weighted median` | Median of the Wald ratios with inverse-variance weights; bootstrap SE. | 3 or more. |
| `Weighted mode`, `Simple mode` | Mode of the smoothed distribution of Wald ratios (bandwidth factor 1), weighted by precision or unweighted; bootstrap SE (MAD); t-distribution with k-1 degrees of freedom. | 3 or more. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `exposure`, `outcome` | Trait names. |
| `n_candidates`, `clump`, `n_instruments_clumped` | Instrument selection (see above). `clump` holds the clumping settings and counts, or `{"mode": "user-supplied instruments"}`. |
| `n_mhc_excluded` | With `--exclude-mhc`: instruments dropped in the MHC. |
| `harmonisation` | `matched_on` (`variant_id` or `chrpos`), `n_a` (instruments), `n_b` (outcome variants), `n_shared`, `aligned`, `swapped`, `strand_flipped`, `palindromic`, `palindromic_dropped`, `allele_mismatch_dropped`, `n_kept`. |
| `n_missing_in_outcome` | Instruments not found in the outcome. |
| `nsnp` | Instruments in the analysis. |
| `heterogeneity_ivw` | Cochran's Q, `Q_df` (k-1), `Q_pval`. |
| `heterogeneity_egger`, `pleiotropy_egger` | Rucker's Q (k-2 degrees of freedom); Egger `intercept`, `se`, `pval`. |
| `I2_GX` | Bowden's I-squared for the exposure effects (dilution of Egger). |
| `F` | `F_mean`, `F_min`, `n_weak_F_lt_10` for the per-instrument F = (effect/SE) squared. |
| `steiger` | `r2_exposure`, `r2_outcome` (variance explained, from effect, SE and N), `correct_causal_direction`, `steiger_pval` (can print as 0 when it underflows). |
| `estimates` | `method`, `nsnp`, `b`, `se`, `pval` of every estimator. |
| `main_or`, `main_or_95ci` | Binary outcome only: `exp(b)` of the IVW (or Wald ratio) estimate and `exp(b +/- 1.96 SE)`. |
| `direction_consistent_across_methods` | Whether IVW, Egger, weighted median and weighted mode have the same sign (only with 3 or more estimates). |
| `sample_overlap` | Your `--overlap` statement, or `not stated`. |
| `strobe_mr` | Counts of checklist items that are `filled`, `partial`, `human`. |

## How to read the result

- **Scale.** `b` is the change in the outcome per unit of the exposure's GWAS scale (often per SD).
  For a **binary outcome**, `b` is a log odds ratio and `main_or` the odds ratio per unit of the
  exposure. For a **binary exposure**, `b` is per unit increase in the log-odds of liability to the
  exposure, not the effect of having the condition (warning `binary_exposure`); multiply by ln 2 =
  0.693 for the effect per doubling of the odds.
- **Main answer.** The IVW row. Then compare MR-Egger, weighted median and weighted mode: agreement
  in direction and rough size across estimators that rest on different assumptions is the strongest
  evidence MR gives; disagreement is a finding to report.
- **Heterogeneity** (Cochran's Q, P below 0.05): the instruments disagree more than chance. Common
  with many instruments, which is why the main IVW uses random effects. Look at outliers in the
  scatter and leave-one-out plots.
- **Egger intercept** (P below 0.05): directional pleiotropy; IVW may be biased, give weight to
  Egger, median and mode. Egger is interpretable only when `I2_GX` is high (above 0.9).
- **F statistics.** An instrument with F below 10 is weak. `weak_instruments` counts them.
- **Steiger.** `correct_causal_direction: false` means the instruments explain more variance in the
  outcome than in the exposure: reverse causation or invalid instruments. For binary traits this is
  an observed-scale approximation.
- **Leave-one-out.** One instrument that moves the estimate across the null is a finding in
  itself.

## STROBE-MR

`strobe_mr.md` covers the 20 items of the STROBE-MR statement (Skrivankova et al. 2021). GeNor fills
what it knows from the run, partly fills others, and marks the rest for the authors. Never write
the human items yourself without the researchers' input.

| Status | Items |
|---|---|
| filled | 6 statistical methods, 7 assessment of assumptions, 8 sensitivity analyses, 10 descriptive data, 11 main results, 12 assumptions assessment (numbers), 13 sensitivity results |
| partial (authors complete) | 1 title (suggestion given), 4 design and data sources, 5 assumptions, 9 software and pre-registration, 15 limitations (machine-detected issues listed), 17 generalisability, 19 data sharing |
| human (authors write) | 2 background, 3 objectives, 14 key results, 16 interpretation, 18 funding, 20 conflicts of interest |

## What to be aware of

**Decisions left to you.**

- Exposure and outcome definitions, units, and whether a reverse (bidirectional) analysis is wanted,
  which is a separate run with the roles swapped.
- Sample overlap (`--overlap`). With overlapping samples, weak-instrument bias points towards the
  observational association; without overlap, towards the null.
- Relaxing `--p-threshold` (for example to 5e-6) when there are few or no instruments: it adds weak
  instruments.
- Using `--clump-mode distance` when no panel exists: instruments may be correlated and SEs too
  small.
- Downloading the LD panel, excluding the MHC, and using your own `--instruments`.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `mr_ancestry_mismatch` | serious | Exposure and outcome ancestries differ; effects may not transport. |
| `distance_clumping` | serious | Instruments chosen without LD. Label the result approximate. |
| `instruments_missing_in_outcome` | warning | Instruments absent from the outcome were dropped (no LD proxies). |
| `mr_few_instruments` | serious | Fewer than 3 instruments: no Egger, median or mode estimates. |
| `weak_instruments` | warning | Some instruments have F below 10. |
| `mr_heterogeneity` | warning | Cochran's Q P below 0.05: possible pleiotropy. |
| `mr_directional_pleiotropy` | serious | Egger intercept P below 0.05: IVW may be biased. |
| `egger_low_i2gx` | info | `I2_GX` below 0.9: Egger is diluted towards the null. |
| `steiger_reverse` | serious | Instruments explain more variance in the outcome than in the exposure. |
| `steiger_binary_approx` | info | Steiger uses observed-scale r-squared for binary traits; TwoSampleMR derives a liability-scale value from prevalence. |
| `binary_exposure` | info | Estimate per unit log-odds of liability to the exposure. |
| `palindromic_dropped_no_freq` | warning | Palindromic SNPs dropped because frequencies are missing. |
| `allele_mismatch` | serious | More than 5% of shared variants have incompatible alleles: build or ID mismatch. |
| `chromosome_not_in_panel` | info | PLINK clumping skipped candidates on chromosomes without panel files. |

**Errors:** `mr_needs_beta_se`, `mr_no_instruments` (no exposure variant below the threshold: ask
before relaxing it), `refdata_missing`, `backend_missing`, `build_mismatch`, `ancestry_mismatch`,
`no_ld_panel_for_ancestry`, `clump_needs_rsid`, `cannot_match_variants`, `backend_failed`,
`needs_user_decision` (exit code 3: unknown or multi ancestry or build).

**Not in GeNor:** MR-PRESSO, multivariable MR, LD proxies, Steiger filtering of instruments (only
the directionality test), MR-RAPS, CAUSE, radial MR, SMR/HEIDI with QTL data (on hold). Do not claim these were done.

**Common mistakes.** Treating the estimate as the effect of an intervention; reading a null result
from weak instruments or a small outcome GWAS as evidence of no effect; reading a non-significant
Egger intercept as proof of no pleiotropy (it has little power); ignoring the `overlap` question.

## Validation

Against TwoSampleMR 0.7.14 on a fixture of 141 harmonised instruments (`tests/test_golden.py`):
IVW, IVW fixed effects, MR-Egger (slope, intercept, SEs, P, Q), Wald ratio and leave-one-out agree
to a relative tolerance of 1e-8; the weighted median point estimate to 1e-10 and the weighted and
simple mode point estimates to 1e-6 (the mode uses a port of R's `density()`); bootstrap SEs agree
within Monte Carlo error. Steiger directionality, F statistics and `I2_GX` have no golden
comparison. On the simulated data the LD-clumped IVW estimate is within 3 SE of the truth
(`tests/test_pipeline.py`). See [Validation](../validation.md).

## References

- Burgess S, Butterworth A, Thompson SG. Mendelian randomization analysis with multiple genetic
  variants using summarized data. Genet Epidemiol 2013;37:658-665.
  doi:[10.1002/gepi.21758](https://doi.org/10.1002/gepi.21758)
- Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect
  estimation and bias detection through Egger regression. Int J Epidemiol 2015;44:512-525.
  doi:[10.1093/ije/dyv080](https://doi.org/10.1093/ije/dyv080)
- Bowden J, et al. Consistent estimation in Mendelian randomization with some invalid instruments
  using a weighted median estimator. Genet Epidemiol 2016;40:304-314.
  doi:[10.1002/gepi.21965](https://doi.org/10.1002/gepi.21965)
- Hartwig FP, Davey Smith G, Bowden J. Robust inference in summary data Mendelian randomization via
  the zero modal pleiotropy assumption. Int J Epidemiol 2017;46:1985-1998.
  doi:[10.1093/ije/dyx102](https://doi.org/10.1093/ije/dyx102)
- Hemani G, Tilling K, Davey Smith G. Orienting the causal relationship between imprecisely measured
  traits using GWAS summary data. PLoS Genet 2017;13:e1007081.
  doi:[10.1371/journal.pgen.1007081](https://doi.org/10.1371/journal.pgen.1007081)
- Hemani G, et al. The MR-Base platform supports systematic causal inference across the human
  phenome. eLife 2018;7:e34408. doi:[10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)
- Skrivankova VW, et al. Strengthening the Reporting of Observational Studies in Epidemiology Using
  Mendelian Randomization: the STROBE-MR statement. JAMA 2021;326:1614-1621.
  doi:[10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)
- For clumping: PLINK 2 and the 1000 Genomes panel (see [Clumping](clumping.md)).

See also: [CLI reference](../cli.md), [MCP tools](../mcp.md).
