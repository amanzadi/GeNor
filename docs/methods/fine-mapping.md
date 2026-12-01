# Fine-mapping (ABF)

## What it answers

`genor finemap abf` takes one region of a GWAS and asks which variants are likely to carry the
signal. For each variant it computes Wakefield's approximate Bayes factor and a posterior
probability, and it reports the smallest set of variants whose probabilities add up to 95% (the
**credible set**). A small set means the signal is well resolved; a large set means the data cannot
tell the variants in LD apart.

The method assumes **exactly one causal variant, or none, in the region**. It needs no LD panel,
which is both its convenience and its weakness. For regions with several independent signals it
gives a misleading answer: use [SuSiE-RSS](susie.md) (`genor finemap susie`) there. FINEMAP and
conditional analysis (COJO) are not in GeNor.

## Requirements

| Item | What it must contain |
|---|---|
| Input trait | A trait from [`genor sumstats load`](sumstats.md), preferably with `beta` and `standard_error` for every variant in the region, plus `effect_allele_frequency` and `n` for a quantitative trait. |
| Fallback | Without beta and SE for all variants: `p_value`, `effect_allele_frequency` and `n`; for a case-control trait also the case fraction (load with `--n-cases` and `--n-controls`). |
| Region | In the trait's own genome build. |
| Reference data, tools | None. |

## How to run it

```bash
genor finemap abf TRAIT_DIR (--lead VARIANT_ID | --region CHR:START-END) [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--lead` | none | Lead variant ID (as in the trait's `variant_id`); the region is the lead position +/- `--window-kb`. |
| `--region` | none | Explicit region `chr:start-end`; a `chr` prefix and thousands separators are accepted. Used instead of `--lead` if both are given. |
| `--window-kb` | 500 | Half-width around `--lead`, in kb. |
| `--p1` | 1e-4 | Prior probability that a given variant is causal. |
| `--level` | 0.95 | Credible set coverage. |
| `--out`, `-o` | `genor_runs/finemap_<trait dir>_<lead or region>` | Run directory to write. |

MCP: `run_analysis("finemap.abf", {"trait": "runs/bmi", "lead": "rs796513", "window_kb": 500, "p1": 1e-4, "level": 0.95, "out": "runs/fm"})`.

Typical use: run [clumping](clumping.md) first, choose the loci with the user (do not fine-map every
locus silently), and check that no second index variant lies in the window.

### Worked example

```bash
genor finemap abf runs/bmi --lead rs796513 --out runs/finemap
genor finemap abf runs/mdd --lead rs796513 --out runs/finemap_mdd
```

First run, abridged from real output (the lead variant of `BMI_sim`):

```json
{"command": "finemap.abf",
 "summary": {"region": "12:69565626-70565626", "n_variants": 48, "pp_null": 3.1e-109,
             "credible_set_level": 0.95, "credible_set_size": 1, "credible_set": ["rs796513"],
             "top_variant": "rs796513", "top_pp": 1.0,
             "type": "quant", "sdY_estimated": 1.0000059, "sd_prior": 0.15000088},
 "warnings": [{"code": "single_causal_assumption", "severity": "info"}]}
```

`finemap.tsv` starts with `rs796513  12  70065626  1.698e-116  259.06  1.0`. In `MDD_sim` the same
locus has no signal: `pp_null` is 0.998, `top_pp` 0.0013, and the run adds the warning
`finemap_no_signal`. The example data contain only about 98,000 HapMap3 SNPs (48 variants in this
1 Mb region), so a credible set of one variant here partly reflects sparse coverage. In real data
the causal variant may be absent from the file.

## Inputs in detail

- **Beta and SE route (preferred).** The log Bayes factor of each variant is
  `0.5 * (log(1 - r) + r * z^2)` with `z = beta / SE`, `r = W / (W + SE^2)` and `W` the squared
  prior standard deviation of the effect: `(0.15 * sdY)^2` for a quantitative trait and `0.2^2`
  for a case-control trait (log odds ratio). `sdY` is estimated from SE, allele frequency and N as
  in coloc (`sdY.est`) when all three are present; otherwise it is set to 1 and GeNor warns
  (`sdy_assumed`).
- **P-value route.** Used when any beta is missing. Variance is derived from MAF and N (and the case
  fraction); a quantitative trait is assumed to be standardised (`sdy_assumed`).
- The null prior is `1 - n_variants * p1`. If `n_variants * p1` reaches 1, the run stops with
  `bad_param`; use a smaller region or a smaller `--p1`.

## Outputs in detail

| File | Contents |
|---|---|
| `finemap.tsv` | One row per variant in the region, sorted by `PP`: `variant_id`, `chromosome`, `base_pair_location`, `p_value`, `lABF` (log approximate Bayes factor), `PP` (posterior probability that this variant is the causal one, including the possibility of no causal variant). |
| `manifest.json`, `result.json` | Provenance and the short result. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `region`, `n_variants` | What was fine-mapped. Few variants give coarse results. |
| `pp_null` | Posterior probability that no variant in the region is causal. **Read this first.** |
| `credible_set_level`, `credible_set_size`, `credible_set` | The smallest set of variants reaching the level (at most 50 are listed; the full ranking is in `finemap.tsv`). The set is computed after renormalising the posteriors without the null, that is, conditional on one causal variant being present. |
| `top_variant`, `top_pp` | Highest-ranked variant and its `PP`. |
| `type`, `sd_prior`, `sdY_estimated` | The prior actually used (`quant` or `cc`; `sd_prior` and `sdY_estimated` only on the beta and SE route, and `sdY_estimated` only for estimated quantitative traits). |

## How to read the result

- **`pp_null` first.** Near 0: there is a signal and the credible set is meaningful. Above 0.5
  (`finemap_no_signal`): report "no credible signal", not the set; the set describes a signal that is
  probably not there.
- A credible set of 1-5 variants with `top_pp` above 0.5 is well resolved. Tens of variants with
  flat probabilities mean a long LD block that fine-mapping did not resolve.
- A top posterior near 1 often reflects a very strong signal; it still assumes the causal variant is
  in the file.
- The posterior is not a p-value, and posteriors from different loci are not effect sizes.
- A sensitivity check: rerun with a narrower window (for example 250 kb) and with `--p1 1e-5`. A set
  that changes a lot is fragile.
- A credible set is not a functional annotation. Pair it with variant consequences and QTL evidence
  (see [lookups](lookups.md)) before naming a mechanism.

## What to be aware of

**Decisions left to you.**

- Which loci to fine-map. Genome-wide significant loci are the useful ones; a sub-threshold locus
  mostly returns `finemap_no_signal`.
- Whether the trait is standardised, when `sdy_assumed` appears or the beta scale is unclear.
- What to do with multi-signal loci: narrow the window around each index variant (approximate), or
  fine-map with [SuSiE-RSS](susie.md).
- Whether an imputation-sparse file (for example HapMap3 only) is good enough: the causal variant
  may simply be absent.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `single_causal_assumption` | info | Always raised. Confirm there is a single signal and say so in the write-up. |
| `finemap_no_signal` | warning | `pp_null` above 0.5. Do not interpret the credible set. |
| `sdy_assumed` | warning | sdY could not be estimated (no frequency or N) or the P-value route was used: the prior assumes a standardised trait. |

**Errors:** `bad_param` (neither `--region` nor `--lead`, or `n_variants * p1` of 1 or more),
`bad_region` (not `chr:start-end`), `not_found` (the lead variant is not in the trait: use its
`variant_id` exactly), `region_empty` (fewer than 2 variants: wrong chromosome naming, build or
window), `coloc_inputs` (neither beta and SE nor MAF and N, or case-control without a case
fraction), `not_a_trait_dir`.

**Common mistakes.** Treating the top variant as proven causal; fine-mapping a region with two
independent signals; comparing credible sets across ancestries (LD differs); fine-mapping on the
wrong genome build.

## Validation

The posterior probabilities of the ranked variants and the null posterior agree with `coloc::finemap.abf`
(coloc 5.2.3) to a relative tolerance of 1e-6 on a 300-SNP simulated region, with sdY set to 1
(`tests/test_golden.py`). The estimated-sdY path is tested for coloc, not separately for fine-mapping. See [Validation](../validation.md).

## References

- Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. Genet
  Epidemiol 2009;33:79-86. doi:[10.1002/gepi.20359](https://doi.org/10.1002/gepi.20359)
- Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association
  studies using summary statistics. PLoS Genet 2014;10:e1004383.
  doi:[10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383)

See also: [SuSiE-RSS](susie.md), [Colocalisation](colocalisation.md), [CLI reference](../cli.md).
