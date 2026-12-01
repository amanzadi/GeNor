# Meta-analysis

## What it answers

`genor meta run` combines GWAS of the **same trait** from independent studies, variant by variant,
into one larger GWAS, and reports how much the studies disagree at each variant. The result is
itself a loaded trait that you can clump, run through LDSC or use in later steps.

It is not for combining different traits (see [LDSC](ldsc.md) for genetic correlation and
[condFDR / conjFDR](pleiofdr.md) for shared loci), and it does not model ancestry-related
heterogeneity as trans-ancestry methods such as MR-MEGA do.

## Requirements

| Item | What it must contain |
|---|---|
| Input traits | Two or more trait directories from [`genor sumstats load`](sumstats.md), all on the **same genome build**. |
| For `--scheme ivw` | `beta` and `standard_error` in every study. |
| For `--scheme samplesize` | `z` and `n` for every study (a missing N stops the run). |
| Variant matching | rsIDs in every study (more than half of each study's `variant_id` values start with `rs`), otherwise chromosome and position in every study. |
| Reference data, tools | None. |

## How to run it

```bash
genor meta run TRAIT_DIR TRAIT_DIR [TRAIT_DIR ...] [--scheme ivw|samplesize] [--name NAME] [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--scheme` | `ivw` | `ivw`: fixed-effect inverse-variance weighting with heterogeneity statistics and DerSimonian-Laird random effects (METAL `SCHEME STDERR`). `samplesize`: weighted Z with weights sqrt(N) (METAL `SCHEME SAMPLESIZE`). |
| `--name` | `meta` | Trait name of the result. |
| `--out`, `-o` | `genor_runs/meta_<name>` | Run directory to write. |

MCP: `run_analysis("meta", {"traits": ["runs/a", "runs/b"], "scheme": "ivw", "name": "T2D_meta", "out": "runs/meta"})`.

### Worked example

The example data hold only one version of each trait, so this run is a mechanical demonstration: it
loads the BMI file a second time under another name and combines the two copies. The copies are not
independent, so the P values are meaningless; only the file layout and the zero heterogeneity are
informative.

```bash
genor sumstats load ex/bmi_sim.tsv.gz --trait BMI_copy --ancestry EUR --no-plots --out runs/bmi2
genor meta run runs/bmi runs/bmi2 --name BMI_meta --out runs/meta
```

```json
{"status": "ok", "command": "meta", "run_dir": "runs/meta",
 "summary": {"scheme": "ivw", "n_studies": 2, "n_variants": 97836, "n_in_all_studies": 97836,
             "n_genome_wide_sig": 1551,
             "alignment": [{"study": 0, "n": 97836, "flipped": 0, "allele_mismatch_dropped": 0},
                           {"study": 1, "n": 97836, "flipped": 0, "allele_mismatch_dropped": 0}],
             "n_sig_with_high_I2": 0},
 "warnings": [],
 "files": {"sumstats": "runs/meta/sumstats.parquet", "table": "runs/meta/meta_results.tsv.gz"},
 "next_steps": ["genor clump run runs/meta"]}
```

With `--scheme samplesize` the same run adds the warning `meta_no_beta` and writes no `beta`.

## Inputs in detail

- **Alignment.** Every study is aligned to the alleles of the first study that reports the variant.
  Swapped alleles flip the sign of `beta` and `z` and the frequency; strand complements are
  accepted; anything else is dropped and counted. Palindromic SNPs are matched as written, as METAL
  does, so the files must be on the same strand.
- **Overlap of variants.** Variants found in only some studies are kept; `n_studies` says how many
  contributed. A run where no variant is in more than one study stops.
- **Different builds** stop the run (`build_mismatch`); different ancestries only raise a warning.
- GeNor does not re-run QC on the inputs and does not correct for sample overlap or apply genomic
  control per study.

## Outputs in detail

| File | Contents |
|---|---|
| `sumstats.parquet`, `sumstats.json` | The meta-analysed trait, ready to be used as input elsewhere: `variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `p_value`, `z`, `n`, `effect_allele_frequency` (no `beta` or `standard_error` for `samplesize`). |
| `meta_results.tsv.gz` | The full table, below. |
| `manifest.json`, `result.json` | Provenance and the short result. |

Columns of `meta_results.tsv.gz`:

| Column | Scheme | Meaning |
|---|---|---|
| `variant_id` | both | rsID, or `chr:pos` when the studies are keyed by position. |
| `n_studies` | both | Number of studies that report the variant. |
| `effect_allele`, `other_allele` | both | Alleles of the first study reporting the variant. |
| `beta`, `standard_error`, `z`, `p_value` | `ivw` | Fixed-effect estimate: beta = sum(w b) / sum(w) with w = 1/SE squared; SE = 1/sqrt(sum w); two-sided normal P. |
| `het_Q`, `het_df`, `het_p` | `ivw` | Cochran's Q, its degrees of freedom (studies - 1) and P. `het_p` is empty for variants in a single study (0 degrees of freedom). |
| `het_I2` | `ivw` | I-squared = max(0, (Q - df) / Q), between 0 and 1. |
| `tau2` | `ivw` | DerSimonian-Laird between-study variance. |
| `beta_random`, `se_random`, `p_random` | `ivw` | Random-effects estimate with weights 1/(SE squared + tau2). |
| `z`, `p_value` | `samplesize` | Z = sum(sqrt(N) z) / sqrt(sum N). |
| `n` | both | Sum of N over the contributing studies. |
| `effect_allele_frequency` | both | N-weighted mean frequency. |
| `chromosome`, `base_pair_location` | both | From whichever study had them. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `scheme`, `n_studies`, `n_variants` | As run; variants in the result. |
| `n_in_all_studies` | Variants reported by every study. |
| `n_genome_wide_sig` | Variants with P < 5e-8 (fixed-effect P for `ivw`). |
| `alignment` | Per study: rows (`n`), `flipped` (sign flipped), `allele_mismatch_dropped`. |
| `n_sig_with_high_I2` | `ivw` only: genome-wide significant variants with I-squared above 0.5. |

The result trait has `ancestry` `multi` when the studies differ, `trait_type` `binary` only if all
studies are binary, and `n` equal to the largest per-variant total N. Case and control counts are
not carried over (`meta_binary_counts`, info).

## How to read the result

- **Discovery.** The fixed-effect P is the standard GWAS test. Report it together with `het_I2` and
  the random-effects estimate for each hit.
- **I-squared.** Roughly 25% low, 50% moderate, 75% high (Higgins et al.), but it is unstable with
  two or three studies and Q has little power there. A non-significant Q does not show that the
  effects are the same.
- **A hit with high I-squared** and a much weaker `p_random` is driven by a subset of studies.
- **Scale.** `beta` is on the scale of the input studies (all must use the same one: log-odds with
  log-odds, SD units with SD units). With different scales use `samplesize`, which gives no usable
  beta.
- DerSimonian-Laird with few studies understates the uncertainty; do not over-read `p_random`.

## What to be aware of

**Decisions left to you.**

- Whether the studies are independent. Overlapping participants make fixed-effect SEs too small.
- Whether the phenotype definitions and effect scales match; if not, prefer `samplesize`.
- Whether to meta-analyse across ancestries at all.
- Whether to report loci with `n_studies` = 1.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `cross_ancestry_meta` | warning | The studies span more than one ancestry. A single fixed effect assumes one true effect; inspect I-squared and the random-effects result. |
| `meta_allele_mismatch` | warning | Rows with alleles incompatible with the first study were dropped. Many rows point to a build or ID mismatch. |
| `heterogeneous_hits` | warning | Genome-wide significant variants with I-squared above 50%. |
| `meta_no_beta` | warning | The `samplesize` result has Z and P only. It can be clumped or used for LDSC, but not for MR or colocalisation. |
| `meta_binary_counts` | info | Case and control counts are not carried into the result; give them when reloading for liability-scale h2. |

**Errors:** `meta_too_few` (fewer than two traits), `build_mismatch`, `meta_no_overlap` (no variant in
more than one study), `meta_needs_position` (rsID and position keys cannot be mixed),
`n_missing` (`samplesize` and a study without N), `bad_param` (unknown scheme),
`not_a_trait_dir`.

**Common mistakes.** A study with a mis-mapped effect allele flips its signs without any error:
check `columns_detected` of every study. Summed N is not the effective sample size when the case
fractions of the studies differ. Not in GeNor: overlap correction, per-study genomic control,
trans-ancestry meta-regression.

## Validation

The fixed-effect and random-effects estimates, Q, I-squared and tau-squared agree with R `meta`
(9.0.0, `metagen`, DerSimonian-Laird) to a relative tolerance of 1e-8 on a fixture of 3 studies and
60 variants (`tests/test_golden.py`; generator `scripts/golden/make_golden.R`). There is no golden
comparison for the `samplesize` scheme and no comparison with METAL itself. See
[Validation](../validation.md).

## References

- Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of genomewide association
  scans. Bioinformatics 2010;26:2190-2191.
  doi:[10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340)
  (GeNor reimplements the IVW and sample-size schemes natively).
- DerSimonian R, Laird N. Meta-analysis in clinical trials. Control Clin Trials 1986;7:177-188.
  doi:[10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2)
- Higgins JPT, Thompson SG. Quantifying heterogeneity in a meta-analysis. Stat Med
  2002;21:1539-1558. doi:[10.1002/sim.1186](https://doi.org/10.1002/sim.1186)

See also: [CLI reference](../cli.md), [MCP tools](../mcp.md).
