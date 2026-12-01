# Fine-mapping with SuSiE-RSS

## What it answers

`genor finemap susie` takes one region of a GWAS and asks which variants carry its signals,
allowing **several causal variants**. It is a native port of SuSiE-RSS (`susieR::susie_rss`,
susieR 0.14.2): it needs the z-scores of the region, the sample size, and the correlation (LD)
between the variants, which GeNor computes with PLINK 2 from the 1000 Genomes panel of the GWAS
ancestry. It reports, for each variant, the posterior inclusion probability (**PIP**) and, for each
signal it finds, a 95% **credible set** with its purity (how strongly the variants in it are in LD
with each other).

`genor coloc susie` uses the same fits for two traits and asks, for every pair of credible sets,
whether the two signals share a causal variant (coloc-SuSiE, see [Colocalisation](colocalisation.md)).

Use [ABF fine-mapping](fine-mapping.md) when a locus has one signal, when there is no panel for the
GWAS ancestry, or as a first look; use SuSiE when clumping shows more than one index variant in the
window or before coloc-SuSiE.

## Requirements

| Item | What it must contain |
|---|---|
| Input trait | A trait from [`genor sumstats load`](sumstats.md) with `z` (or `beta` and `standard_error`) for every variant, effect and other allele, rsIDs, and N (an `n` column or `--n` at load). |
| Build, ancestry | GRCh37 (the panels' build; lift over first) and a recorded ancestry. GeNor stops and asks when either is unknown, and refuses a panel of another ancestry. |
| Reference data, tools | PLINK 2 and the 1000 Genomes panel of the GWAS ancestry: `genor setup clump-eur` (or `clump-eas`, `clump-afr`, `clump-amr`, `clump-sas`). The same components serve clumping. No other download. |

## How to run it

```bash
genor finemap susie TRAIT_DIR (--lead VARIANT_ID | --region CHR:START-END) [options]
genor coloc susie TRAIT1_DIR TRAIT2_DIR (--lead VARIANT_ID | --region CHR:START-END) [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--lead`, `--region`, `--window-kb` | none, none, 500 | As for [ABF fine-mapping](fine-mapping.md). |
| `--L` | 10 | Maximum number of signals. Effects the data do not support get prior variance 0 and drop out. |
| `--coverage` | 0.95 | Credible set coverage. |
| `--min-abs-corr` | 0.5 | Minimum purity (smallest absolute r between members) for a credible set to be reported. |
| `--panel` | from the trait's ancestry | LD panel name (`genor refdata list`). |
| `--p1`, `--p2`, `--p12` (coloc only) | 1e-4, 1e-4, 5e-6 | coloc.susie priors. Note `genor coloc abf` uses p12 = 1e-5. |
| `--out`, `-o` | `genor_runs/susie_<trait>_<lead or region>` | Run directory. |

MCP: `run_analysis("finemap.susie", {"trait": "runs/bmi", "lead": "rs796513", "L": 10, "out": "runs/susie"})`
and `run_analysis("coloc.susie", {"trait1": "runs/a", "trait2": "runs/b", "region": "12:50000000-50400000", "out": "runs/cs"})`.

### What happens

1. The region is cut from the trait; z = beta / SE if no z column.
2. N: the median per-variant N in the region, else the trait's N (the summary states which).
3. LD: PLINK 2 `--r-unphased square ref-based bin` on the region's rsIDs in the panel. Each trait
   z-score is aligned to the panel's A1 allele (swaps flip the sign, strand complements are
   resolved, palindromic A/T and C/G variants are kept only when allele frequencies settle the
   strand, mismatched alleles are dropped).
4. Diagnostics on the aligned z and R: `lambda` (`estimate_s_rss`) and the kriging test
   (`kriging_rss`), written before the fit so they survive a failed fit.
5. SuSiE-RSS with the susieR defaults (below), credible sets, PIPs, locus plot.

### Worked examples

On data where the truth is known: z-scores simulated as z ~ N(R lambda, R) from the real 1000 Genomes
EUR LD of chr12:50.0-50.4 Mb (759 variants), with two causal variants (rs12314502, z = 6.5;
rs12423335, z = -4.9; r between them 0.04), N = 100,000, and half of the variants written on the
other allele:

```json
{"command": "finemap.susie",
 "summary": {"panel": "g1000-eur", "panel_samples": 489, "n_variants_region": 759, "n_matched": 756,
             "flipped_to_panel_allele": 382, "palindromic_dropped": 3, "lambda": 6.5e-09, "n_flagged": 0,
             "converged": true, "niter": 3, "n_credible_sets": 2,
             "credible_sets": [{"cs": "L2", "size": 2, "min_abs_corr": 0.98, "lead_variant": "rs7136233", "lead_pip": 0.64},
                               {"cs": "L1", "size": 10, "min_abs_corr": 0.83, "lead_variant": "rs12314502", "lead_pip": 0.80}]},
 "warnings": [{"code": "small_ld_panel", "severity": "warning"}, {"code": "out_of_sample_ld", "severity": "info"}]}
```

Both causal variants are in a credible set (rs12423335 is the second member of L2, r = 0.98 with
its lead), the aligned z-scores equal the simulated ones exactly, and susieR 0.14.2 on the same z
and R gives the same sets with PIPs within 2e-9.

On the bundled example (`genor example`), `genor finemap susie runs/bmi --lead rs796513` returns
`lambda` = 1.0, `converged` false and the warnings `ld_mismatch_suspected` and
`susie_not_converged`. That is the right answer: the example GWAS is simulated from LD-score
structure, not from genotypes, so its z-scores in a region are not correlated the way the panel LD
says they should be. It also has only 48 HapMap3 variants in this 1 Mb window. Use the example to
see the outputs, not to judge the method.

## Outputs in detail

| File | Contents |
|---|---|
| `susie_variants.tsv` | `variant_id`, `chromosome`, `base_pair_location`, `effect_allele` and `other_allele` as aligned (panel A1 and A2), `p_value`, `z` (aligned), `pip`, `cs` (credible set names, empty if none). |
| `credible_sets.tsv` | `cs` (`L<k>`: the SuSiE effect), `size`, `coverage` (summed probability), `min_abs_corr`, `mean_abs_corr`, `median_abs_corr` (purity), `lead_variant`, `lead_position`, `lead_pip`, `prior_variance`, `variants`. |
| `diagnostics.tsv` | `z`, `z_adjusted` (PVE-adjusted, as SuSiE uses it), `expected_z` and its variance given all other variants, `z_std_diff`, `logLR` (allele-flip likelihood ratio), `flagged`. |
| `susie_locus.png` | -log10 P and PIP by position, coloured by credible set. |
| `work/` | PLINK 2 log, variant list, the LD matrix (`ld.unphased.vcor1.bin`). |
| coloc: `coloc_susie.tsv` | One row per pair of credible sets: `cs1`, `cs2`, `hit1`, `hit1_pip`, `hit2`, `hit2_pip`, `nsnps`, `PP.H0` to `PP.H4`; plus `trait1_*` and `trait2_*` versions of the files above. |

Summary keys: `region`, `panel`, `panel_population`, `panel_samples`, `n_variants_region`,
`n_matched`, `fraction_matched`, allele counts, `n_used`, `n_source`, `L`, `coverage`,
`min_abs_corr`, `converged`, `niter`, `elbo`, `n_credible_sets`, `credible_sets`, `lambda`,
`n_flagged`, `flagged_variants`. coloc adds `priors`, `prior_note`, `pairs`, `interpretation` and a
fit summary per trait.

## How to read the result

1. **Warnings first.** `ld_mismatch_suspected`, `susie_not_converged`, `lead_not_in_panel`,
   `n_varies` and `low_panel_overlap` weaken or void the credible sets.
2. **Diagnostics.** `lambda` near 0 means z and LD agree. Values up to about 0.15 arise from panel
   noise alone (see below); GeNor warns above 0.2. A flagged variant with large |z| is usually an
   allele flip in the GWAS file.
3. **Credible sets.** Each is one signal. Small and pure (min abs r near 1): well resolved. Tens of
   variants: one signal in a long LD block. A set's PIPs add up to about its coverage.
4. **PIP** is the probability that a variant is causal for at least one signal, under the model,
   the prior, the panel LD, and the assumption that the causal variant is in the file.

## What to be aware of

**Decisions left to you.** Which loci; L and coverage if not the defaults; whether to remove
variants flagged by the diagnostics (GeNor never drops them silently); whether to trust credible
sets from a meta-analysed GWAS (`n_varies`); whether the N recorded is the true N.

**Out-of-sample LD.** The 1000 Genomes panels have a few hundred people per population (EUR: 489
after QC). r is estimated with error of about 1/sqrt(489) = 0.045 per pair, and the panel is not
the GWAS sample. Zou et al. (2022) show that this makes SuSiE-RSS credible sets less reliable than
with in-sample LD, especially for strong signals and large N: spurious secondary sets and
miscalibrated PIPs. GeNor fixes the residual variance (the susie_rss default, recommended with
out-of-sample LD), reports the panel size, and runs the diagnostics every time.

**Lambda threshold.** The susieR diagnostic vignette gives no numeric cut-off (its in-sample example
gives 6e-9; its reference-panel example with one flipped allele gives 0.005). GeNor's check: z
simulated from one half of 1000 Genomes EUR and fitted with LD from the other half (about 245
samples each, 759 variants, ten replicates) gave lambda 0.02-0.16 and 0-2 flagged variants with
no error at all. GeNor therefore warns (serious) above 0.2 and reports flags at lower severity.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `out_of_sample_ld` | info | Always: LD is from a reference panel. |
| `small_ld_panel` | warning (panel < 1,000) | States the panel size. |
| `low_panel_overlap` | warning | 50-90% of the region's variants matched the panel with compatible alleles. |
| `lead_not_in_panel` | serious | The region's most significant variant is missing from the panel or has mismatched alleles. |
| `ld_mismatch_suspected` | serious (lambda > 0.2) or warning (flags only) | z and LD disagree; inspect `diagnostics.tsv`. |
| `susie_not_converged` | serious | No convergence in 100 iterations; usually LD mismatch. |
| `susie_no_credible_set` | warning | No pure credible set. |
| `n_varies` | serious | Per-variant N more than 20% from the median: likely a meta-analysis. |

**Errors:** `n_required`, `susie_inputs`, `susie_bad_input` (non-finite values in the statistics or the LD matrix), `ld_failed` (PLINK 2 returned missing LD values; the hint is the log path), `ld_needs_rsid`, `panel_overlap_too_low` (under 50%
matched), `region_too_large` (over 10,000 variants), `chromosome_not_in_panel`,
`susie_prior_variance_unreasonable` (susieR's check: a prior variance above 100 x max z^2),
`ancestry_mismatch`, `build_mismatch`, `no_ld_panel_for_ancestry`, `needs_user_decision`,
`refdata_missing` and `backend_missing` (hint: `genor setup clump-<ancestry>`), plus the region
errors of [ABF fine-mapping](fine-mapping.md). coloc also: `coloc_too_few`.

**Differences from susieR** (none affects the defaults' results beyond the tolerances below):
purity of a set with more than 100 variants uses all its variants (susieR samples 100 at random);
the kriging mixture weights are fitted by an SQP of the same form as mixsqp; each set's coverage
is its own summed probability (susieR 0.14.2 can misalign coverages when it drops an impure set);
`estimate_residual_variance` and `refine` are not offered. As in coloc's `runsusie`, coloc-SuSiE
refits a trait that did not converge in 100 iterations with 10,000; `genor finemap susie` keeps
susieR's 100 and reports `susie_not_converged`.

## Validation

Against susieR 0.14.2 and coloc 5.2.3 on a simulated 300-variant region with three causal
variants (`tests/test_susie_golden.py`, fixtures from `scripts/golden/make_susie_golden.R`): with
the EM prior every quantity agrees to 1e-12; with the default optimiser PIPs, alpha, mu and mu2 to
1e-8, V to 1e-6 relative; credible sets, purity and flagged variants are identical; lambda to 1e-7
relative; coloc-SuSiE posteriors to 1e-8. The LD sign convention is proven on the panel
(`tests/test_susie_ld.py`, slow). Details in [Validation](../validation.md).

## References

- Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in
  regression, with application to genetic fine mapping. J R Stat Soc Series B Stat Methodol
  2020;82:1273-1300. doi:[10.1111/rssb.12388](https://doi.org/10.1111/rssb.12388)
- Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "Sum of Single
  Effects" model. PLoS Genet 2022;18:e1010299.
  doi:[10.1371/journal.pgen.1010299](https://doi.org/10.1371/journal.pgen.1010299)
- Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal
  variants. PLoS Genet 2021;17:e1009440.
  doi:[10.1371/journal.pgen.1009440](https://doi.org/10.1371/journal.pgen.1009440)
- PLINK 2 and the 1000 Genomes Project (cited in every run's manifest).

See also: [Fine-mapping (ABF)](fine-mapping.md), [Colocalisation](colocalisation.md),
[Clumping](clumping.md), [CLI reference](../cli.md).
