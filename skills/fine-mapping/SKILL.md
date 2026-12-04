---
name: fine-mapping
description: Statistical fine-mapping of a GWAS locus, either with Wakefield approximate Bayes factors (genor finemap abf, one causal variant, no LD needed) or with SuSiE-RSS (genor finemap susie, several causal variants, LD from the 1000 Genomes panel), to get per-variant posterior inclusion probabilities and 95% credible sets. Use when the user asks which variant in a locus is likely causal, wants credible sets, PIPs or posterior probabilities, or mentions fine-mapping, SuSiE, FINEMAP, COJO, conditional analysis, independent signals or mtCOJO.
---
# Fine-mapping (ABF and SuSiE-RSS)

GeNor fine-maps one region at a time with one of two native methods:

| | `genor finemap abf` | `genor finemap susie` |
|---|---|---|
| Model | Wakefield ABF, port of `coloc::finemap.abf` | SuSiE-RSS, port of `susieR::susie_rss` 0.14.2 |
| Causal variants | exactly one (or none) | up to `L` (default 10) |
| LD | none | signed r from the 1000 Genomes panel of the trait's ancestry (PLINK 2) |
| Needs | beta/SE (or P + MAF + N) | z (or beta/SE), N, rsIDs, build GRCh37, `genor setup clump-<ancestry>` |
| Output | PPs, one credible set | PIPs, one credible set per signal with purity, LD diagnostics |

Not in GeNor yet: FINEMAP, PolyFun, functional priors, in-sample LD from user genotypes (summary
statistics only). Conditional and joint analysis is `genor cojo run` (GCTA-COJO), and effects
adjusted for a covariate trait are `genor cojo mt` (mtCOJO); both drive GCTA, installed with
`genor setup cojo --yes`.

## When to use which

- **ABF** when the locus has one clear signal, when no LD panel matches the GWAS ancestry, or as
  a quick first look. It needs no reference data.
- **SuSiE** when clumping shows more than one index variant in the window, when ABF's credible set
  is large and you suspect two signals, or before coloc-SuSiE. It needs a panel that matches the
  GWAS ancestry; with out-of-sample LD (always the case in GeNor) check the diagnostics first.
- Both are reasonable on the same locus: agreement on the top variant is reassuring; disagreement
  usually means more than one signal (SuSiE is then the better model) or LD mismatch (neither is
  reliable).

## Inputs and prerequisites

- A loaded trait directory from `genor sumstats load` (see `sumstats-qc`).
- ABF: `beta` and `standard_error` (best), or `p_value` + `effect_allele_frequency` + `n`; case
  fraction for case-control traits.
- SuSiE: `z` or `beta`/`standard_error` for every variant, `n` (per-variant or the trait's N),
  rsIDs, effect and other allele, build GRCh37 (the panels are GRCh37; lift over first), and the
  recorded ancestry. Installed with `genor setup clump-eur` (or `clump-eas`, `clump-afr`,
  `clump-amr`, `clump-sas`): PLINK 2 plus the panel. No other download.
- The region in the trait's own genome build.

## Steps

1. Get candidate loci (needs PLINK 2 and an LD panel for `--mode plink`):
   ```bash
   genor clump run runs/bmi --preset loci --out runs/clump_bmi --json
   ```
2. **Ask the user** which loci to fine-map (see Decision points).
3. Count index variants from step 1 inside the planned window. More than one: prefer SuSiE (or ask
   the user). See [references/multiple-signals.md](references/multiple-signals.md).
4. ABF:
   ```bash
   genor finemap abf runs/bmi --lead rs796513 --window-kb 500 --out runs/fm_bmi_rs796513 --json
   ```
   MCP: `run_analysis(method="finemap.abf", params={"trait": "runs/bmi", "lead": "rs796513",
   "window_kb": 500, "out": "runs/fm_bmi_rs796513"})`.
5. SuSiE:
   ```bash
   genor finemap susie runs/bmi --lead rs796513 --window-kb 500 --out runs/susie_bmi_rs796513 --json
   genor finemap susie runs/bmi --region 12:69565626-70565626 --L 10 --coverage 0.95 --out runs/susie_chr12 --json
   ```
   MCP: `run_analysis(method="finemap.susie", params={"trait": "runs/bmi", "lead": "rs796513",
   "window_kb": 500, "L": 10, "coverage": 0.95, "min_abs_corr": 0.5, "out": "runs/susie_bmi"})`.
   If it returns a `job_id`, poll `job_status` then `job_result`.
6. SuSiE: read the warnings and diagnostics **before** the credible sets (Reading the output).
7. Optional sensitivity: rerun with a narrower window, and (ABF) `--p1 1e-5` or (SuSiE) a smaller
   `--L`. Stable lead variants and sets are reassuring.
8. How many independent signals, as a cross-check (needs GCTA, `genor setup cojo --yes`, and the same
   panel as clumping; the trait needs `effect_allele_frequency`, N and rsIDs):
   ```bash
   genor cojo run runs/bmi --region 12:69565626-70565626 --out runs/cojo_bmi --json
   ```
   MCP: `run_analysis(method="cojo.run", params={"trait": "runs/bmi", "region": "12:69565626-70565626"})`.
   Each row of `independent_signals.tsv` is a selected variant with its joint effect `bJ`. Every run
   carries the serious warning `cojo_small_reference`: say that the joint effects are approximate.
   `genor cojo mt --target runs/bmi --covariate runs/mdd` gives the target's effects adjusted for
   the covariate (`bC`); see `mendelian-randomisation` for when that is the question.
9. Hand off: candidate variants to `gene-pathway-celltype` and `open-targets-triage`; credible
   sets of two traits to `colocalisation` (`genor coloc susie`).

## Defaults and why

| Option | Default | Why |
|---|---|---|
| `--window-kb` | 500 (lead +/- 500 kb) | Covers most LD blocks in European-ancestry data. |
| ABF `--p1` | 1e-4 | Prior that a given variant is causal (coloc default). |
| ABF `--level` | 0.95 | Conventional credible set coverage. |
| ABF prior SD | 0.15 x sdY (quant.), 0.2 (case-control) | Wakefield 2009; coloc defaults. |
| SuSiE `--L` | 10 | susieR default: an upper bound; unused effects get prior variance 0 and drop out. |
| SuSiE `--coverage` | 0.95 | susieR default. |
| SuSiE `--min-abs-corr` | 0.5 | susieR default purity: sets whose variants are not in LD (min abs r < 0.5) are discarded as noise. |
| SuSiE prior | scaled prior variance 0.2, re-estimated per effect (`optim`), residual variance fixed at 1 | `susie_rss` defaults; fixed residual variance is what susieR recommends with out-of-sample LD. |
| SuSiE N | median per-variant N in the region, else the trait N | susie_rss takes one n; the value and its source are in the summary. |
| SuSiE LD panel | 1000 Genomes panel of the trait's ancestry | never another ancestry; `--panel` overrides. |
| COJO `--p`, `--window-kb`, `--collinear` | 5e-8, 10000, 0.9 | GCTA's own defaults (`--cojo-p`, `--cojo-wind`, `--cojo-collinear`). |
| mtCOJO `--gwas-thresh`, `--clump-r2` | 5e-8, 0.05 | GCTA's own defaults for the GSMR instruments. Raising the p threshold weakens them: ask. |
| COJO and mtCOJO panel | the clumping panel of the trait's ancestry; mtCOJO also the EUR or EAS LD scores | Never another ancestry; binary traits stay on the log-odds scale and GeNor applies no transformation. |

ABF prior sanity: the null prior is `1 - n_variants x p1`; keep `n_variants x p1` well below 1
(under 0.5) with a smaller window or `--p1` on dense data. GeNor does not check this for you.

Citations recorded: ABF: `wakefield-abf`, `coloc`. SuSiE: `susie` (Wang 2020), `susie-rss` (Zou
2022), `plink2`, the panel. Method details: [references/abf-method.md](references/abf-method.md),
[references/susie-method.md](references/susie-method.md).

## Decision points

- **Ask the user which loci to follow up.** Offer clumped index variants with p-values; prioritise
  p < 5e-8.
- **ABF or SuSiE?** Propose SuSiE for multi-signal loci when a matching panel exists; otherwise
  ABF with a single-signal window. Say which and why.
- **L**: keep 10 unless the user expects at most one or two signals (L = 1 is SuSiE's version of
  ABF). Raising L above 10 rarely matters.
- **Coverage**: 0.95 unless the user wants a different trade-off; report it.
- **Drop flagged variants?** When `ld_mismatch_suspected` names variants, ask the user whether to
  check their alleles, remove them (refit on a region without them) or stop. Do not drop silently.
- **Is the GWAS a meta-analysis?** If `n_varies` fires or the user says so, ask whether to trust
  SuSiE credible sets at all: heterogeneous N across variants breaks SuSiE-RSS.
- **Is N the true N?** SuSiE uses N to scale the z-scores. If N is an effective N, a total N
  including samples missing for this phenotype, or unknown, ask; never guess (`n_required`).
- **COJO or mtCOJO**: the panel has a few hundred people, so joint effects are approximate
  (`cojo_small_reference`, serious). Ask whether that is enough for the claim being made.
- **mtCOJO target and covariate**: a scientific choice, the user's. Binary traits need the sample
  prevalence (case and control counts at load) and the population prevalence; never default them.
  `--gwas-thresh` above 5e-8 needs the user's agreement.
- **Ask before relying on an imputation-sparse file** (e.g. HapMap3-only): the causal variant may be
  absent, and SuSiE can only pick among the variants present.

## Reading the output

ABF summary: `pp_null` first (above 0.5: no clear signal), then `credible_set`, `top_variant`,
`top_pp`. `finemap.tsv` has `lABF` and `PP` per variant.

SuSiE summary, in this order:

1. Warnings: `ld_mismatch_suspected`, `susie_not_converged`, `low_panel_overlap`,
   `lead_not_in_panel`, `n_varies` each weaken or void the result (Failure signatures).
2. `panel`, `panel_population`, `panel_samples`, `n_variants_region`, `n_matched`,
   `fraction_matched`, allele counts (`flipped_to_panel_allele`, `palindromic_dropped`, ...).
3. `lambda` (estimate_s_rss): ~0 means z and LD agree; above 0.2 GeNor warns. `n_flagged` and
   `flagged_variants`: variants whose z disagrees with the z expected from their neighbours
   (kriging_rss: logLR > 2 and |z| > 2), the usual sign of an allele flip.
4. `converged`, `niter`, `n_used` and `n_source`.
5. `n_credible_sets` and `credible_sets` (name `L<k>` = the SuSiE effect, size, purity, lead
   variant and its PIP).

Files: `susie_variants.tsv` (variant, position, alleles as aligned to the panel's A1, z, p, `pip`,
`cs`), `credible_sets.tsv` (size, coverage, min/mean/median abs r, lead variant and PIP, prior
variance, members), `diagnostics.tsv` (z, PVE-adjusted z, expected z, logLR, flagged),
`susie_locus.png` (-log10 P and PIP coloured by credible set).

Reading guide:

- Several pure sets (min abs r >= 0.5) with small sizes: separate signals, each well resolved.
- A set of tens of variants: one signal in a long LD block, not resolved.
- PIP is the probability that the variant is causal for at least one signal; PIPs of variants in
  one set add up to about the coverage.
- No set: no signal, or a signal SuSiE cannot place (sparse variants, LD mismatch).

## Failure signatures

| Code | Meaning | Fix |
|---|---|---|
| `bad_param` | Neither `--region` nor `--lead` | Pass one. |
| `bad_region` | Region not `chr:start-end` | e.g. `12:69565626-70565626`. |
| `not_found` | `--lead` not in the trait | Use the trait's `variant_id`. |
| `region_empty` | Fewer than 2 variants in the region | Build or chromosome naming; widen. |
| `coloc_inputs` | ABF without beta/SE and without MAF + N | Reload with `--n` etc. |
| `susie_inputs` | No z and no beta/SE | Reload with BETA/SE or Z. |
| `susie_bad_input` | Non-finite values in the summary statistics or the LD matrix | Inspect the region's `beta`/`se`/`z`; check the panel overlap; reload the trait if columns were mis-mapped. |
| `ld_failed` | PLINK 2 returned missing LD values | `error.hint` is the path of `plink_ld.log` under the run's `work/`; read it, then check the panel files with `genor refdata list`. |
| `n_required` | No N recorded | Ask the user for N; reload with `--n`. |
| `needs_user_decision` | Ancestry or build unknown, or multi-ancestry GWAS | Ask the question in `ask_user`. |
| `ancestry_mismatch`, `build_mismatch` | Panel does not match | Use a matching panel; lift over to GRCh37. |
| `no_ld_panel_for_ancestry` | No panel for that ancestry | Use ABF, or `--panel` with the user's own. |
| `refdata_missing`, `backend_missing` | Panel or PLINK 2 not installed | Ask, then `genor setup clump-<ancestry> --yes`. |
| `ld_needs_rsid` | Trait has no rsIDs | Reload with an rsID column. |
| `chromosome_not_in_panel` | Region on X or a chromosome the panel lacks | Not supported. |
| `panel_overlap_too_low` | Fewer than 50% of region variants matched | Check build, IDs, ancestry; do not fine-map half a region. |
| `region_too_large` | More than 10,000 matched variants | Smaller window. |
| `susie_prior_variance_unreasonable` | susieR's check: a prior variance > 100 x max z^2 | Strong z/LD mismatch: check alleles and panel. |
| warning `low_panel_overlap` | 50-90% matched | Missing variants cannot be in a set; say so. |
| serious `lead_not_in_panel` | The region's top variant is absent or mismatched | Its signal is attributed to LD proxies at best. |
| serious/warning `ld_mismatch_suspected` | lambda > 0.2 (serious) or flagged variants (warning) | Inspect `diagnostics.tsv`; ask about flagged alleles. |
| serious `susie_not_converged` | No convergence in 100 iterations | Usually LD mismatch; do not report the sets as final. |
| warning `susie_no_credible_set` | No pure set | No signal, or not resolvable; report that. |
| serious `n_varies` | Per-variant N > 20% from the median | Likely meta-analysis; ask whether to trust SuSiE. |
| warning `small_ld_panel` | Panel below 1,000 samples (all 1000G panels) | Reported with the sample size; LD has sampling error. |
| info `out_of_sample_ld` | Always | Credible sets are less reliable than with in-sample LD. |
| `cojo_needs_frequency` | No effect allele frequency in the trait | Never invent it: reload from a file that has it. |
| `cojo_needs_beta_se`, `cojo_needs_rsid`, `cojo_no_variants` | No beta/SE, no rsIDs, or nothing usable | Reload with beta/SE or an rsID column. |
| `no_ldscores_for_ancestry` | mtCOJO for an ancestry other than EUR or EAS | Do not substitute; tell the user mtCOJO cannot run. |
| `mtcojo_few_instruments` | GSMR had fewer than 10 instruments; GCTA returned no adjusted effects | Check power; `--gwas-thresh` weakens instruments: ask first. |
| `mtcojo_freq_mismatch` | More than 5% of SNPs differ in frequency from the panel | Check ancestry and effect-allele frequencies. |
| `mtcojo_no_shared_snps`, `mtcojo_ldsc_failed`, `mtcojo_negative_h2`, `mtcojo_no_output` | GCTA stopped: no shared SNPs, LD score regression failed, or no result | Read `work/gcta.log`; the traits may be too small or not polygenic enough. |
| serious `cojo_small_reference` | Always (COJO and mtCOJO) | Report that joint and adjusted effects are approximate. |
| serious `mtcojo_ldsc_bxy` | A covariate's effect came from the LDSC rg, not GSMR | Treat the adjustment as weak. |
| warning `cojo_freq_mismatch` | GCTA dropped SNPs whose frequency differs from the panel (`*.freq.badsnps`) | Check ancestry and allele coding. |
| warning `cojo_variants_without_frequency_or_n`, `cojo_no_significant_variants`, `cojo_chromosome_no_shared_snps` | Variants left out, nothing over `--p`, or no shared SNPs on a chromosome | Report the count; do not fill values in. |
| info `cojo_binary_trait` | Binary trait: log odds ratios passed as stored | `bJ` is on the log-odds scale. |
| warning `finemap_no_signal` | ABF `pp_null` > 0.5 | No clear signal. |
| warning `sdy_assumed` | ABF sdY not estimable | Ask whether the trait is standardised. |
| info `single_causal_assumption` | ABF, always | Confirm a single signal. |

## What not to conclude

- The top variant is not proven causal: PIPs depend on the model, the prior, the LD panel and the
  causal variant being present in the file.
- A credible set is not a functional annotation; pair it with VEP and QTL evidence.
- A large set does not mean many causal variants; it means variants in LD cannot be told apart.
- Out-of-sample LD from 1000 Genomes (a few hundred people) can create spurious extra sets or
  miss real ones (Zou et al. 2022); a secondary set with modest PIPs and diagnostics flags is weak
  evidence.
- Results from one ancestry do not transfer to another.
- Do not compare PIPs across loci or traits as if they were effect sizes.

## Related skills

- `genor` (router), `sumstats-qc`, `colocalisation` (coloc ABF and coloc-SuSiE),
  `gene-pathway-celltype`, `open-targets-triage`, `interpretation-and-reporting`, `gwas-concepts`.
- COJO and mtCOJO: [docs/methods/cojo.md](../../docs/methods/cojo.md).
- References: [abf-method.md](references/abf-method.md),
  [susie-method.md](references/susie-method.md), [multiple-signals.md](references/multiple-signals.md).
