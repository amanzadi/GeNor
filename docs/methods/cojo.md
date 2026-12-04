# Conditional analysis (COJO) and mtCOJO

Both commands drive GCTA (`gcta64`, v1.95.4), which GeNor does not bundle: install the pinned
binary with `genor setup cojo --yes` (or `genor backend install gcta`).

## What they answer

**`genor cojo run`** (GCTA-COJO, Yang et al. 2012) asks how many **independent signals** a GWAS
has near its significant variants. It selects variants stepwise, refitting the joint model each
time, and reports for each selected variant its marginal effect and its **joint effect** (`bJ`,
the effect given the other selected variants). It is the tool for a locus with more than one
signal, and it needs only summary statistics plus an LD reference.

**`genor cojo mt`** (mtCOJO, Zhu et al. 2018) asks: *what is the effect on trait A after adjusting
for trait B?* It estimates the effect of each covariate trait on the target with GSMR (a
Mendelian randomisation estimate, called `bxy`), then subtracts it from the target's SNP effects,
accounting for sample overlap through LD score regression intercepts. The output is a new set of
effects for the target (`bC`, `bC_se`, `bC_pval`). It is not a causal claim by itself: it removes
the part of the target's effects that runs through the covariate, as far as `bxy` is right.

## Requirements

| Item | What it must contain |
|---|---|
| Input trait(s) | From [`genor sumstats load`](sumstats.md), with `beta`, `standard_error`, **`effect_allele_frequency`**, **N** (per variant or the trait N) and rsIDs. GeNor never invents a frequency or N. |
| LD panel | The 1000 Genomes panel of the trait's ancestry, as for [clumping](clumping.md) (`genor setup clump-eur`, `clump-eas`, ...). GRCh37 only. |
| GCTA | `genor setup cojo --yes`. |
| mtCOJO only | LD scores: EUR or EAS (`genor setup ldsc` / `ldsc-eas`); every trait must share ancestry and build; binary traits need their sample and population prevalence. |

## How to run it

```bash
genor cojo run TRAIT_DIR [--region CHR:START-END] [options]
genor cojo mt --target TRAIT_DIR --covariate TRAIT_DIR [--covariate TRAIT_DIR ...] [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--p` (`cojo run`) | 5e-8 | Selection p-value (GCTA `--cojo-p`). |
| `--window-kb` (`cojo run`) | 10000 | Window in which variants are tested for collinearity (GCTA `--cojo-wind`). |
| `--collinear` (`cojo run`) | 0.9 | Collinearity r-squared cut-off (GCTA `--cojo-collinear`). |
| `--region` (`cojo run`) | every chromosome with a hit | Restrict to `chr:start-end`. |
| `--gwas-thresh` (`cojo mt`) | 5e-8 | p-value for the instruments GSMR uses (GCTA `--gwas-thresh`). |
| `--clump-r2` (`cojo mt`) | 0.05 | r-squared for clumping those instruments (GCTA `--clump-r2`). |
| `--panel` | from the trait's ancestry | Another LD panel (`genor refdata list`). Its ancestry and build must still match. |
| `--out`, `-o` | `genor_runs/cojo_<trait>` or `mtcojo_<trait>` | Run directory. |

MCP: `run_analysis("cojo.run", {"trait": "runs/bmi", "region": "12:69000000-71000000"})` and
`run_analysis("cojo.mt", {"target": "runs/bmi", "covariate": ["runs/mdd"]})`.

`cojo run` calls GCTA once per chromosome with a variant over `--p` (using that chromosome's
panel file, or `--chr` on a whole-genome fileset such as `g1000-ieu`). `cojo mt` calls it once with
all autosomes.

## Defaults and why

The thresholds are GCTA's own, so a result can be compared with a GCTA run by hand. They are not
tuned. The window and collinearity cut-off follow the COJO paper. `cojo mt` has no option for the
GSMR and HEIDI-outlier thresholds: GCTA's defaults apply (HEIDI 0.01, at least 10 instruments, SNPs
whose allele frequency differs by more than 0.2 from the panel are dropped).

## Binary traits

GeNor passes effects as stored, which for a binary trait are **log odds ratios**, and the trait's N.
GCTA's own log says it uses the variance of the logit for case-control studies, and the effects stay
on the log-odds scale. GeNor applies no transformation of its own. The joint
effects `bJ` of a binary trait are therefore log odds ratios, and the quantitative-trait
approximations in COJO are only approximations here (`cojo_binary_trait`, info). mtCOJO is given
each binary trait's sample prevalence (cases / total, from the load) and population prevalence
(from `--population-prevalence` at load); it stops and asks if either is missing and never fills
them in.

## The small-reference caveat

COJO and mtCOJO estimate joint effects from the LD of a reference sample, and the COJO authors
recommend a reference of several thousand individuals. GeNor's panels are the 1000 Genomes
populations: a few hundred people each (489 for EUR). Every run therefore carries the **serious**
warning `cojo_small_reference`: the joint effects and p-values are approximate, weak secondary
signals can be missed or spurious, and rare variants are poorly tagged. A secondary signal that
matters should be checked with [SuSiE-RSS](susie.md) or with a larger in-sample reference run
outside GeNor.

## Outputs

`cojo run`:

| File | Contents |
|---|---|
| `independent_signals.tsv` | One row per selected variant: `chromosome`, `variant_id`, `base_pair_location`, `effect_allele`, `other_allele`, `effect_allele_frequency`, `beta`, `standard_error`, `p_value` (marginal), `n` (GCTA's estimate, not your input N), `freq_geno` (frequency in the panel), and the joint results `bJ`, `bJ_se`, `pJ`, `LD_r` (correlation with the next selected variant). Empty when nothing is selected. |
| `work/` | The `.ma` file, GCTA's logs and its other files (`.cma.cojo`, `.ldr.cojo`, `.freq.badsnps`). |

`cojo mt`:

| File | Contents |
|---|---|
| `mtcojo.tsv.gz` | For each SNP shared by all traits: the target's standard columns (`variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `effect_allele_frequency`, `beta`, `standard_error`, `p_value`, `n`) and the adjusted effect `bC`, `bC_se`, `bC_pval`. |
| `result.json` | `gsmr`: the effect of each covariate on the target (`bxy`, `bxy_se`) as GCTA logs it; `n_significant_bC`; the panel and LD scores used. |
| `work/` | The `.ma` files, the list file, the LD-score directories GeNor wrote for GCTA and its log. |

`next_steps` shows the `genor sumstats load` command that turns `mtcojo.tsv.gz` into a trait
directory using `bC`, `bC_se` and `bC_pval` as effect, SE and p. Give it the original N
(`--n`) if the column is missing.

## How to read the result

- `cojo run`: more than one row near one locus means more than one signal. Compare `bJ` with `beta`:
  a joint effect much smaller than the marginal effect means that signal was mostly the others' LD.
  Report the count together with `cojo_small_reference`.
- `cojo mt`: `bxy` is the covariate's estimated effect on the target; `bC` is what is left. If
  `bxy` is not clearly non-zero, adjusted and original effects are about equal. A SNP that stays
  significant in `bC` is not explained by the covariate under this model.
- Neither command fine-maps. Use [SuSiE-RSS](susie.md) for credible sets.

## What to be aware of

**Decisions left to you.** Which loci to run (`--region`); whether approximate joint effects from a
small panel are enough; which trait is the target and which the covariate (a scientific choice);
the sample and population prevalence of binary traits; whether weaker instruments are acceptable
(`--gwas-thresh`).

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `cojo_small_reference` | serious | The 1000G panel is far smaller than recommended. Say so in the write-up. |
| `cojo_freq_mismatch` | warning | GCTA excluded SNPs whose allele frequency differs from the panel (listed in `*.freq.badsnps`). Check ancestry and that frequencies belong to the effect allele. |
| `cojo_variants_without_frequency_or_n` | warning | Variants lacking a frequency or N were left out of the GCTA input. |
| `cojo_no_significant_variants` | warning | No variant passes `--p`; nothing was run. |
| `cojo_chromosome_no_shared_snps` | warning | GCTA found no SNP shared with the panel on that chromosome. |
| `chromosome_not_in_panel` | info | Significant variants on chromosomes without panel files (X) were skipped. |
| `cojo_binary_trait` | info | The trait is binary; see above. |
| `mtcojo_ldsc_bxy` | serious | A covariate's effect was estimated from the LDSC genetic correlation because GSMR had too few instruments. |

**Errors**

| Code | Meaning and fix |
|---|---|
| `cojo_needs_beta_se` | The trait has no beta and SE (Z/P only). Reload from a file that has them. |
| `cojo_needs_frequency` | No effect allele frequency. GeNor does not invent one: reload from a file that has it. |
| `n_required` | No sample size. Ask the user for N, then reload with `--n`. |
| `cojo_needs_rsid` | The trait has no rsIDs; GCTA matches the panel by rsID. |
| `cojo_no_variants` | Nothing usable remains after dropping missing values. |
| `build_mismatch`, `ancestry_mismatch` | The trait, the other traits, the panel or the LD scores differ. Lift over, or use another panel. A trait of unknown build or ancestry asks you. |
| `no_ld_panel_for_ancestry`, `no_ldscores_for_ancestry` | GeNor has no panel (or, for mtCOJO, no LD scores) for the ancestry. No other ancestry is substituted: mtCOJO runs for EUR and EAS only. |
| `mtcojo_few_instruments` | GSMR had fewer than 10 instruments and GCTA returned no adjusted effects. Check power; `--gwas-thresh` weakens instruments if raised and needs your agreement. |
| `mtcojo_freq_mismatch` | More than 5% of SNPs differ in frequency from the panel. Check ancestry and effect-allele frequencies. |
| `mtcojo_no_shared_snps` | No SNP survives: check the rsIDs and overlap between traits and the LD scores. |
| `mtcojo_ldsc_failed`, `mtcojo_negative_h2` | LD score regression inside GCTA failed (mean chi-square above 10, too few SNPs, negative h2). The traits are too small or not polygenic enough. |
| `mtcojo_no_output` | GCTA wrote no result; see `work/gcta.log`. |
| `backend_missing` | GCTA is not installed: `genor setup cojo --yes`. |
| `backend_failed` | GCTA exited with an error; the hint holds the last lines of its log. |

**Common mistakes.** Reading `bJ` as a precise effect (the panel is small); reading `bC` as proof of
a direct effect; using mtCOJO for traits with few genome-wide hits (the GSMR step fails); running
on a different ancestry or build than the panel.

## Validation

No golden test: GCTA is run, not reimplemented, and GeNor tests its own part (the `.ma` and list
files, per-chromosome calls, parsing of `.jma.cojo` and `.mtcojo.cma`, the refusals) against a fake
`gcta64`. A slow test runs the real binary (`GENOR_TEST_HOME` with `gcta` and `g1000-eur`).
GeNor's drivers were also run against the real binary on GCTA's own test data and, for mtCOJO,
on simulated traits with the EUR LD scores. See [Validation](../validation.md).

## References

- Yang J, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies
  additional variants influencing complex traits. Nat Genet 2012;44:369-375.
  doi:[10.1038/ng.2213](https://doi.org/10.1038/ng.2213)
- Zhu Z, et al. Causal associations between risk factors and common diseases inferred from GWAS
  summary data. Nat Commun 2018;9:224.
  doi:[10.1038/s41467-017-02317-2](https://doi.org/10.1038/s41467-017-02317-2)

See also: [Clumping](clumping.md), [SuSiE-RSS](susie.md), [LDSC](ldsc.md), [CLI reference](../cli.md).
