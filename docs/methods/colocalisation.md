# Colocalisation (coloc ABF)

## What it answers

`genor coloc abf` asks, for one genomic region, whether two association signals (two GWAS, or a GWAS
and a molecular QTL) are explained by the **same causal variant** or by different variants that
happen to be close. It returns posterior probabilities for five hypotheses and, if the answer is
"shared", which variant is the most likely shared one.

It assumes **at most one causal variant per trait in the region**. For loci with several signals,
`genor coloc susie` (coloc-SuSiE) tests every pair of SuSiE credible sets instead; see
[Fine-mapping with SuSiE-RSS](susie.md). It is not for genome-wide
questions (use [LDSC](ldsc.md) for genetic correlation) and it says nothing about direction of
effect (see [Mendelian randomisation](mendelian-randomisation.md)).

| Hypothesis | Meaning |
|---|---|
| H0 | No causal variant for either trait |
| H1 | A causal variant for trait 1 only |
| H2 | A causal variant for trait 2 only |
| H3 | Both traits have a causal variant, and they are different variants |
| H4 | Both traits share one causal variant |

## Requirements

| Item | What it must contain |
|---|---|
| Two traits | Trait directories from [`genor sumstats load`](sumstats.md) on the **same genome build** (known and different builds stop the run). |
| Per trait | `beta` and `standard_error` for every variant in the region (preferred), or `p_value` with `effect_allele_frequency` and `n` (and the case fraction for a case-control trait). The trait type (quantitative or binary) sets the prior. |
| Overlap | At least 10 variants shared by both traits in the region; dense, overlapping coverage matters most. |
| A QTL | For eQTL Catalogue data, `genor qtl fetch` writes one gene's summary statistics in a region as a GRCh38 trait ([eQTL Catalogue and gene mapping](qtl-and-gene-mapping.md)); lift the GWAS or the QTL trait so the builds match. For other QTL or pQTL data (GTEx, eQTLGen: `genor sumstats sources`), download them and load one molecular trait (one gene, one tissue) as its own trait with its sample size. |
| Reference data, tools | None. |

## How to run it

```bash
genor coloc abf TRAIT1_DIR TRAIT2_DIR (--lead VARIANT_ID | --region CHR:START-END) [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--lead` | none | Lead variant, **looked up in trait 1** (put the trait that contains it first); region = position +/- `--window-kb`. |
| `--region` | none | Explicit region `chr:start-end`; used instead of `--lead` if both are given. |
| `--window-kb` | 500 | Half-width around `--lead`, in kb. |
| `--p1`, `--p2` | 1e-4 | Prior that a variant is causal for trait 1 only, or trait 2 only. |
| `--p12` | 1e-5 | Prior that a variant is causal for both. |
| `--out`, `-o` | `genor_runs/coloc_<trait1 dir>_<trait2 dir>` | Run directory to write. |

MCP: `run_analysis("coloc.abf", {"trait1": "runs/bmi", "trait2": "runs/mdd", "lead": "rs2237324", "window_kb": 500, "p1": 1e-4, "p2": 1e-4, "p12": 1e-5, "out": "runs/coloc"})`.

GeNor has no built-in prior sweep. If the conclusion could change with `--p12` (the literature
suggests 5e-6 as more conservative than 1e-5), run it again with other values and report both.

### Worked example

```bash
genor coloc abf runs/bmi runs/mdd --lead rs796513 --out runs/coloc     # BMI lead: only BMI has a signal
genor coloc abf runs/bmi runs/mdd --lead rs2237324 --out runs/coloc2   # MDD lead: both traits share it
```

Abridged from real output for the first run:

```json
{"command": "coloc.abf",
 "summary": {"region": "12:69565626-70565626", "trait1": "BMI_sim", "trait2": "MDD_sim", "nsnps": 48,
             "PP.H0": 3.1e-109, "PP.H1": 0.9967, "PP.H2": 4.7e-112, "PP.H3": 0.0015, "PP.H4": 0.0018,
             "priors": {"p1": 0.0001, "p2": 0.0001, "p12": 1e-05},
             "top_shared_variant": "rs796513",
             "prior_trait1": {"type": "quant", "sdY_estimated": 1.0000059, "sd_prior": 0.15000088},
             "prior_trait2": {"type": "cc", "sd_prior": 0.2},
             "interpretation": "At least one trait lacks a clear signal in this region (H0-H2)."},
 "warnings": [{"code": "single_causal_assumption", "severity": "info"}]}
```

At `rs2237324` (one of the three planted pleiotropic variants, region `7:24281792-25281792`, 52
shared variants) the result is `PP.H4` = 1.0 and `PP.H3` = 0.0: "Strong support for a shared causal
variant". The example has only HapMap3 variants, so coverage is sparse.

## Inputs in detail

- **Variant matching.** Variants are matched by rsID when more than half of trait 1's IDs are rsIDs
  and the two traits share some; otherwise by `chr:pos`. Alleles are **not** aligned, because the
  approximate Bayes factor uses only `beta^2 / SE^2`, so palindromic SNPs stay in.
- **Bayes factors.** The same as in [fine-mapping](fine-mapping.md): prior standard deviation of the
  effect 0.15 x sdY for a quantitative trait, 0.2 (log odds ratio) for a case-control trait; sdY is
  estimated from SE, frequency and N when possible. For the P-value route a quantitative trait is
  assumed standardised.
- If either build is unknown, regions cannot be checked and GeNor warns (`coloc_build_unchecked`).

## Outputs in detail

| File | Contents |
|---|---|
| `coloc_snp_pp.tsv` | Shared variants sorted by `SNP.PP.H4`: `variant_id`, `SNP.PP.H4` (the posterior that this variant is the shared causal variant, given H4). |
| `manifest.json`, `result.json` | Provenance and the short result. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `region`, `trait1`, `trait2` | What was tested. |
| `nsnps` | Variants shared by both traits in the region. Tens of variants make the result fragile. |
| `PP.H0` ... `PP.H4` | Posterior probabilities of the five hypotheses; they sum to 1. |
| `priors` | `p1`, `p2`, `p12` used. |
| `top_shared_variant` | Variant with the highest `SNP.PP.H4`. Meaningful only when `PP.H4` is high. |
| `prior_trait1`, `prior_trait2` | Per trait: `type` (`quant` or `cc`), `sd_prior`, and `sdY_estimated` where it was estimated. |
| `interpretation` | GeNor's rule of thumb: `PP.H4` above 0.8 "shared causal variant"; `PP.H3` above 0.8 "distinct causal variants"; `PP.H0 + PP.H1 + PP.H2` above 0.5 "at least one trait lacks a clear signal"; otherwise "Inconclusive". |

## How to read the result

1. **Is there power?** If `PP.H1` or `PP.H2` dominates, one trait has no signal in the region (common
   for the wrong gene or tissue in a QTL, and for weak GWAS loci). That is "no evidence", not
   "evidence against".
2. **Given both traits have signals**, compare `PP.H4` with `PP.H3`. `PP.H4 / (PP.H3 + PP.H4)` is
   useful when H1 or H2 absorb much of the probability.
3. `PP.H4` above 0.8 is the usual convention for "likely shared". It is a convention, not a
   calibrated threshold, and the posteriors are not p-values (do not Bonferroni-correct them;
   report how many tests you ran).
4. Compare `top_shared_variant` with the GWAS lead variant and with the [fine-mapping](fine-mapping.md)
   credible set.
5. A high `PP.H4` does not show that a gene causes the disease. LD with an unobserved variant, or a
   variant acting on two nearby genes, gives the same result. A `PP.H4` for one tissue does not
   exclude others.

## What to be aware of

**Decisions left to you.**

- Which QTL dataset and tissue fit the biology, and that the QTL sample ancestry matches the GWAS.
- Which loci and genes to test. Testing every gene in every window inflates the chance of a high
  `PP.H4` by luck; record the number of tests.
- The `--p12` prior, if `PP.H4` changes the conclusion between 1e-5 and 5e-6.
- What to do with multi-signal loci: coloc-SuSiE ([`genor coloc susie`](susie.md)) or single-signal windows.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `single_causal_assumption` | info | Always raised. With several signals `PP.H3` can be favoured wrongly: check each trait with [fine-mapping](fine-mapping.md). |
| `coloc_build_unchecked` | serious | The build of at least one trait is unknown; confirm both are on the same build. |
| `sdy_assumed` | warning | sdY could not be estimated, or the P-value route assumes a standardised trait. |

**Errors:** `build_mismatch` (lift one trait over first), `coloc_too_few` (fewer than 10 shared
variants: different builds or ID types, a QTL file filtered to significant pairs, or the wrong
region), `cannot_match_variants`, `bad_param` (neither region nor lead), `bad_region`,
`not_found` (the lead is not in trait 1), `coloc_inputs` (no beta and SE, and no MAF and N;
or case-control without a case fraction).

**Common mistakes.** Putting the trait that lacks the lead variant first; using a QTL file that
holds only significant associations (coloc needs the whole region); using a different build for the
two traits; treating `PP.H3` as proof of distinct variants when one trait has several signals.

## Validation

`PP.H0` to `PP.H4` and the per-variant `SNP.PP.H4` agree with `coloc::coloc.abf` (coloc 5.2.3) to a
relative tolerance of 1e-6 on a 300-SNP simulated region, with sdY estimated and with sdY set to 1
(`tests/test_golden.py`). See [Validation](../validation.md).

## References

- Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association
  studies using summary statistics. PLoS Genet 2014;10:e1004383.
  doi:[10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383)

See also: [Fine-mapping](fine-mapping.md), [SuSiE-RSS and coloc-SuSiE](susie.md), [Open Targets lookups](lookups.md) for public
colocalisations, [CLI reference](../cli.md).
