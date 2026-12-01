# SuSiE-RSS in GeNor: method notes

## Model

SuSiE (Sum of Single Effects; Wang et al. 2020) writes the effect vector as a sum of `L` single
effects, each with exactly one non-zero variant. Each effect gets a posterior over variants
(`alpha`), a posterior mean and second moment (`mu`, `mu2`), a log Bayes factor (`lbf`) and a
prior variance `V`. Effects not supported by the data get `V = 0` and drop out, so `L` is an upper
bound. PIP of a variant = 1 - prod over effects with V > 1e-9 of (1 - alpha).

SuSiE-RSS (Zou et al. 2022) fits the same model from z-scores and an LD matrix R. GeNor ports the
`susie_rss(z, R, n)` path of susieR 0.14.2:

1. PVE adjustment: z <- z * sqrt((n-1) / (z^2 + n - 2)).
2. Sufficient statistics: X'X = (n-1) R, X'y = sqrt(n-1) z, y'y = n-1 (standardised scale).
3. IBSS: update each effect in turn by a single-effect regression on the residual; prior variance
   re-estimated each time by maximising the single-effect likelihood over log V in [-30, 15]
   (R's `optim(method = "Brent")`, ported line by line), then set to 0 if that is no worse.
4. Stop when the ELBO increases by less than 1e-3, or after 100 iterations (not converged).
5. Credible sets: for each effect with V > 1e-9, the smallest set of variants whose alpha sum
   reaches the coverage; duplicates removed; sets with purity (min abs r among members) below
   `min_abs_corr` dropped; sorted by purity.

Residual variance is fixed at 1 (`estimate_residual_variance = FALSE`, the susie_rss default and
the recommended setting with out-of-sample LD). No null weight.

## Diagnostics (Zou et al. 2022; susieR vignette "Diagnostic for fine-mapping with summary statistics")

- `lambda` (`estimate_s_rss`, "null-mle"): maximum-likelihood lambda in
  z ~ N(0, (1-lambda) R + lambda I). Near 0 when z and R agree. The vignette gives no cut-off; GeNor
  warns above 0.2. In GeNor's check, z simulated from one half of 1000 Genomes EUR and fitted with
  LD from the other half (about 245 samples each) gave lambda 0.02-0.16 with no error at all, so
  modest values are expected from panel noise.
- Kriging (`kriging_rss`): expected z of each variant given the others under that model, and a
  likelihood ratio for "the observed z has the wrong sign". Flagged when logLR > 2 and |z| > 2
  (susieR's plot rule). One flagged variant with large |z| is the classic allele flip. A few flags
  also arise from panel noise (0-2 per 760-variant region in the split-panel check).

## LD and allele alignment

R is computed by PLINK 2 (`--r-unphased square ref-based bin`) on the region's variants in the
1000 Genomes panel of the GWAS ancestry. `ref-based` r is the correlation of REF-allele dosages
(PLINK 2 REF = `.bim` column 6); flipping both variants of a pair leaves r unchanged, so it is also
the correlation of `.bim` A1 (column 5) dosages. GeNor aligns every trait z-score to the panel A1
allele: same alleles keep the sign, swapped alleles flip it, strand complements are resolved,
palindromic A/T and C/G variants are kept only when allele frequencies decide the strand (MAF up
to 0.42, as in `harmonise.py`), and variants whose alleles do not match are dropped. The default
PLINK 2 sign (major allele) would differ whenever the major allele is not REF; this is tested on
the panel (`tests/test_susie_ld.py`).

## N

susie_rss takes one n. GeNor uses the median per-variant N in the region (or the trait N) and warns
(`n_varies`) when any variant's N is more than 20% from it: varying N means variants come from
different subsets of samples (meta-analysis), which breaks the z/R relationship SuSiE assumes.

## Validation

Against susieR 0.14.2 on a simulated region (tests/test_susie_golden.py): with the EM prior every
quantity agrees to 1e-12; with the default optim prior PIPs and alpha agree to 1e-8 and V to 1e-6
relative (the optimiser path depends on the last bits of the likelihood). Credible sets, purity
and flagged variants are identical. See docs/validation.md.

## References

- Wang G, Sarkar A, Carbonetto P, Stephens M. J R Stat Soc B 2020;82:1273-1300.
- Zou Y, Carbonetto P, Wang G, Stephens M. PLoS Genet 2022;18:e1010299.
