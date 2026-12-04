---
name: genomic-sem
description: Genomic SEM in GeNor (genor gsem ldsc / gsem model): multivariable LD score regression of several traits (genetic covariance matrix S and its sampling covariance V) and structural equation models on it, such as one common genetic factor or a user-written lavaan model. Use when the user asks whether three or more traits share a common genetic factor, for a genetic factor model, for Genomic SEM / GenomicSEM, or for the genetic covariance matrix of several traits. Runs in GeNor's own private R (genor setup r).
---

# Genomic SEM

## When to use

- Do three or more traits share a common genetic factor? How strongly does each trait load on it?
- The user has a specific genetic factor model (lavaan syntax) to test.
- The genetic covariance matrix of several traits, with the sampling covariance that accounts for
  sample overlap.

Not for: two traits only (use `genor ldsc rg`, skill `heritability-rg`); multivariate GWAS
(`userGWAS`, `commonfactorGWAS`: not in GeNor); local genetic correlation (LAVA: not in GeNor).
Opt-in: never in `genor plan --mode automatic`; run only when the user asks.

## Inputs and prerequisites

- Two or more traits from `genor sumstats load` (three or more for a factor model), genome-wide,
  with N and rsIDs, **one ancestry (EUR or EAS) and one build**. No other ancestry is substituted.
- Binary traits: case and control counts and the population prevalence (`--population-prevalence`
  at load). Never guess a prevalence; ask.
- Trait names must be distinct and lavaan-safe: a letter, then letters, digits, `_`.
- LD scores: `genor setup ldsc` (EUR) or `ldsc-eas`.
- GeNor's private R. **STOP and ask** before installing: show the user what `genor setup r --json`
  reports (about 295 MB download, 335 MB on Linux; about 1.1 GB on disk; R GPL-2|GPL-3, GenomicSEM
  GPL-3). It goes into GeNor's own directories (`~/Library/Caches/genor/r` on macOS) and never uses
  or changes a system R.

```bash
genor setup r --json                # sizes and licences; ask the user
genor setup r --yes --json          # MCP: setup(["r"], confirmed_by_user=true)
genor doctor --json                 # r: R, lavaan and GenomicSEM versions
```

## Steps

```bash
genor gsem ldsc runs/bmi runs/whr runs/t2d --out runs/gsem --json
genor gsem model runs/gsem --common-factor --out runs/gsem_cf --json
genor gsem model runs/gsem --model my_model.lavaan --estimation DWLS --out runs/gsem_m1 --json
```

MCP: `run_analysis("gsem.ldsc", {"traits": [...], "out": ...})`,
`run_analysis("gsem.model", {"ldsc_run": ..., "common_factor": true})` or `{"model": "/abs/model.lavaan"}`.

1. Run `gsem ldsc`. Read `h2.tsv` and `rg.tsv` (or the summary). **STOP** if a trait has
   `gsem_h2_weak`: tell the user and ask whether to keep it.
2. Choose the model with the user. A common factor over three traits is saturated (df = 0): it
   describes, it does not test. Fit is testable from four traits on.
3. Model syntax names traits by their trait names; factors are defined with `=~`. Example with a
   bounded residual, the usual fix for a Heywood case:

```
F1 =~ NA*BMI + WHR + T2D
F1 ~~ 1*F1
WHR ~~ a*WHR
a > .001
```

4. Run `gsem model`, read `parameters.tsv` (`std_est` = standardised loadings) and `fit.json`.
5. Build the report (`genor report build ... runs/gsem runs/gsem_cf`): section "Genomic SEM".

## Defaults and why

| Setting | Default | Why |
|---|---|---|
| Munging | as `genor ldsc`; alleles aligned to one trait | GenomicSEM flips Z only when A1 differs. |
| LD scores / weights | GeNor's LDSC reference, separate weights (`sep_weights = TRUE`) | Same reference as `genor ldsc`. |
| `stand` | TRUE | Genetic correlations and their SEs. |
| Sample prevalence | cases / (cases + controls); 0.5 when N is the sum of effective N | GenomicSEM's guidance; GeNor decides from N and warns when N fits neither. |
| Estimation | DWLS (`--estimation ML` on request) | GenomicSEM's default. |
| Identification | common factor: factor variance 1; own model: lavaan's default (first loading 1) | GenomicSEM's defaults. |
| Weak h2 | z < 4 warns | Bulik-Sullivan et al. 2015; GenomicSEM gives no threshold. |

GenomicSEM's h2 differs slightly from `genor ldsc h2` (no two-step intercept, χ² cap): report the
Genomic SEM values alongside the model, the `genor ldsc` values for heritability itself.

## Reading the output

- `rg.tsv`: genetic correlations; a factor needs substantial rg among its traits.
- `parameters.tsv`: `=~` rows are loadings, `~~` rows of a trait with itself are residual
  variances (the genetic variance the factor does not explain).
- `fit.json`: χ², df, p, AIC, CFI, SRMR. With df = 0 none of these mean anything. Otherwise CFI
  above 0.90-0.95 and SRMR below 0.08 are conventional, not proof.
- `I.tsv`: cross-trait intercepts; overlap is already handled by V.

## Failure signatures

| Code | Meaning | Fix |
|---|---|---|
| `backend_missing` | private R not installed | Ask, then `genor setup r --yes`. |
| `r_path_has_space` | R would live under a path with a space | Set `GENOR_HOME` to a path without spaces, reinstall. |
| `refdata_missing` | LD scores missing | `genor setup ldsc` / `ldsc-eas`. |
| `no_ldscores_for_ancestry` | ancestry other than EUR/EAS | Stop and say so; do not substitute. |
| `ancestry_mismatch`, `build_mismatch` | traits differ in ancestry or build | Use traits of one ancestry; lift over. |
| `needs_user_decision` | binary trait without population prevalence (or unknown ancestry) | Ask the user; reload with `--population-prevalence`. |
| `bad_param` | fewer than two traits; both or neither of `--common-factor`/`--model`; estimation not DWLS/ML | Fix the call. |
| `gsem_bad_trait_name` | trait names not lavaan-safe or duplicated | Reload with another `--trait` name. |
| `gsem_unknown_names` | model names something not a trait or factor | Use the names in the hint. |
| `gsem_model_not_identified` | common factor on two traits, or lavaan says not identified | Add traits or constraints. |
| `gsem_not_ldsc_run` | `LDSC_RUN` is not a `gsem ldsc` run | Pass the `gsem ldsc` output directory. |
| `gsem_negative_h2` | a trait's h2 is negative | Drop the trait. |
| `gsem_failed` | R stopped | Read the hint (last log lines, log path); report it. |
| `gsem_h2_weak` (warning) | h2 z < 4 | Ask whether to keep the trait. |
| `gsem_s_not_positive_definite` (warning) | S has an eigenvalue ≤ 0 | GenomicSEM smooths it; mention it. |
| `gsem_sample_overlap` (info) | cross-trait intercept > 0.1 | Nothing to correct; V accounts for it. |
| `gsem_n_definition_ambiguous` (serious) | N is neither cases + controls nor effective N | Confirm the N with the user; reload if wrong. |
| `gsem_s_smoothed`, `gsem_v_smoothed` | S or V smoothed before fitting (serious if S changed > 0.025) | Report; large changes make the model unreliable. |
| `gsem_heywood` (serious) | negative residual variance or standardised loading > 1 | Bound the residual (`a > .001`) or drop the trait; tell the user. |
| `gsem_not_converged` (serious) | lavaan did not converge | Do not report the estimates; simplify the model. |
| `gsem_residual_bound` | refitted with residuals bounded at 0 | Check for a residual at 0. |
| `gsem_saturated` (info) | df = 0 | Say the fit is not testable. |
| `gsem_lavaan_warning` | other lavaan warning, quoted | Read it to the user. |

## What not to conclude

- A common factor is a statistical summary of shared genetic covariance, not a biological
  mechanism or a causal variable.
- Good fit does not exclude other models that fit equally well.
- Loadings on traits with weak h2 or few SNPs are imprecise.
- Results hold for the ancestry analysed.

## Related skills

`heritability-rg` (two-trait rg, h2), `sumstats-qc`, `interpretation-and-reporting`, `gwas-concepts`.

Cite Grotzinger et al. 2019 (GenomicSEM), Rosseel 2012 (lavaan) and the LDSC papers; the run
manifest lists them.
