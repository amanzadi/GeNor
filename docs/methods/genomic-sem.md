# Genomic SEM

Both commands run GenomicSEM (Grotzinger et al. 2019, GPL-3) at a pinned commit in **GeNor's own
private R**, which `genor setup r --yes` installs. GeNor's core stays R-free; nothing uses a system R.

## What it answers

**`genor gsem ldsc`** estimates, for two or more traits at once, the genetic covariance matrix **S**
(heritabilities on the diagonal, genetic covariances off it) and **V**, the sampling covariance of
every element of S. V carries the dependence between estimates that sample overlap creates, so
models fitted to S get correct standard errors without knowing the overlap.

**`genor gsem model`** fits a structural equation model to S: one common factor (`--common-factor`)
or any lavaan model you write (`--model FILE`). It asks *can the genetic covariance of these traits be
described by this structure?* and returns loadings, residual variances and fit statistics.

## The private R

| Item | Value |
|---|---|
| What | micromamba 2.10.0 (BSD-3-Clause) creates a conda-forge environment from a lock file shipped with GeNor (every package URL with its SHA-256, which micromamba verifies), then installs GenomicSEM 0.0.5 at commit `da95d43` from its GitHub tarball (SHA-256 pinned). R 4.5.3, lavaan 0.6-21. |
| Download | 279 MB on macOS arm64, 316 MB on Linux x86-64 (plus micromamba, 16 or 19 MB) |
| On disk | about 1.1 GB |
| Where | `<data dir>/r/env`; on macOS `~/Library/Caches/genor/r/env`, because R cannot run from a path with a space (`~/Library/Application Support`). micromamba goes to `<data dir>/bin/micromamba/`. |
| Isolation | Your R, conda and mamba settings are ignored: `CONDA_*`, `MAMBA_*`, `R_*` variables are removed, `--no-rc` and `Rscript --vanilla` are used, and the user library and profile point at a missing path. |
| Licences | R: GPL-2 or GPL-3; GenomicSEM: GPL-3; each conda-forge package under its own licence. `genor setup r` shows them before it downloads anything. |
| Upgrades | A new GeNor with a new lock file makes the old environment stale: `genor doctor` shows R as missing and `genor setup r --yes` rebuilds it. An interrupted install is also rebuilt. |
| Removal | `rm -rf ~/Library/Caches/genor/r` on macOS (`<data dir>/r` on Linux) and `genor backend remove micromamba`. |

Two pins differ from conda-forge's newest: lavaan below 0.7 (0.7 rejects GenomicSEM's DWLS call, so
`commonfactor` fails) and mgsub below 2 (the macOS build of mgsub 2.0.0 contains a Linux library).
GenomicSEM lists `simsalapar` as a dependency, which conda-forge does not have and GenomicSEM never
calls; GeNor removes it from the package description before installing.

## Requirements

| Item | What it must contain |
|---|---|
| Traits | Two or more trait directories from [`genor sumstats load`](sumstats.md), with Z (or beta and SE), N and rsIDs; one ancestry and one build. Three or more for a common factor. |
| LD scores | EUR or EAS (`genor setup ldsc` / `ldsc-eas`). No other ancestry is substituted. |
| Binary traits | Population prevalence from the load (`--population-prevalence`); GeNor asks if it is missing. |
| R | `genor setup r --yes`. |

## How to run it

```bash
genor gsem ldsc TRAIT_DIR TRAIT_DIR [TRAIT_DIR ...] [--out DIR]
genor gsem model LDSC_RUN --common-factor [--estimation DWLS|ML] [--out DIR]
genor gsem model LDSC_RUN --model model.lavaan [--estimation DWLS|ML] [--out DIR]
```

The model file is lavaan syntax naming traits by their trait names, for example

```
F1 =~ NA*BMI + WHR + T2D
F1 ~~ 1*F1
WHR ~~ a*WHR
a > .001
```

GeNor checks that every name is a trait of the `gsem ldsc` run or a factor defined with `=~` before
starting R. MCP: `run_analysis("gsem.ldsc", {"traits": ["runs/bmi", "runs/whr", "runs/t2d"]})` and
`run_analysis("gsem.model", {"ldsc_run": "runs/gsem", "common_factor": true})`.

## Defaults and why

| Setting | Value | Why |
|---|---|---|
| Munging | as `genor ldsc` (HapMap3 SNPs of the LD scores, alleles aligned to one trait) | GenomicSEM flips a Z only when A1 differs, so all traits are written with the same allele coding. |
| LD scores and weights | separate files (`sep_weights = TRUE`) | GeNor's reference has separate LD scores and regression weights, as `genor ldsc` uses them. |
| Standardised output | `stand = TRUE` | Gives the genetic correlations (S_Stand) and their SEs. |
| Sample prevalence | cases / (cases + controls) if N is the total; 0.5 if N is the sum of effective N | GenomicSEM's guidance. GeNor compares the trait's N with both; when it matches neither it uses cases / total and warns (`gsem_n_definition_ambiguous`). |
| Estimation | DWLS | GenomicSEM's default; ML on request. |
| Identification | `commonfactor`: factor variance fixed to 1; user model: lavaan's default (first loading fixed to 1) unless you write otherwise | GenomicSEM's defaults. |
| Weak h2 | warn when h2 z < 4 | GenomicSEM gives no threshold; z > 4 is the cut-off of Bulik-Sullivan et al. 2015 used by `genor ldsc` too. |

GenomicSEM's ldsc has no two-step intercept estimation and drops SNPs with χ² above
max(0.001 × max N, 80), so its h2 differs slightly from `genor ldsc h2` (see Validation).

## Outputs

`gsem ldsc`:

| File | Contents |
|---|---|
| `S.tsv`, `V.tsv`, `I.tsv` | Genetic covariance matrix, its sampling covariance (rows and columns labelled `A~~B`), LDSC intercepts (cross-trait intercepts off the diagonal). |
| `h2.tsv` | Per trait: h2, SE, z, intercept, scale (liability for binary traits with prevalences), the prevalences and how the sample prevalence was chosen. |
| `rg.tsv` | Per pair: genetic covariance and SE, cross-trait intercept, rg, SE, z, p. |
| `ldsc.rds` | GenomicSEM's covstruc object, the input of `gsem model` (readable in any R with `readRDS`). |
| `work/` | Munged inputs, the LD-score directories, GenomicSEM's log. |

`gsem model`: `parameters.tsv` (lhs, op, rhs, est, se, std_est, std_se, p), `fit.json` and
`fit.tsv` (χ², df, p, AIC, CFI, SRMR), `model.lavaan` (the model fitted).

## How to read the result

- High rg between all traits is what a common factor needs; a factor over weakly correlated traits
  has loadings near zero for some of them.
- A model with as many parameters as S has elements (three traits, one factor) is **saturated**:
  df = 0 and the fit statistics say nothing (`gsem_saturated`).
- A standardised loading above 1 or a negative residual variance is a Heywood case: fix the residual
  above zero (`a > .001` as above) or drop the trait.
- A factor is a statistical summary of shared genetic covariance, not a biological or causal entity.

## What to be aware of

**Decisions left to you.** Which traits to model together; the model; prevalences of binary traits;
whether a trait with weak h2 should stay in.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `gsem_h2_weak` | warning | A trait's h2 z is below 4; its covariances and loading are imprecise. |
| `gsem_s_not_positive_definite` | warning | S has a non-positive eigenvalue; GenomicSEM smooths it before fitting. |
| `gsem_sample_overlap` | info | A cross-trait intercept above 0.1 suggests overlapping samples; V accounts for it. |
| `gsem_n_definition_ambiguous` | serious | N matches neither cases + controls nor effective N; sample prevalence set to cases / total. Reload with the right N or confirm. |
| `gsem_s_smoothed`, `gsem_v_smoothed` | warning (serious if the largest change in S exceeds 0.025) | GenomicSEM smoothed S or V before fitting. |
| `gsem_heywood` | serious | Negative residual variance or standardised loading above 1. |
| `gsem_not_converged` | serious | lavaan did not converge; results are not usable. |
| `gsem_residual_bound` | warning | The model first failed to converge and GenomicSEM refitted it with residual variances bounded at 0; check for a residual at 0. |
| `gsem_saturated` | info | df = 0; fit cannot be tested. |
| `gsem_lavaan_warning` | warning | Any other lavaan or GenomicSEM warning, quoted. |

**Errors**

| Code | Meaning and fix |
|---|---|
| `bad_param` | Fewer than two traits, or both or neither of `--common-factor` / `--model`, or an unknown estimation. |
| `gsem_bad_trait_name` | Trait names must be distinct and lavaan-safe (letter first, then letters, digits, `_`). Reload with another name. |
| `gsem_unknown_names` | The model names something that is neither a trait of the run nor a factor. |
| `gsem_model_not_identified` | A common factor needs three traits; or lavaan reported the model as not identified. |
| `gsem_not_ldsc_run` | `LDSC_RUN` is not the output of `genor gsem ldsc`. |
| `gsem_negative_h2` | A trait's h2 is negative; GenomicSEM cannot standardise. Drop the trait. |
| `gsem_failed` | R stopped; the hint has the last lines of the log and its path. |
| `no_ldscores_for_ancestry`, `ancestry_mismatch`, `build_mismatch` | Only EUR and EAS; all traits must share ancestry and build. |
| `backend_missing` | `genor setup r --yes`. |
| `r_path_has_space` | The R environment would sit under a path with a space; set `GENOR_HOME` to one without. |
| `needs_user_decision` | A binary trait has no population prevalence: ask the user, then reload with `--population-prevalence`. |

## Validation

GenomicSEM is run, not reimplemented. Fast tests use a fake `Rscript` for GeNor's part (job files,
allele alignment, parsing, manifests, refusals) and a fake micromamba for the installer. A slow test
(`tests/test_gsem_slow.py`, `GENOR_TEST_HOME` with `r` and `ldsc`) runs the real R on three EUR traits
and compares with `genor ldsc rg`. See [Validation](../validation.md).

## References

- Grotzinger AD, et al. Genomic structural equation modelling provides insights into the multivariate
  genetic architecture of complex traits. Nat Hum Behav 2019;3:513-525.
  doi:[10.1038/s41562-019-0566-x](https://doi.org/10.1038/s41562-019-0566-x)
- Rosseel Y. lavaan: an R package for structural equation modeling. J Stat Softw 2012;48(2):1-36.
  doi:[10.18637/jss.v048.i02](https://doi.org/10.18637/jss.v048.i02)
- Bulik-Sullivan B, et al. An atlas of genetic correlations across human diseases and traits.
  Nat Genet 2015;47:1236-1241. doi:[10.1038/ng.3406](https://doi.org/10.1038/ng.3406)

See also: [LDSC](ldsc.md), [CLI reference](../cli.md).
