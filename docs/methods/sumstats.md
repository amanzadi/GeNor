# Loading, QC and liftover of summary statistics

## What it answers

`genor sumstats load` turns a GWAS summary statistics file in almost any common format into one
standard table, checks it, and records what it found: the genome build, the effect scale, the
sample size, the amount of inflation and every row it removed. `genor sumstats liftover` moves a
loaded trait to the other genome build.

Every other GeNor command takes the **trait directory** this step writes, never the raw file. Do
not use it to repair a file whose effect allele you do not know: GeNor cannot tell you which allele
is the effect allele, and a wrong choice flips every sign without raising an error.

## Requirements

| Item | What it must contain |
|---|---|
| Input file | Delimited text (tab, comma, whitespace, `;` or `\|`; `.gz`, `.bgz`, `.bz2`, `.xz` or a `.zip` with one file), Parquet, or a single-trait GWAS-VCF. `.zst` is refused. |
| Alleles | An effect allele and an other allele. |
| Effect | `beta` with `standard_error`, or an odds ratio with its SE, or `beta` with `p_value`, or a Z score. Only the first two can be used for Mendelian randomisation. |
| P-value | Optional if Z or beta/SE exist. |
| Position | `chromosome` and `base_pair_location` for build inference, liftover, clumping and plots. |
| rsIDs | Needed later by clumping, LDSC (otherwise positions must be GRCh37), pleioFDR and MAGMA. |
| Sample size | `n`, or `n_cases` and `n_controls`; or give `--n` / `--n-cases` / `--n-controls`. |
| Allele frequency | Optional, but without it the MAF filter is skipped and palindromic SNPs cannot be resolved later. |
| Facts only you can give | Ancestry, and for a binary trait the population prevalence. |

The file must be summary statistics. Individual-level genotype files (`.bed`, `.pgen`, `.bgen`,
`.ped` and similar, or a VCF with per-sample genotypes) are refused with `individual_level_refused`.

Loading needs no reference data. Liftover needs the two UCSC chain files, installed by the
`liftover` component of `genor setup` (1.4 MB download, 1.4 MB on disk). The build inference uses a
table of about 4,000 marker SNPs shipped with GeNor.

## How to run it

```bash
genor sumstats load FILE --trait NAME [options]
genor sumstats liftover TRAIT_DIR --to GRCh37|GRCh38 [--out DIR]
genor sumstats sources [NAME]        # where to download GWAS; GeNor never downloads them
```

### `sumstats load` options

| Option | Default | Meaning |
|---|---|---|
| `--trait` | required | Short trait name, used in all later output. |
| `--out`, `-o` | `genor_runs/<trait>` | Run directory to write. |
| `--build` | inferred | `GRCh37` or `GRCh38` (also `hg19`, `hg38`, `b37`, `b38`). |
| `--ancestry` | none | `EUR`, `EAS`, `AFR`, `AMR`, `SAS`, `MID`, `CSA` or `multi`. The value is upper-cased but not checked against this list. |
| `--n` | from file | Total sample size. Replaces any per-variant N column (`n_overridden`). |
| `--n-cases`, `--n-controls` | from file | Case and control counts. Their presence makes the trait binary; their sum becomes N if `--n` is absent. |
| `--population-prevalence` | none | Prevalence in the population (not the case fraction). Used for liability-scale h2. |
| `--effect-type` | detected | `beta` or `or`. Use it to answer the question GeNor asks when a beta column looks like odds ratios. |
| `--col canonical=FILECOL` | none | Override one column; repeatable. Canonical names: `variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `odds_ratio`, `standard_error`, `p_value`, `neg_log10_p`, `z`, `n`, `n_cases`, `n_controls`, `effect_allele_frequency`, `info`. |
| `--maf` | 0.01 | Minimum minor allele frequency (only if a frequency column exists). |
| `--info` | 0.8 | Minimum imputation INFO (only if the column exists). |
| `--drop-mhc` | off | Remove chr6:25-34 Mb. By default the MHC is kept and counted. |
| `--allow-large-loss` | off | Continue when QC removes 90% or more of the variants. |
| `--plots / --no-plots` | plots on | Write `manhattan.png` and `qq.png`. |

### `sumstats liftover` options

| Option | Default | Meaning |
|---|---|---|
| `TRAIT_DIR` | required | A trait directory written by `sumstats load` (or `meta run`). |
| `--to` | required | Target build, `GRCh37` or `GRCh38`. |
| `--out`, `-o` | `genor_runs/<trait dir name>_<build>` | Run directory to write. |

### MCP equivalent

| CLI | MCP |
|---|---|
| `sumstats load` | `sumstats_load(file, trait, out, build, ancestry, n, n_cases, n_controls, population_prevalence, effect_type, columns={"effect_allele": "A1"}, maf, info, drop_mhc, allow_large_loss)` |
| `--no-plots` | not a parameter of `sumstats_load`; use `run_analysis("sumstats.load", {..., "plots": false})` |
| `sumstats liftover` | `run_analysis("sumstats.liftover", {"trait": ..., "to": "GRCh37", "out": ...})` after `refdata_fetch` or `setup(["liftover"], confirmed_by_user=true)` |
| `sumstats sources` | `sumstats_sources(name)` |

### Worked example (bundled data)

```bash
genor example --out ex
genor sumstats load ex/bmi_sim.tsv.gz --trait BMI_sim --ancestry EUR --out runs/bmi
genor sumstats load ex/mdd_sim.tsv.gz --trait MDD_sim --ancestry EUR \
      --population-prevalence 0.15 --out runs/mdd
genor setup liftover --yes
genor sumstats liftover runs/bmi --to GRCh38 --out runs/bmi38
```

Result for `MDD_sim` (abridged from a real run):

```json
{"status": "ok", "command": "sumstats.load", "run_dir": "runs/mdd",
 "summary": {"trait": "MDD_sim", "n_variants": 97811, "build": "GRCh37", "build_inferred": true,
   "ancestry": "EUR", "n": 200000.0, "n_cases": 60000.0, "n_controls": 140000.0,
   "trait_type": "binary", "lambda_gc": 1.2242, "mean_chi2": 1.2599, "n_genome_wide_sig": 10,
   "qc": {"n_input": 97836, "removed": {"bad_p": 10, "bad_se": 15, "...": 0},
          "flags": {"non_snv": 0, "palindromic": 1, "palindromic_ambiguous_freq": 0, "mhc": 0},
          "n_output": 97811, "lambda_1000": 1.0027, "min_p": 5.809e-23}},
 "warnings": [{"code": "build_inferred", "severity": "info",
               "message": "Genome build inferred as GRCh37."}]}
```

The liftover of `BMI_sim` to GRCh38 mapped 97,723 variants and left 113 unmapped.

## Inputs in detail

- **Column detection.** Header names are lower-cased and stripped to letters and digits, then
  matched against about 150 aliases (`P-value`, `p_value` and `PVALUE` are the same). The first
  header that matches a canonical name wins. `summary.columns_detected` lists the mapping
  (file column to canonical name); read it every time.
- **Recognised formats.** PLINK 2 `.glm` (A1 is the effect allele; the other allele is whichever of
  REF/ALT is not A1), REGENIE (`ALLELE1` is the effect allele), SAIGE (`Allele2` is the effect
  allele when an `AF_Allele2` or `AC_Allele2` column exists), BOLT-LMM, METAL, FinnGen, GWAS Catalog
  harmonised files, and GWAS-VCF with FORMAT fields `ES`, `SE`, `LP`, `AF`, `SS`, `ID` (ALT is the
  effect allele; multi-allelic rows are skipped). A multi-trait GWAS-VCF is refused
  (`gwas_vcf_multi`).
- **Chromosome codes.** `X`, `Y`, `XY`, `MT` become 23, 24, 25, 26; a `chr` prefix is removed.
- **Variant IDs** such as `1:12345:A:G` supply chromosome and position when those columns are
  missing; with no allele columns either, the alleles are read as REF:ALT with ALT as effect allele
  (`alleles_from_id`, serious: check the provider's README).
- **Build.** If `--build` is not given, GeNor compares the file's positions with the marker table
  (by rsID when at least 50 match, else by `chr:pos`) and accepts a build when more than half the
  markers agree with it and at least three times as many as with the other build. Sparse files
  that match fewer than half the markers are accepted when over 5% match one build and at least
  five times as many as the other. A header such as `Position_hg19` gives a hint when positions
  cannot decide.

## Outputs in detail

Files in the run directory:

| File | Contents |
|---|---|
| `sumstats.parquet` | The standardised, QC'd table: the columns below that the input could supply. |
| `sumstats.json` | Trait metadata: `trait`, `build`, `ancestry`, `n`, `n_cases`, `n_controls`, `trait_type`, `sample_prevalence`, `population_prevalence`, `source`, `source_sha256`, `columns`, `effect_type`, `build_inferred`, `n_variants`, `qc`. |
| `manhattan.png`, `qq.png` | Plots (not written with `--no-plots`, or if no variant is left). `manhattan.png` needs a chromosome column. |
| `manifest.json`, `result.json` | Provenance (inputs with SHA-256, parameters, warnings, decisions, citations) and the short result printed by the command. |

`sumstats.parquet` columns:

| Column | Meaning |
|---|---|
| `variant_id` | As in the file (usually an rsID). |
| `chromosome`, `base_pair_location` | Chromosome as text (`1`-`22`, `23` = X) and 1-based position. |
| `effect_allele`, `other_allele` | Upper-case alleles. All effect sizes refer to the effect allele. |
| `beta`, `standard_error` | Effect and its SE. Odds ratios are converted to log-odds (`beta = ln OR`). |
| `p_value` | As in the file, or derived from Z. P values of exactly 0 are set to `1e-300`. |
| `z` | `beta / standard_error`. |
| `n` | Per-variant or trait-level sample size. |
| `effect_allele_frequency`, `info` | Only if present in the input. |
| `n_cases`, `n_controls` | Only for case-control input. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `trait`, `n_variants` | Trait name and variants left after QC. |
| `build`, `build_inferred` | Genome build and whether GeNor inferred it (`false` if you gave it). |
| `ancestry`, `n`, `n_cases`, `n_controls` | As recorded. `n` is the median per-variant N. |
| `trait_type` | `binary` if case counts or odds ratios were present, else `quantitative`. |
| `lambda_gc` | Genomic inflation factor: median chi-squared of the P values divided by 0.455 (the median of a 1-df chi-squared distribution). |
| `mean_chi2` | Mean of Z squared. |
| `n_genome_wide_sig` | Variants with P < 5e-8. |
| `columns_detected` | File column to canonical name. |
| `qc.n_input`, `qc.n_output` | Rows read and rows kept. |
| `qc.removed` | Rows removed per reason, each row counted once under the first reason that removed it: `bad_p`, `bad_beta`, `bad_se`, `bad_alleles`, `bad_eaf`, `maf_lt_<maf>`, `info_lt_<info>`, `bad_chromosome`, `duplicates`, and `mhc` with `--drop-mhc`. |
| `qc.flags` | Counted, not removed: `non_snv`, `palindromic`, `palindromic_ambiguous_freq` (palindromic with frequency 0.4-0.6), `mhc`. |
| `qc.lambda_1000` | Inflation rescaled to 1,000 samples (or 1,000 cases and 1,000 controls), so GWAS of different sizes can be compared. |
| `qc.n_median`, `qc.min_p` | Median N and smallest P. |
| `qc.large_loss` | `true` when more than half the variants were removed. |

The liftover run writes `sumstats.parquet` and `sumstats.json` for the lifted trait (same columns,
positions replaced) and a `summary` with `from`, `to`, `n_mapped`, `n_unmapped`.

## How to read the result

- **`lambda_gc`** rises with sample size and polygenicity. Values of 1.2-1.5 are common in large,
  well-run GWAS (the simulated BMI trait has 2.0 by design). To judge confounding use the LDSC
  intercept, not lambda: see [LDSC](ldsc.md). Below 0.9 usually means the file was already
  GC-corrected or is a list of top hits.
- **`lambda_1000`** near 1 means the inflation is what you would expect from a polygenic trait at
  that size.
- **`mean_chi2`** below 1.02 leaves too little signal for LDSC.
- **Effect scale.** `beta` is per allele, in the units of the original analysis (SD for an
  inverse-normal transformed trait, raw units otherwise) or log-odds for binary traits. Exponentiate
  to get an odds ratio.
- **Palindromic SNPs** (A/T and C/G) are kept. They are resolved later by allele frequency; those
  with frequency near 0.5 are dropped in harmonisation.

## What to be aware of

**Decisions left to you.** GeNor never guesses these and returns them in `ask_user` or stops with
exit code 3:

- Ancestry (`--ancestry`); it chooses the LD reference in later steps.
- Genome build, when it cannot be inferred or disagrees with the positions.
- Sample size, or case and control counts, when the file has none.
- Population prevalence of a binary trait.
- Whether an always-positive `beta` column is an odds ratio (`--effect-type or|beta`).
- Whether a large loss of variants is expected.
- For an effective sample size (Neff, common in PGC files): LDSC needs a sample prevalence of 0.5, so
  confirm before giving `--n-cases` and `--n-controls` as Neff/2 each.

**Warnings the load can raise**

| Code | Severity | Meaning and action |
|---|---|---|
| `build_inferred` | info | Build inferred from positions; the `details` give the fraction of markers matching each build. |
| `build_from_header` | warning | Build taken from a column name; positions could not confirm it. Check it. |
| `build_unknown` | serious | Build could not be inferred. Pass `--build`. |
| `build_conflict` | serious | `--build` or a header disagrees with the positions. Resolve before any LD-based step. |
| `ancestry_unknown` | warning | No `--ancestry`; LD-based commands will ask. |
| `n_missing` | serious | No sample size found. Pass `--n` or case and control counts. |
| `n_overridden` | warning | `--n` replaced the file's N column. |
| `position_column_missing` | serious | Chromosome or position not detected; map it with `--col`. |
| `position_from_id`, `alleles_from_id` | info, serious | Position or alleles parsed from the variant ID. Check against the README. |
| `column_note` | info | Format note, for example that `A1` is assumed to be the effect allele. |
| `or_to_logor` | info | An odds-ratio column was converted to log-odds. |
| `nonpositive_or` | warning | Odds ratios of 0 or below were set to missing. |
| `z_recomputed` | info | The file's Z column was ignored; Z = beta/SE. |
| `se_from_p` | warning | SE derived from beta and P because the file has no SE. |
| `p_from_z` | info | P computed from Z. |
| `p_z_inconsistent` | serious | P and beta/SE disagree for more than 20% of variants: SE on another scale, or P GC-corrected. |
| `p_underflow` | warning | P values that read as 0 were set to 1e-300. Z keeps the full signal. |
| `no_eaf` | warning | No frequency column: MAF filter skipped, palindromic SNPs will be dropped when harmonised. |
| `qc_removed_many` | serious | 30-50% of variants removed. Check column mapping and the MAF/INFO scales. |
| `qc_large_loss` | serious | More than 50% removed; adds an `ask_user` question. Also raised when `--allow-large-loss` overrides the error. |
| `inflation_high` | warning | lambda_GC above 1.3. |
| `deflation` | serious | lambda_GC below 0.9. |
| `few_variants` | warning | Fewer than 50,000 variants: not genome-wide. |
| `mhc_present` | info | Variants in chr6:25-34 Mb (the same interval is used for both builds). |
| `liftover_many_unmapped` | warning | More than 5% of variants did not lift over. |

**Errors** (exit code 2 unless noted): `individual_level_refused`, `gwas_vcf_multi`,
`vcf_not_gwas_vcf`, `columns_not_detected`, `bad_column_override`, `no_signed_statistic`,
`qc_most_variants_lost` (90% or more removed; the hint names the largest reason),
`unsupported_compression`, `zip_multiple_members`, `empty_file`, `file_not_found`, `bad_build`,
`bad_param` (`--col` without `=`), `nothing_to_do` (already on the target build),
`refdata_missing` (chain file not installed), and `needs_user_decision` (exit code 3).

**Known limits and common mistakes**

- A wrong effect allele is the silent failure. Compare `columns_detected` with the provider's README.
- Liftover moves positions only. It drops variants that fall outside aligned blocks, map to another
  chromosome or map to the reverse strand, and it does not change alleles. It handles SNP positions,
  not intervals.
- A non-genome-wide file (a list of hits) loads, but LDSC, condFDR and MAGMA need all variants.
- Hg18 / GRCh36 is not supported; lift it to GRCh37 outside GeNor first.

## Validation

Unit tests cover each input format, the refusal of individual-level data, build inference, the QC
counts and the effect-size conversions (`tests/test_sumstats.py`, `tests/test_audit_methods.py`).
Liftover is tested on a synthetic chain file; it has not been compared with the UCSC `liftOver`
binary. Allele harmonisation (used by MR and other steps) follows TwoSampleMR's `action = 2`; its
use inside MR is covered by the TwoSampleMR comparison in [Validation](../validation.md).

## References

- Hayhurst J, et al. A community driven GWAS summary statistics standard (GWAS-SSF). bioRxiv 2022.
  doi:[10.1101/2022.07.15.500230](https://doi.org/10.1101/2022.07.15.500230)
- Hinrichs AS, et al. The UCSC Genome Browser Database: update 2006. Nucleic Acids Res
  2006;34:D590-D598 (chain files).
  doi:[10.1093/nar/gkj144](https://doi.org/10.1093/nar/gkj144)

See also: [CLI reference](../cli.md), [MCP tools](../mcp.md), [where to find GWAS](../data-sources.md).
