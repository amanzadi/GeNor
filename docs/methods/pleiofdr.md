# condFDR and conjFDR (pleioFDR)

## What it answers

The **conditional false discovery rate (condFDR)** asks whether a second, genetically related trait
can help find more loci for the first: SNPs that are associated with trait 2 are often enriched for
association with trait 1, and condFDR uses that to lower the threshold for those SNPs. The
**conjunctional FDR (conjFDR)** asks which loci are associated with **both** traits. It is useful
when the genetic correlation is near zero but the traits may still share loci with mixed effect
directions.

Do not use it for causal direction (see [Mendelian randomisation](mendelian-randomisation.md)) or to
show that two traits share one causal variant at a locus (see [colocalisation](colocalisation.md)).
Its reference is European only.

## Requirements

| Item | What it must contain |
|---|---|
| Input traits | Two genome-wide traits from [`genor sumstats load`](sumstats.md), both with ancestry `EUR`, with rsIDs in `variant_id`, `z` and `p_value`. Matching to the SNP template is by rsID; the build is not used. |
| Python | pleioFDR needs Python 3.13 or newer. |
| `pleiofdr` package | The pleioFDR Python port (espenhgn/pleiofdr, branch `python-port`, pinned commit `45e03b9`), installed by you. GeNor must run in an environment that can import it. |
| Reference data | `pleiofdr-template` (the 9,545,380-SNP template, 262 MB) and `pleiofdr-ref-eur` (a precomputed 1000 Genomes EUR LD matrix, 2.2 GiB). Both come with `genor setup pleio`: 2.5 GB download, 2.5 GB on disk. |
| Memory | About 12 GB of RAM when the reference is loaded. A killed job usually means out of memory. |

Run GeNor with the port added, for example:

```bash
uvx --python 3.13 \
  --with 'pleiofdr @ git+https://github.com/espenhgn/pleiofdr@45e03b9c98c48ce9ef1496c4173a5581b23a853d' \
  genor doctor
genor setup pleio --yes        # asks first: 2.5 GB; the package itself is a manual step
```

If you already have the pleioFDR files (for example on a cluster) pass them with `--template` and
`--ref-mat` instead of downloading.

## How to run it

```bash
genor pleio run TRAIT1_DIR TRAIT2_DIR [--stat condfdr|conjfdr] [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--stat` | `condfdr` | `condfdr`: trait 1 conditional on trait 2. `conjfdr`: loci shared by both. |
| `--fdr` | 0.01 (condFDR), 0.05 (conjFDR) | FDR threshold. |
| `--randprune-n` | 500 | Number of random LD-pruning iterations. |
| `--seed` | 1 | Random seed for the pruning. |
| `--keep-mhc` | off | Keep the MHC. By default chr6:25,119,106-33,854,733 (GRCh37) is excluded. |
| `--prepare-only` | off | Write the aligned MAT files and `config.txt` and stop; needs the template, not the reference or the package. |
| `--ref-mat`, `--template` | from refdata | Paths to an existing pleioFDR reference `.mat` and `9545380.ref` template. |
| `--out`, `-o` | `genor_runs/<stat>_<trait1 dir>_<trait2 dir>` | Run directory to write. |

MCP: `run_analysis("pleio", {"trait1": "runs/scz", "trait2": "runs/bip", "stat": "conjfdr", "out": "runs/conjfdr"})`,
then `job_status` and `job_result`: the run is long, so submit it as a job (CLI:
`genor job submit -- pleio run ...`). For condFDR in both directions, run twice with the traits swapped.

### Example

Not run here, and no example output is shown: the pleioFDR port needs Python 3.13, the 2.5 GB
reference data and about 12 GB of RAM, and none of these is installed where this page was written.
The command for the bundled example would be:

```bash
genor pleio run runs/bmi runs/mdd --stat condfdr --prepare-only --out runs/condfdr_prep
```

`--prepare-only` still needs the 262 MB template. The simulated example traits are not a meaningful
input for a biological result.

## Inputs in detail

GeNor aligns each trait to the template: for each of the 9,545,380 template SNPs it takes the
trait's `z` and `p_value`. Alleles are matched to the template's A1/A2: swapped alleles flip the
sign of z, strand complements are accepted, other mismatches are set to missing. It then writes,
for each trait, a MAT file with `logpvec` (-log10 P) and `zvec` (z signed to the template A1), and
a `config.txt` with the settings. The statistics, random pruning, locus definition, tables and plots
are pleioFDR's own code. The two traits must have different safe file names (non-alphanumeric
characters become `_`); otherwise the run stops with `pleio_same_trait_name`.

## Outputs in detail

Everything is in `<out>/pleiofdr/`:

| Path | Contents |
|---|---|
| `<trait>.mat` (two files) | The aligned inputs. |
| `config.txt` | The pleioFDR configuration GeNor wrote: reference and template paths, trait files and names, `stattype`, `fdrthresh`, `randprune_n`, `exclude_chr_pos`, `onscreen=false`, output directory. |
| `results/` | pleioFDR's result tables and plots. File names come from pleioFDR (not listed here: the example was not run). A `*_loci.csv` table is the locus table when present. |
| `../manifest.json`, `../result.json` | Provenance, including the template and reference SHA-256 and the package version. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `stattype`, `fdrthresh`, `randprune_n` | The settings used. |
| `matched` | SNPs of each trait matched to the template, by trait file name. Compare with the trait's `n_variants`. |
| `config` | Path to `config.txt`. |
| `prepared_only` | `true` with `--prepare-only`; no results follow. |
| `n_loci` | Number of loci pleioFDR reports. |
| `result_files` | File names in `results/`. |
| `loci_table` | Path to the `*_loci.csv` table, when written. |

## How to read the result

- **condFDR** per SNP is the posterior probability that the SNP is null for trait 1 given its P
  values in both traits. A condFDR below 0.01 is a conditional discovery for trait 1. Look at the
  conditional Q-Q plots in `results/`: a leftward shift of the trait 1 curves for stricter trait 2
  thresholds shows cross-trait enrichment. Without enrichment, condFDR adds little.
- **conjFDR** is the maximum of the two condFDRs, so it is conservative. Below 0.05, the SNP is
  associated with both traits. For each lead SNP check the sign of the two z scores: concordant
  and discordant loci are both common, and discordant loci are not an error.
- Loci that are new in condFDR are new only relative to that GWAS: check the GWAS Catalog or
  [Open Targets](lookups.md) before calling them novel.
- Shared loci are shared at the locus level, not necessarily the same causal variant.

## What to be aware of

**Decisions left to you.**

- Downloading 2.5 GB and having about 12 GB of RAM.
- Whether the two GWAS share participants or controls. Overlap can create apparent shared signal;
  GeNor applies no correction. The cross-trait intercept of [`ldsc rg`](ldsc.md) is evidence.
- Which trait is primary in condFDR, or whether both directions are wanted.
- Changing `--fdr` or keeping the MHC; report the thresholds used.
- Which shared loci to follow up (coloc, Open Targets).
- Non-EUR GWAS: the only reference is EUR. Stop rather than substitute.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `pleio_low_overlap` | serious | Fewer than 30% of the trait's variants matched the template: rsIDs missing or a non-dbSNP ID scheme. |
| `pleio_allele_mismatch` | info | Variants with alleles that do not match the template were set to missing. |
| `pleio_few_prunes` | warning | `--randprune-n` below 100; published analyses use at least 500. |
| `pleio_ref_not_downloaded` | info | `--prepare-only` without the reference: `config.txt` points to where it will be. |
| `pleio_mhc_not_in_template` | info | The template has no MHC variants, so no exclusion was applied. |

**Errors:** `refdata_missing` and `confirm_download` (fetch with `--yes` after asking),
`backend_missing` (the Python package is not importable), `pleio_needs_rsid`,
`pleio_same_trait_name` (reload one trait under another `--trait` name), `bad_param` (`--stat`),
`file_not_found` (a given `--template` or `--ref-mat`), `needs_user_decision` (ancestry unknown or
`multi`, exit code 3), `ancestry_mismatch` (not EUR).

**Known limits and common mistakes.** Other pleioFDR settings stay at the port's defaults; GeNor does
not expose them. Long-range LD regions other than the MHC (for example 8p23.1 or APOE) are not
excluded; say so if your field expects it. Samples with overlap, shared controls or very different
ancestries give artefacts. condFDR discoveries still need replication, and they depend on the
conditioning trait.

## Validation

The pleioFDR Python port is validated by its authors against the MATLAB version. GeNor's alignment
is checked by a round trip on the chr21 demo data: traits re-encoded with half of the alleles
swapped, aligned by GeNor, give result tables identical to pleioFDR run on the original MAT files
(`scripts/golden/pleio_roundtrip.py`). The end-to-end run has no automated test in the standard
suite, because the package, data and memory are not available in CI. See
[Validation](../validation.md).

## References

- Andreassen OA, et al. Improved detection of common variants associated with schizophrenia and
  bipolar disorder using pleiotropy-informed conditional false discovery rate. PLoS Genet
  2013;9:e1003455. doi:[10.1371/journal.pgen.1003455](https://doi.org/10.1371/journal.pgen.1003455)
- Smeland OB, et al. Discovery of shared genomic loci using the conditional false discovery rate
  approach. Hum Genet 2020;139:85-94.
  doi:[10.1007/s00439-019-02060-2](https://doi.org/10.1007/s00439-019-02060-2)

See also: [Reference data and tools](../reference-data.md), [CLI reference](../cli.md).
