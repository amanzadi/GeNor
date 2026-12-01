# Clumping into independent loci

## What it answers

`genor clump run` reduces the genome-wide significant variants of a trait to one **index variant
per independent locus**, using linkage disequilibrium (LD) from a 1000 Genomes reference panel
that matches the GWAS ancestry. The index variants are the starting point for fine-mapping,
gene mapping (`genor genes run`) and, with stricter settings, the instruments of
[Mendelian randomisation](mendelian-randomisation.md).

Clumping lists loci; it does not say which variant in a locus is causal (see
[fine-mapping](fine-mapping.md)) and it does not detect several independent signals inside one LD
window.

## Requirements

| Item | What it must contain |
|---|---|
| Input trait | A trait from [`genor sumstats load`](sumstats.md) with `variant_id`, `chromosome`, `base_pair_location`, `p_value`. For `--mode plink`, rsIDs in `variant_id`, on **GRCh37**, with a recorded **ancestry**. |
| LD panel | 1000 Genomes Phase 3 for the trait's ancestry (below). |
| Tool | PLINK 2 (`plink2`, alpha 7 of 2026-11-07, GPL-3), downloaded and checksum-pinned by GeNor. |

Install with `genor setup` (sizes are download / on disk, macOS arm64 build of PLINK 2; the panels
unpack to about five times their download size and are stored once however many components use
them):

| Ancestry | Component | Panel dataset | Download | On disk |
|---|---|---|---|---|
| EUR | `clump-eur` | `g1000-eur` | 277 MB | 1.5 GB |
| EAS | `clump-eas` | `g1000-eas` | 310 MB | 1.7 GB |
| AFR, AMR, SAS | `clump-afr`, `clump-amr`, `clump-sas` | `g1000-ieu` (one archive for all five populations) | 1.5 GB | 7.3 GB |

The EUR and EAS panels come from Zenodo record 10515792. The AFR, AMR and SAS panel is the MRC IEU
`1kg.v3` archive (autosomes, SNPs with MAF above 0.01 in each population). Other ancestries
(`MID`, `CSA`, `multi`, none recorded) have no panel: GeNor refuses or asks, and never falls back to
EUR. `--mode distance` needs no panel and no PLINK.

## How to run it

```bash
genor clump run TRAIT_DIR [--mode plink|distance] [--preset loci|mr] [--p1 P] [--r2 R2] [--kb KB] [--panel NAME] [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--mode` | `plink` | `plink`: LD clumping with PLINK 2 per chromosome. `distance`: keep the strongest variant in each window, with no LD. |
| `--preset` | `loci` | `loci`: p 5e-8, r2 0.1, 250 kb (independent signals for locus work). `mr`: p 5e-8, r2 0.001, 10,000 kb (the TwoSampleMR instrument settings). |
| `--p1` | preset | Index-variant P threshold. Variants are also required to pass it as secondary variants (PLINK `--clump-p2` is set to the same value). |
| `--r2` | preset | LD r-squared above which a variant is clumped into an index variant. |
| `--kb` | preset | Window in kb. |
| `--panel` | by ancestry | Name of the panel dataset (`genor refdata list`), for example `g1000-eur`. The ancestry and build checks still apply. |
| `--out`, `-o` | `genor_runs/clump_<trait dir>` | Run directory to write. |

MCP: `run_analysis("clump", {"trait": "runs/bmi", "mode": "plink", "preset": "loci", "out": "runs/clump"})`.
Install the panel with `setup(["clump-eur"], confirmed_by_user=true)` after the user agrees to the size.

### Worked example (distance mode)

PLINK 2 and the LD panels are not installed on the machine that produced the output below, so the
example uses `--mode distance`. LD clumping needs `genor setup clump-eur --yes` first and
otherwise stops with `refdata_missing` (the hint gives the exact command).

```bash
genor clump run runs/bmi --mode distance --out runs/clump
```

```json
{"status": "ok", "command": "clump", "run_dir": "runs/clump",
 "summary": {"mode": "distance", "preset": "loci", "p1": 5e-08, "r2": 0.1, "kb": 250, "n_index": 220,
             "top": [{"variant_id": "rs796513", "chr": "12", "pos": 70065626, "p": 1.698e-116},
                     {"variant_id": "rs7185682", "chr": "16", "pos": 21165220, "p": 1.447e-113}]},
 "warnings": [{"code": "distance_clumping", "severity": "serious",
               "message": "Distance-only pruning (250 kb window), no LD information. Index variants may still be in LD; results are approximate."}],
 "files": {"index_variants": "runs/clump/index_variants.tsv"}}
```

The example output of LD clumping against the EUR panel is not shown, because PLINK 2 and the panel
are not installed where this page was produced. The differences from distance mode are listed below.

## Inputs in detail

- **PLINK mode** selects the candidates (P below `--p1`), writes them per chromosome and calls
  `plink2 --bfile <panel> --clump ... --clump-p1 P --clump-p2 P --clump-r2 R2 --clump-kb KB`.
  Variants are matched to the panel **by rsID**. Variants missing from the panel cannot be
  clumped and are lost.
- **EUR and EAS panels** are stored per chromosome; the multi-population panel is one whole-genome
  file set per population, used with `--chr`, and holds autosomes only. Candidates on chromosomes
  without panel files (for example X) are skipped (`chromosome_not_in_panel`).
- **Distance mode** sorts candidates by P and keeps a variant unless an already kept variant on the
  same chromosome lies within `--kb`. It ignores LD completely, so two index variants can be in
  strong LD and one locus can be split in two. It is for when no panel exists, and it always raises
  the serious warning `distance_clumping`.

## Outputs in detail

| File | Contents |
|---|---|
| `index_variants.tsv` | One row per index variant, sorted by chromosome and position, with every column of the input trait: `variant_id`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `p_value`, `z`, `n`, and the optional columns. |
| `work/` | PLINK input, `.clumps` output and `plink.<chr>.log` per chromosome (PLINK mode). |
| `manifest.json`, `result.json` | Provenance, including the panel's SHA-256 and the PLINK 2 version. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `mode`, `preset`, `p1`, `r2`, `kb` | The settings used. |
| `n_index` | Number of index variants. |
| `panel`, `panel_population`, `plink2` | PLINK mode: panel dataset, the population used inside it, path to PLINK 2. |
| `n_candidates` | PLINK mode: variants with P below `--p1`. |
| `n_candidates_removed_by_clumping_or_absent_from_panel` | PLINK mode, only when above 0: candidates that are not index variants, either because they were clumped into one or because they are absent from the panel. The two cannot be told apart. |
| `top` | The 15 index variants with the smallest P: `variant_id`, `chr`, `pos`, `p`. |

## How to read the result

- Each row is a **locus**, named by its lead variant. The index variants are independent only to
  the extent of the LD panel and window; r2 0.1 within 250 kb is a locus definition, not proof of
  independent causal signals.
- Check how many index variants fall in the window you plan to fine-map. More than one means the
  single-causal-variant assumption of [fine-mapping](fine-mapping.md) is probably broken.
- A large `n_candidates_removed_by_clumping_or_absent_from_panel` with few index variants is normal
  for a polygenic trait (many significant variants per locus). A very large share absent from the
  panel points to an rsID or build problem.
- In the example, distance clumping gives 220 index variants for `BMI_sim`; with the MR preset
  (10 Mb window) the same trait gives 108 instruments, whereas the README and
  [Validation](../validation.md) quote 141 for LD clumping with PLINK. Distance pruning with a wide
  window removes real, LD-independent signals that sit close together.

## What to be aware of

**Decisions left to you.**

- Using `--mode distance` when no panel exists for the ancestry: it is approximate, label the result.
- Downloading the panel (sizes above).
- Which loci to follow up after clumping.
- For a `multi`-ancestry or ancestry-unknown trait, which ancestry to use (GeNor stops with exit
  code 3 and asks; to proceed, reload the trait with the `--ancestry` you decide on).

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `distance_clumping` | serious | Pruning by distance only; index variants may be in LD. Report results as approximate. |
| `chromosome_not_in_panel` | info | Candidates on chromosomes without panel files (for example X) were skipped. |

**Errors:** `refdata_missing` and `backend_missing` (install the component; the hint names it),
`no_ld_panel_for_ancestry`, `ancestry_mismatch` (`--panel` for another ancestry), `build_mismatch`
(trait not on GRCh37: lift it over first), `clump_needs_rsid` (use `--mode distance`, after asking,
or a file with rsIDs), `backend_failed` (PLINK exited with an error; the hint holds the log tail
and the log path), `refdata_corrupt`, `needs_user_decision`.

**Common mistakes.** Using `--preset loci` for MR instruments (use `mr`, or the MR command, which
applies it); clumping a GRCh38 trait against the GRCh37 panel; assuming ancestry from the name of
the consortium; reading index variants as causal variants.

## Validation

PLINK's clumping output is PLINK's own. GeNor's part (selecting candidates, running per chromosome,
choosing the panel, the build and ancestry checks, the distance fallback) is exercised by the
example run and by unit tests, but is not covered by a golden test against another tool. See
[Validation](../validation.md).

## References

- Chang CC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets.
  GigaScience 2015;4:7. doi:[10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)
- The 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature
  2015;526:68-74. doi:[10.1038/nature15393](https://doi.org/10.1038/nature15393)
- Elsworth B, et al. The MRC IEU OpenGWAS data infrastructure. bioRxiv 2020 (the AFR, AMR and SAS
  panel). doi:[10.1101/2020.08.10.244293](https://doi.org/10.1101/2020.08.10.244293)

See also: [Reference data and tools](../reference-data.md), [CLI reference](../cli.md).
