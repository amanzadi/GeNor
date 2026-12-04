# Reference data and external tools

Nothing is downloaded without a command. Methods that need missing data stop with
`refdata_missing` (or `backend_missing`) and the exact command to run; downloads over 100 MB need
`--yes`, so an agent has to ask you first. `genor doctor` shows what each missing piece blocks.

## Choosing what to install (`genor setup`)

```bash
genor setup                      # every component: what it enables, licences, download and disk size
genor setup ldsc clump-eur       # the total for that choice (shared items are counted once)
genor setup ldsc clump-eur --yes # install
```

| Component | Contains | Download | On disk |
|---|---|---|---|
| `ldsc` | `ldsc-ldscores-eur`, `ldsc-weights-eur` | 25 MB | 25 MB |
| `ldsc-eas` | `ldsc-ldscores-eas`, `ldsc-weights-eas` | 278 MB | 281 MB |
| `ldsc-afr`, `ldsc-amr`, `ldsc-sas` | `ldsc-panukb` (one archive for all three) | 77 MB | 78 MB |
| `ldsc-partitioned` | `ldsc-baselineld-eur`, `ldsc-frq-eur`, `ldsc-weights-eur` | 739 MB | 1.1 GB |
| `ldsc-cts` | `ldsc-baseline-eur`, `ldsc-weights-eur` (cell-type LD scores: you supply them) | 619 MB | 621 MB |
| `liftover` | both UCSC chain files | 1.4 MB | 1.4 MB |
| `clump-eur` | `plink2`, `g1000-eur` | 277 MB | 1.5 GB |
| `clump-eas` | `plink2`, `g1000-eas` | 310 MB | 1.7 GB |
| `clump-afr`, `clump-amr`, `clump-sas` | `plink2`, `g1000-ieu` (one archive for all three) | 1.5 GB | 7.3 GB |
| `cojo` | `gcta` (use with a `clump-*` panel of the GWAS ancestry; mtCOJO also with `ldsc` or `ldsc-eas`) | 4.2 MB (macOS arm64; 95 MB on Linux) | 9.5 MB (96 MB on Linux) |
| `r` | `micromamba`, `r` (R 4.5.3 + GenomicSEM in GeNor's own directories; use with `ldsc` or `ldsc-eas`) | 295 MB (macOS arm64; 335 MB on Linux) | 1.1 GB |
| `genes` | `gtex-v8-median-tpm`, `hpa-single-cell-type` | 22 MB | 149 MB |
| `pleio` | `pleiofdr-template`, `pleiofdr-ref-eur` (+ the pleioFDR Python package, installed by you) | 2.5 GB | 2.5 GB |
| `magma` | nothing GeNor may download: you install MAGMA and register it | - | - |

Sizes are binary units as GeNor prints them (1 MB = 1024 × 1024 bytes), macOS arm64 build of PLINK 2.
The 1000 Genomes panels are compressed archives that unpack to about five times their download
size; you need only the panel that matches your GWAS ancestry. Nothing is stored twice: PLINK 2
and each panel exist once, whichever components use them. The pleioFDR reference is a different
representation of 1000 Genomes EUR LD (a precomputed matrix on 9.5 million variants) that pleioFDR
requires in that form, so it cannot be shared with the PLINK panel.

European reference data is the default: `genor setup` offers the European components
(`"default": true`) and the ancestry-neutral ones. Components for other ancestries are listed under
`on_request` and installed only when you ask for one (`genor setup clump-afr`, for example). Analyses pick the panel
or LD scores from each trait's recorded `--ancestry` and refuse when none matches
(`no_ld_panel_for_ancestry`, `no_ldscores_for_ancestry`); they never fall back to EUR. AFR, AMR and
SAS clumping use the MRC IEU `1kg.v3` archive, which holds whole-genome PLINK files for all five
1000 Genomes super-populations (MAF > 0.01 per population, SNPs only, autosomes), so installing it
for one of them installs all. LD scores for EUR and EAS are 1000 Genomes; for AFR, AMR and SAS they
are the Pan-UKB scores, computed in-sample from UK Biobank participants (SAS uses the CSA scores,
with a serious warning); see [LDSC](methods/ldsc.md#requirements). GeNor has none for MID or
other ancestries.

## Reference datasets (`genor refdata list | fetch | remove`)

| Name | Download | Build | Ancestry | Used by | Source / licence |
|---|---|---|---|---|---|
| `ldsc-ldscores-eur` | 13 MB | GRCh37 | EUR | LDSC h2/rg | Zenodo 10515792, CC BY 4.0 |
| `ldsc-weights-eur` | 12 MB | GRCh37 | EUR | LDSC h2/rg | Zenodo 10515792, CC BY 4.0 |
| `g1000-eur` | 288 MB (1.6 GB on disk) | GRCh37 | EUR | clumping, COJO | Zenodo 10515792 (1000 Genomes, open) |
| `g1000-eas` | 323 MB (1.8 GB on disk) | GRCh37 | EAS | clumping, COJO | Zenodo 10515792 (1000 Genomes, open) |
| `ldsc-ldscores-eas` | 280 MB | GRCh37 | EAS | LDSC h2/rg (`baseL2` column of the S-LDSC baseline v1.2 EAS archive) | Zenodo 10515792, CC BY 4.0 |
| `ldsc-weights-eas` | 11 MB | GRCh37 | EAS | LDSC h2/rg | Zenodo 10515792, CC BY 4.0 |
| `ldsc-panukb` | 81 MB (82 MB on disk) | GRCh37 | AFR, AMR, CSA, EAS, EUR, MID (UK Biobank, in-sample) | LDSC h2/rg for AFR, AMR, SAS | Pan-UKB via Zenodo 10666891, CC BY 4.0; UK Biobank terms apply |
| `ldsc-baselineld-eur` | 676 MB (685 MB on disk) | GRCh37 | EUR | `ldsc partitioned` (baselineLD v2.2: LD scores, `.annot`, `M_5_50`) | Zenodo 10515792, CC BY 4.0 |
| `ldsc-frq-eur` | 86 MB (509 MB on disk) | GRCh37 | EUR | `ldsc partitioned` (1000G allele frequencies) | Zenodo 10515792, CC BY 4.0 |
| `ldsc-baseline-eur` | 636 MB (639 MB on disk) | GRCh37 | EUR | `ldsc cts` (baseline v1.2) | Zenodo 10515792, CC BY 4.0 |
| `g1000-ieu` | 1.57 GB (7.9 GB on disk) | GRCh37 | AFR, AMR, EAS, EUR, SAS | clumping (AFR, AMR, SAS), COJO | MRC IEU `1kg.v3` (1000 Genomes, open; no licence stated by IEU) |
| `chain-hg19-to-hg38` | 0.2 MB | — | — | liftover | UCSC |
| `chain-hg38-to-hg19` | 1.2 MB | — | — | liftover | UCSC |
| `pleiofdr-template` | 262 MB | GRCh37 | EUR | condFDR/conjFDR | precimed |
| `pleiofdr-ref-eur` | 2.4 GB | GRCh37 | EUR | condFDR/conjFDR | precimed |
| `gtex-v8-median-tpm` | 7 MB | - | - | `genor genes run` (tissue expression) | GTEx Portal, open access |
| `hpa-single-cell-type` | 16.3 MB (149 MB on disk) | - | - | `genor genes run` (cell-type expression) | Human Protein Atlas v25, CC BY 4.0 |

This table uses decimal units (1 MB = 1,000,000 bytes).

Every entry has a pinned SHA-256 in `src/genor/refdata/registry.toml`; downloads that do not
match are rejected. The pleioFDR files have no published checksum, so their pins are the hashes
GeNor's maintainers saw on 2026-11-25. The SHA-256 seen is recorded in each run's manifest.

## External tools (`genor backend list | install | add | remove`)

| Name | Mode | Platforms | Used by |
|---|---|---|---|
| `plink2` (alpha 7, 2026-11-07) | downloaded by GeNor, SHA-256 pinned | Linux x86-64 (AVX2 or generic), macOS arm64 / x86-64 | clumping |
| `gcta` (1.95.4) | downloaded, pinned | Linux x86-64, macOS arm64 | `genor cojo` (COJO, mtCOJO) |
| `smr` (1.4.3) | downloaded, pinned | Linux x86-64, macOS arm64 | (SMR, on hold: see the roadmap) |
| `micromamba` (2.10.0) | downloaded, pinned | Linux x86-64, macOS arm64 | builds the `r` environment |
| `r` (R 4.5.3, GenomicSEM @ da95d43) | conda environment from a lock file (each package SHA-256 pinned) + pinned GenomicSEM tarball | Linux x86-64, macOS arm64 | `genor gsem` |
| `magma` | user installs (licence forbids redistribution) | any | `genor magma` |
| `pleiofdr` | Python package, pinned git commit, Python ≥ 3.13 | any | `genor pleio` |

Resolution order: a path registered with `genor backend add`, then a binary GeNor downloaded,
then `PATH`.
