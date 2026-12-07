<p align="center">
  <img src="https://raw.githubusercontent.com/amanzadi/GeNor/main/docs/assets/banner.svg" alt="GeNor: post-GWAS analysis from summary statistics, built for AI agents" width="100%">
</p>

<p align="center">
  <a href="https://github.com/amanzadi/GeNor/actions/workflows/ci.yml"><img src="https://github.com/amanzadi/GeNor/actions/workflows/ci.yml/badge.svg?branch=main" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0--or--later-blue" alt="License: GPL-3.0-or-later"></a>
  <img src="https://img.shields.io/badge/python-3.11%2B-3776AB?logo=python&logoColor=white" alt="Python 3.11+">
  <img src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey" alt="Platform: Linux | macOS">
  <img src="https://img.shields.io/badge/status-alpha-orange" alt="Status: alpha">
  <a href="https://amanzadi.github.io/GeNor/"><img src="https://img.shields.io/badge/docs-amanzadi.github.io%2FGeNor-0f766e" alt="Documentation"></a>
  <a href="docs/mcp.md"><img src="https://img.shields.io/badge/MCP-server-8A2BE2" alt="MCP server"></a>
  <a href="https://m8ven.ai/mcp/amanzadi-genor-kkydep?s=readme"><img src="https://m8ven.ai/badge/mcp/amanzadi-genor-kkydep?v=cbfa6d62b01eff14f2a2e859d50823f6" alt="M8ven Score"></a>
  <a href="https://docs.astral.sh/uv/"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/uv/main/assets/badge/v0.json" alt="uv"></a>
  <a href="https://docs.astral.sh/ruff/"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="Ruff"></a>
</p>

# GeNor

**Post-GWAS analysis from summary statistics, built for AI agents.**

GeNor lets Claude (and Codex, opencode, or you at a terminal) take GWAS summary statistics from
QC to genetic correlation, Mendelian randomisation, pleiotropy, fine-mapping, colocalisation and
gene-level follow-up, with a reproducible record of every step. It installs with nothing but
[uv](https://docs.astral.sh/uv/).

> [!IMPORTANT]
> GeNor is research software for academic use. It is not a medical device and must not be used
> for clinical decisions, diagnosis, or commercial services.

**Documentation:** <https://amanzadi.github.io/GeNor/>. Start with the [methods overview](https://amanzadi.github.io/GeNor/methods/): one page per method with requirements, inputs, outputs, how to read the result, warnings and references.

- **Summary statistics only.** GeNor refuses individual-level genotype data. You bring your own
  GWAS files; GeNor tells you where to find them (`genor sumstats sources`) but never downloads
  GWAS or handles tokens.
- **Agent-first.** Every command prints one JSON object with a short summary, structured
  warnings, and the questions the agent must put to you (ancestry, sample overlap, large
  downloads...). Bulk results go to files, not into the agent's context.
- **Guard rails in code.** Build and ancestry mismatches against an LD panel are errors;
  palindromic SNPs, allele flips, MHC, inflation and sample overlap are checked and reported.
- **Reproducible.** Each run writes `manifest.json`: input checksums, parameters, tool and data
  versions, warnings, and the citations to use.
- **Validated.** Native reimplementations are tested against the reference tools
  (TwoSampleMR, coloc, R `meta`, original LDSC). See [validation](docs/validation.md).

## Quick start

### Claude Code (recommended)

```text
/plugin marketplace add amanzadi/GeNor
/plugin install genor@genor
```

This installs the GeNor skills, the MCP server, slash commands (`/genor:pipeline`, `/genor:mr`,
`/genor:rg`, `/genor:doctor`, `/genor:setup`, `/genor:example`) and puts `genor` on Claude's PATH. Then ask, in a
folder with your files:

> Estimate the genetic correlation and causal effect of BMI on depression from `bmi.tsv.gz`
> and `mdd.tsv.gz`.

Claude checks the setup, asks you for what it cannot know (ancestry, case/control counts,
population prevalence, sample overlap, permission for downloads), runs the analyses and writes
a report.

### Claude Desktop, Codex, opencode

All use the same MCP server (`genor mcp`). Copy-paste configs: [docs/install.md](docs/install.md).

### Command line

```bash
uvx --from git+https://github.com/amanzadi/GeNor genor doctor      # until the PyPI release
# after release: uvx genor doctor   or   uv tool install genor
```

## A first run on the bundled example

GeNor ships a simulated GWAS pair (not real data): BMI_sim (quantitative, N = 300,000) and
MDD_sim (60,000 cases / 140,000 controls) on ~98,000 HapMap3 SNPs, with a planted causal
effect of 0.15 and a genetic correlation of 0.15.

```bash
genor example --out ex
genor sumstats load ex/bmi_sim.tsv.gz --trait BMI_sim --ancestry EUR --out runs/bmi
genor sumstats load ex/mdd_sim.tsv.gz --trait MDD_sim --ancestry EUR \
      --population-prevalence 0.15 --out runs/mdd
genor setup                                  # what can be installed: licences, download and disk sizes
genor setup ldsc clump-eur genes --yes       # LD scores, PLINK 2 + 1000G EUR, GTEx: 0.3 GB download, 1.5 GB on disk
genor ldsc rg runs/bmi runs/mdd --out runs/rg
genor mr run --exposure runs/bmi --outcome runs/mdd --overlap none --out runs/mr
genor clump run runs/bmi --out runs/clump
genor genes run --loci runs/clump --out runs/genes   # nearest genes, STRING network, enrichment, GTEx
genor report build runs/bmi runs/mdd runs/rg runs/mr runs/clump runs/genes --out report.md
```

Open `report.html`: one self-contained file with tabs for the overview (findings, what was not run), methods,
results, genes, an interactive gene network, pathways, tissues and cells, caveats and references, in
light and dark themes, and a Save as PDF button.
(For the simulated example the genes are placeholders, and the report says so.)

What comes back (truth in parentheses):

| | Estimate |
|---|---|
| LDSC rg | 0.142 (SE 0.032) (0.15) |
| MDD h2, liability scale | 0.092 |
| MR, IVW (141 instruments) | 0.136 (SE 0.018), OR 1.15 per unit (0.15) |
| Weighted median / weighted mode | 0.147 / 0.152 |
| Flags raised | heterogeneity, directional pleiotropy (3 pleiotropic instruments were planted) |

The MR run also writes scatter, forest, funnel and leave-one-out plots and a
[STROBE-MR](https://doi.org/10.1001/jama.2021.18236) checklist with the items GeNor can fill
from the run, the ones it can partly fill, and the ones only the authors can write.

## What is included

Each method links to its page on the documentation site.

| Method | What it gives you | How |
|---|---|---|
| [Loading, QC, liftover](https://amanzadi.github.io/GeNor/methods/sumstats/) | Load any common format (GWAS-VCF, PLINK 2, REGENIE, SAIGE, METAL, FinnGen), infer the build, QC, liftover, Manhattan/QQ | native |
| [Meta-analysis](https://amanzadi.github.io/GeNor/methods/meta-analysis/) | Fixed-effect IVW, DerSimonian-Laird random effects, Q, I², tau², sample-size weighted Z | native |
| [LDSC heritability and rg](https://amanzadi.github.io/GeNor/methods/ldsc/) | SNP heritability (observed and liability scale), genetic correlation, intercepts; partitioned h2 (baselineLD v2.2) and cell-type enrichment (LDSC-SEG), EUR | vendored LDSC code + Zenodo reference files (EUR, EAS; Pan-UKB for AFR, AMR, SAS) |
| [Clumping](https://amanzadi.github.io/GeNor/methods/clumping/) | Independent loci; MR instruments | PLINK 2 + 1000 Genomes (EUR, EAS, AFR, AMR, SAS); distance-only fallback |
| [Mendelian randomisation](https://amanzadi.github.io/GeNor/methods/mendelian-randomisation/) | IVW, MR-Egger, weighted median/mode, Steiger, plots, STROBE-MR checklist | native |
| [condFDR / conjFDR](https://amanzadi.github.io/GeNor/methods/pleiofdr/) | Conditional and shared loci for two traits | [pleioFDR Python port](https://github.com/espenhgn/pleiofdr/tree/python-port) (optional, Python ≥ 3.13) |
| [Planning (`genor plan`)](https://amanzadi.github.io/GeNor/methods/) | Reads the loaded traits, runs nothing, and lists what each analysis needs, what is blocked and which questions to put to you | native |
| [Fine-mapping](https://amanzadi.github.io/GeNor/methods/fine-mapping/) | Wakefield ABF posteriors and credible sets | native |
| [Fine-mapping with SuSiE-RSS](https://amanzadi.github.io/GeNor/methods/susie/) | Several signals per locus: PIPs and a credible set per signal, with LD from the 1000 Genomes panel | native, checked against susieR 0.14.2 |
| [COJO and mtCOJO](https://amanzadi.github.io/GeNor/methods/cojo/) | Independent signals with joint effects (COJO); effects adjusted for a covariate trait (mtCOJO) | GCTA (pinned binary) + 1000 Genomes |
| [Genomic SEM](https://amanzadi.github.io/GeNor/methods/genomic-sem/) | Multivariable LDSC and structural equation models (common genetic factor, your own lavaan model) | GenomicSEM in GeNor's own private R (`genor setup r`, opt-in; no system R) |
| [Colocalisation](https://amanzadi.github.io/GeNor/methods/colocalisation/) | coloc ABF, H0 to H4; coloc-SuSiE for loci with several signals | native, checked against coloc 5.2.3 |
| [MAGMA](https://amanzadi.github.io/GeNor/methods/magma/) | Gene, gene-set and gene-property analysis | MAGMA, installed by you (licence forbids bundling) |
| [Genes, networks, pathways, tissues](https://amanzadi.github.io/GeNor/methods/genes/) | Nearest gene per locus, STRING network, g:Profiler enrichment, GTEx and Human Protein Atlas expression | public APIs + GTEx and HPA tables |
| [eQTL Catalogue and gene mapping](https://amanzadi.github.io/GeNor/methods/qtl-and-gene-mapping/) | eQTL lookups, one gene's eQTLs as a trait for colocalisation, and per-locus gene evidence (nearest gene, coding consequence, Open Targets L2G, eQTL) | eQTL Catalogue (tabix over HTTPS), Ensembl VEP, Open Targets |
| [Database lookups](https://amanzadi.github.io/GeNor/methods/lookups/) | Open Targets (targets, diseases, credible sets, L2G, coloc), Ensembl VEP and genes in a region, STRING, g:Profiler | public APIs, no keys |
| [Reports and write-up](https://amanzadi.github.io/GeNor/methods/report/) | Markdown and a self-contained tabbed HTML report with warnings, decisions and references | native |

Not yet in GeNor: SMR/HEIDI (on hold), GTEx v10 summary statistics by region (a significant-eQTL lookup
exists), MR-PRESSO, MVMR,
LAVA, MiXeR, PRS weights. See the [roadmap](docs/roadmap.md).

## How agents use it

```
skills/   knowledge: when to use each method, defaults and why, failure signatures,
          and the points where the agent must stop and ask you
genor     CLI: every command takes --json, writes a run directory, exits 0 / 2 (fixable error) /
          3 (needs your decision)
genor mcp MCP server (~25 tools): the same commands for clients without a shell;
          long analyses return a job id to poll
```

Skills: `genor` (start here), `sumstats-qc`, `meta-analysis`, `heritability-rg`,
`mendelian-randomisation`, `pleiotropy-condfdr`, `fine-mapping`, `colocalisation`,
`gene-pathway-celltype`, `open-targets-triage`, `interpretation-and-reporting`, `gwas-concepts`.
Install them for other agents with `genor skills install --agent codex|opencode|claude`.

## Documentation

Browse the docs at **<https://amanzadi.github.io/GeNor/>**, or read them here:

- [Installation for each agent](docs/install.md)
- [CLI reference](docs/cli.md) and [MCP tools](docs/mcp.md)
- [Methods: one page per method](https://amanzadi.github.io/GeNor/methods/) ([source](docs/methods/index.md)), [defaults](docs/methods/defaults.md), [validation](docs/validation.md)
- [Reference data and external tools](docs/reference-data.md)
- [Where to find GWAS summary statistics](docs/data-sources.md)
- [Architecture](docs/architecture.md), [roadmap](docs/roadmap.md), [contributing](CONTRIBUTING.md)

## Platforms

Linux and macOS (x86-64 and Apple silicon). On Windows, use WSL. Python ≥ 3.11 (uv installs it
for you); condFDR/conjFDR needs Python ≥ 3.13.

## Citing

Cite GeNor (see [CITATION.cff](CITATION.cff)) **and** the methods and data you used. Every run's
`manifest.json` lists the citations for that run, and `genor report build` prints them.

## Licence

GPL-3.0-or-later (GeNor vendors GPL-3 LDSC code). Reference data and external tools keep their
own licences, listed in `genor refdata list` and `genor backend list`. Some resources are
non-commercial; GeNor is intended for academic research.
