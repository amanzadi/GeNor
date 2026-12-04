# Methods

One page per method, in the order a typical project uses them. Each page has the same layout: what
the method answers, requirements, how to run it (CLI, MCP and a worked example on the bundled
simulated data), inputs and outputs in detail, how to read the result, what to be aware of (warnings,
decisions left to you, limits), how it was validated, and the references to cite.

GeNor is research software. It is not a medical device and must not be used for clinical decisions,
diagnosis, or commercial services.

## In pipeline order

| # | Page | In one line |
|---|---|---|
| 1 | [Loading, QC and liftover](sumstats.md) | Read a GWAS file in almost any format, standardise it, infer the build, QC it, and lift it to the other build. Every other step starts here. |
| 2 | [Meta-analysis](meta-analysis.md) | Combine GWAS of the same trait from independent cohorts (inverse-variance fixed and random effects, or sample-size weighted Z). |
| 3 | [LDSC heritability and genetic correlation](ldsc.md) | SNP heritability, genetic correlation between two traits, and the intercepts that separate polygenicity from confounding and flag sample overlap; opt-in partitioned h2 over functional annotations (S-LDSC) and cell-type enrichment (LDSC-SEG), EUR only. |
| 4 | [Clumping](clumping.md) | Reduce significant variants to one index variant per independent locus, with PLINK 2 and a 1000 Genomes panel (or by distance, approximately). |
| 5 | [Mendelian randomisation](mendelian-randomisation.md) | Two-sample MR: does the exposure affect the outcome? IVW, Egger, median, mode, diagnostics, plots and a STROBE-MR checklist. |
| 6 | [condFDR and conjFDR](pleiofdr.md) | Use a related trait to find more loci (condFDR) or find loci shared by two traits (conjFDR), with the pleioFDR Python port. |
| 7 | [Fine-mapping](fine-mapping.md) | Which variants in one locus carry the signal? Wakefield ABF posteriors and a credible set, assuming one causal variant. |
| 7b | [Fine-mapping with SuSiE-RSS](susie.md) | Several signals in one locus: PIPs and one credible set per signal, with LD from the 1000 Genomes panel; coloc-SuSiE for two traits. |
| 7c | [Conditional analysis (COJO) and mtCOJO](cojo.md) | Independent signals at a locus with joint effects (GCTA-COJO); effects on one trait adjusted for another (mtCOJO). Both drive GCTA with the 1000 Genomes panel. |
| 7d | [Genomic SEM](genomic-sem.md) | Multivariable LDSC of several traits (genetic covariance matrix and its sampling covariance) and structural equation models on it, such as a common genetic factor. GenomicSEM in GeNor's own private R (opt-in). |
| 8 | [Colocalisation](colocalisation.md) | Do two signals in a region (two GWAS, or a GWAS and a QTL) share one causal variant? coloc ABF, H0 to H4. |
| 9 | [MAGMA gene and gene-set analysis](magma.md) | Gene-level association, competitive gene sets and gene properties, with your own copy of MAGMA. |
| 10 | [Genes, networks, pathways, tissues and cell types](genes.md) | Nearest gene per locus, names and functions, STRING network, g:Profiler enrichment, GTEx and Human Protein Atlas expression. |
| 10b | [eQTL Catalogue and gene mapping](qtl-and-gene-mapping.md) | eQTL lookups and one gene's eQTL summary statistics as a trait for colocalisation (tabix over HTTPS); per locus, which genes the nearest-gene, coding-consequence, Open Targets L2G and eQTL evidence supports. |
| 11 | [Database lookups](lookups.md) | Open Targets, Ensembl VEP and genes in a region, STRING and g:Profiler, one question at a time. |
| 12 | [Reports and write-up](report.md) | Combine run directories into a Markdown and a self-contained HTML report with warnings, decisions and references. |

`genor plan` (see the [CLI reference](../cli.md)) is the step before all of them: it reads the loaded
traits, runs nothing and downloads nothing, and says what each analysis needs, what is blocked and
why, and which questions to put to you.

## Which method answers my question?

| Question | Method |
|---|---|
| Can I use this file, and is it on GRCh37 or GRCh38? | [Loading, QC and liftover](sumstats.md) |
| I have several cohorts of one trait. Can they be combined? | [Meta-analysis](meta-analysis.md) |
| How heritable is the trait? | [LDSC](ldsc.md) |
| Are two traits genetically correlated? Could the GWAS share participants? | [LDSC](ldsc.md) (`rg` and the cross-trait intercept) |
| Which functional annotations or cell types carry the heritability? | [LDSC](ldsc.md#partitioned-heritability) (`partitioned`, `cts`) |
| How many independent loci does the trait have? | [Clumping](clumping.md) |
| Does the exposure have a causal effect on the outcome? | [Mendelian randomisation](mendelian-randomisation.md) |
| Can a related trait help find more loci? Which loci do two traits share? | [condFDR and conjFDR](pleiofdr.md) |
| Which variant in this locus is the likely causal one? | [Fine-mapping](fine-mapping.md) (one signal), [SuSiE-RSS](susie.md) (several) |
| Are there several independent signals at this locus? | [COJO](cojo.md) |
| What is the effect on trait A after adjusting for trait B? | [mtCOJO](cojo.md) |
| Do several traits share a common genetic factor? | [Genomic SEM](genomic-sem.md) |
| Is the GWAS signal here the same as the eQTL (or the second trait) signal? | [Colocalisation](colocalisation.md) |
| Which genes, genome-wide, are associated? Which pathways or tissues are enriched? | [MAGMA](magma.md) |
| What genes are at my loci, how do they interact, where are they expressed? | [Genes, networks, pathways, tissues](genes.md) |
| Which gene does this locus act through? Is there an eQTL here? | [eQTL Catalogue and gene mapping](qtl-and-gene-mapping.md) |
| What does Open Targets know about this variant, gene or disease? | [Database lookups](lookups.md) |
| How do I write this up and what must I cite? | [Reports and write-up](report.md) |

## Errors common to all commands

| Code | Meaning | Fix |
|---|---|---|
| `unknown_method` | MCP `run_analysis` got a method name GeNor does not have. | The hint lists the methods (`list_methods`). |
| `job_not_found` | No background job with that id. | `genor job list`. |
| `unknown_backend`, `unknown_refdata` | Name is not in the tool or reference-data registry. | The hint lists the known names. |
| `unknown_source` | `genor sumstats sources NAME` with a name GeNor has no pointer for. | The hint lists the names. |
| `not_downloadable` | A tool GeNor does not download (licence). | Install it yourself, then `genor backend add NAME PATH`. |
| `no_platform_build` | No pinned build of the tool for this operating system and CPU. | Install it yourself, then `genor backend add NAME PATH`. |
| `backend_archive` | The downloaded archive lacks the expected file. | Rerun; if it persists, report it. |
| `bad_topic`, `skills_missing` | MCP `get_guidance` topic not found; skill files not in the installation. | The hint lists the skills; reinstall GeNor. |

## Shared conventions

- **Every analysis writes a run directory** with `manifest.json` (inputs with SHA-256, parameters,
  reference data and tool versions, warnings, decisions for you, outputs, citations) and
  `result.json` (the short result the command prints). Lookups are the exception.
- **Analyses take trait directories**, the `--out` directory of `genor sumstats load`, never the raw file.
- **Warnings have a stable `code` and a severity** (`info`, `warning`, `serious`). Report every
  serious warning.
- **Decisions are left to you.** When a choice belongs to the human (ancestry, build, sample size,
  population prevalence, sample overlap, large downloads, relaxed thresholds, approximate
  fallbacks) GeNor stops with exit code 3 or returns an `ask_user` entry. It never guesses.
- **Exit codes:** 0 ok; 2 an error you can act on (read `error.code` and `error.hint`); 3 a decision
  for you; 1 an unexpected failure.
- **Reference data and tools are installed on request** with `genor setup`, which shows licences and
  sizes first; see [Reference data and tools](../reference-data.md). Components for other
  ancestries are installed only when you ask. The ancestry of a trait is never defaulted.
- **Try everything on the bundled example** (`genor example --out ex`): simulated BMI and MDD GWAS
  with a planted causal effect and genetic correlation of 0.15. The data are not real, and genes,
  networks and enrichments computed from them carry no biological meaning.

Defaults at a glance, with the reasons, are on [Defaults and validation status](defaults.md); how each method
was checked against its reference tool is on [Validation](../validation.md). The full option lists are
in the [CLI reference](../cli.md) and the [MCP tools](../mcp.md).
