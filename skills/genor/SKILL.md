---
name: genor
description: Start here for any GeNor task. Covers GeNor's policy (GWAS summary statistics only, research use only), the session start (genor doctor), the standard post-GWAS pipeline, planning with the user (genor plan) and the checkpoints where you stop and ask, how to read GeNor's JSON output and exit codes, background jobs, when to stop and ask the human, and which GeNor skill handles which task (QC, meta-analysis, LDSC, MR, condFDR, fine-mapping, coloc, MAGMA, Open Targets, reports).
---

# GeNor

GeNor runs post-GWAS analyses on GWAS summary statistics: loading and QC, meta-analysis,
LDSC heritability and genetic correlation, clumping, two-sample Mendelian randomisation,
condFDR/conjFDR, ABF fine-mapping, colocalisation, MAGMA, Open Targets / Ensembl / STRING /
g:Profiler lookups, and reports. Every command writes a run directory with `manifest.json`
(inputs with SHA-256, parameters, versions, reference data, warnings, citations) and `result.json`.

## Policy (enforced in code; do not work around it)

- **Summary statistics only.** GeNor refuses individual-level data (PLINK `.bed/.pgen/.bgen`,
  `.ped`, VCFs with per-sample genotypes, BAM/CRAM) with `individual_level_refused`. Do not try
  to convert such files. Tell the user to run their GWAS elsewhere and bring the summary statistics.
- **Users bring their own GWAS.** GeNor never downloads GWAS files and never handles tokens or
  credentials (OpenGWAS JWTs, FinnGen forms, PGC terms). Point users to
  `genor sumstats sources` (MCP: `sumstats_sources`); they download the file and give you a local path.
- **Research use only.** Not a medical device; no clinical decisions, diagnosis or commercial services.
  Say so if the user frames results clinically.

## Running genor

- Claude Code plugin: `genor` is on PATH (the plugin's `bin/genor` runs it with `uvx`); the MCP
  tools are also available.
- Elsewhere: `genor` if installed (`uv tool install genor`), else `uvx genor ...`. Before the PyPI
  release use `uvx --from git+https://github.com/amanzadi/GeNor genor ...`.
- MCP-only clients (Claude Desktop, Codex desktop): use the MCP tools named below.

## Always start with

```bash
genor doctor --json        # MCP: doctor
```

Read `backends`, `refdata`, `works_without_downloads` and `blocked_until_setup`. Do not promise an
analysis that `doctor` says is blocked until the user agrees to the setup step it names.

## Installing tools and reference data: `genor setup`

```bash
genor setup --json                         # every component: licences, download and disk size (MCP: setup)
genor setup ldsc clump-eur --json          # the total for that choice, shared items counted once
genor setup ldsc clump-eur --yes --json    # install (MCP: setup(components=[...], confirmed_by_user=true))
```

European reference data is the default. `ask_user` offers the European components (`ldsc`,
`ldsc-partitioned`, `ldsc-cts`, `clump-eur`, `pleio`; each has `"default": true`) and the ancestry-neutral ones (`liftover`, `cojo` (GCTA for `genor cojo`), `r` (GeNor's private R for `genor gsem`; about 295 MB, offer only when Genomic SEM is asked for), `genes`
(GTEx and Human Protein Atlas expression), `magma`; `"ancestry": null`). Other ancestries are listed under `on_request` (`ldsc-eas`, `clump-eas`,
`ldsc-afr`, `ldsc-amr`, `ldsc-sas`, `clump-afr`, `clump-amr`, `clump-sas`):
do not offer them unprompted; install one only when the
user asks for that ancestry, their GWAS is of that ancestry, or an analysis stops with
`no_ld_panel_for_ancestry` / `no_ldscores_for_ancestry`. Show what each component enables, its
licences and both sizes, recommend only what their analysis needs, and install after they agree.
Only LD data matching the GWAS ancestry is useful. EUR and EAS panels are
about 290 MB to download and 1.5 to 1.7 GB on disk. AFR, AMR and SAS share one MRC IEU archive
with all five populations: 1.5 GB to download, 7.3 GB on disk. LD scores: EUR and EAS (1000G);
AFR, AMR and SAS (CSA as a stand-in) from Pan-UKB, UK Biobank in-sample, one 77 MB archive.
This default never sets a trait's ancestry: always ask and pass `--ancestry`. `manual_steps` in the output
are for the user (MAGMA's licence, the pleioFDR Python package). Errors: `unknown_component`,
`insufficient_disk` (free space or set `GENOR_DATA_DIR`), `setup_incomplete` (rerun the same
command; finished items are skipped).
For a walkthrough without real data: `genor example --out genor_example` (MCP: `example_data`).

## Standard pipeline order

The user stays in the loop: you propose, they choose. Checkpoints are marked **STOP**.

1. Load + QC each trait: `genor sumstats load` (skill `sumstats-qc`). Lift over if builds differ.
2. **STOP: plan.** `genor plan <trait dir> ... --json` (MCP: `plan`); see "Agree the plan" below.
   Run nothing optional until the user has chosen.
3. Optional: meta-analyse cohorts of one trait (skill `meta-analysis`).
4. LDSC h2 per trait, then rg between traits (skill `heritability-rg`). The cross-trait intercept
   is evidence on sample overlap for MR. Partitioned h2 (`ldsc partitioned`) and cell-type
   enrichment (`ldsc cts`, user-supplied cell-type LD scores) are EUR-only extras: only on request.
5. Clump into independent loci: `genor clump run <trait>` (default preset `loci`: r2 0.1, 250 kb).
   **STOP: show the loci** and ask which to follow up.
6. Then, only what the user chose: MR (skill `mendelian-randomisation`; **STOP** for exposure,
   outcome, direction and overlap first), condFDR/conjFDR (skill `pleiotropy-condfdr`), locus work
   (fine-mapping, colocalisation) at the chosen loci.
7. Genes, network, pathways, tissues: `genor genes run --loci <clump run>` (skill `gene-pathway-celltype`),
   if the user wants gene-level follow-up. "Which gene does this locus act through?": `genor genes map` (evidence
   types per gene: nearest, consequence, Open Targets L2G, eQTL) and `genor qtl fetch` + `genor coloc` for an eQTL
   gene; both query online services (skills `gene-pathway-celltype`, `colocalisation`).
8. **STOP: agree the report's content**, then `genor report build <run_dir> ... --out report.md`
   (skill `interpretation-and-reporting`). Give the user the `.html` file: tabs for overview
   (Findings, "Not in this report", decisions), methods (numbered sequence), results (one block per
   analysis), genes, network, pathways, tissues and cells, caveats, files and references, with a Save
   as PDF button.
9. **Close:** summarise the findings with their caveats and list what was not run.

Analyses take the trait **directory** written by `sumstats load` (`--out`), never the raw file.
Rerun `genor plan <traits> <run dirs>` at any point: it marks finished analyses (`done`), lists
the index variants of clump runs as loci options, and picks up the LDSC overlap evidence.

## Agree the plan with the user

`genor plan` runs nothing and downloads nothing. It returns:

- `traits[]`: what GeNor knows about each trait and `missing[]` (`fact`, `why`, `fix`).
- `analyses[]`: every analysis for this set, each with `available`, `why_not` (the exact fix: a
  `genor setup` component with its size, an option to reload with, or an unsupported ancestry),
  `command`, `adds_to_report`, `decisions`, `cost` (downloads with sizes, online services),
  `fallback` (an approximate route, such as distance clumping, only with the user's consent) and
  `done` (a run directory that already did it).
- `mr.pairs[]`: per pair, the facts that bear on the direction and neutral `suggestions`.
- `recommended_sets`: the minimal analyses for "are these traits genetically related", "does A
  affect B" and "which genes or pathways are involved".
- `ask_user[]`, in order (the first asks how to work), and `next_steps` for the selected analyses.
- `selected` on every analysis, `available_on_request` (automatic mode: possible after a download
  or install), and `mode`, `want`, `skip` echoed back.

Then:

0. **Ask how to work first** (`ask_user[0]`), then rerun `genor plan <dirs> --mode guided|automatic
   [--want NAME]... [--skip NAME]...` (MCP: `plan(paths, mode, want, skip)`; NAME is an `analyses[].analysis`
   such as `ldsc.h2`). `guided`: ask what they want to learn and what to leave out, then pass only those
   as `--want`. `automatic`: only `selected` analyses (standard, can run now); it never downloads or
   installs, lists the rest in `available_on_request`, and still asks for ancestry, N, prevalence,
   sample overlap and MR direction.
1. **Present it in plain language**, grouped: what can run now; what needs a download (component,
   download and disk size) or a user-installed tool; what is blocked by a missing fact (and the
   question that unblocks it). For each, say in one line what it adds to the report. Do not paste
   the JSON.
2. **Ask before running.** Put the `ask_user` questions to the user: missing trait facts first,
   then what they want to learn (offer `recommended_sets`), then which analyses. Never run an
   optional analysis, download or install the user did not agree to. If they say "just run
   everything", list what that means (downloads, time, sections) and confirm once.
3. **MR**: present `mr.pairs[].suggestions` with their reasons, then ask for the exposure, the
   outcome and one direction or both, and for sample overlap (skill `mendelian-randomisation`).
   Never pick the direction yourself, even when one trait has far more instruments.
4. **After clumping**: show the index variants (top 10 by p, with position and nearest gene if
   mapped) and ask which loci to follow up with fine-mapping, colocalisation or gene mapping.
5. **Before `genor report build`**: say which sections the report will contain (one per run
   directory you plan to pass, plus the gene tabs if a genes run is included) and ask whether to add
   or leave out anything (skill `interpretation-and-reporting`).
6. **After the report**: summarise the main results with uncertainty and every serious warning,
   state which decisions were the user's, and list what was not run and why (blocked, declined, or
   not in GeNor).

Rerun `genor plan` after the user answers (reloaded traits, installed components) and show what changed.
Errors: `plan_needs_traits` (no trait directory given: load the files first), `not_a_trait_dir`
(a path is neither a trait nor a run directory), `plan_bad_mode` (use `guided` or `automatic`),
`plan_unknown_analysis` (the hint lists the valid names).

## Reading the JSON envelope

Every command prints one JSON object (`--json`, or automatically when stdout is not a terminal):

| Field | Meaning |
|---|---|
| `status` | `ok`, `error`, or `needs_user_decision` |
| `run_dir`, `files` | where outputs are; read files from here rather than re-running |
| `summary` | the short numeric result |
| `warnings[]` | `{code, message, severity, details}`; severity is `info`, `warning` or `serious` |
| `ask_user[]` | `{question, options, why}`: the run finished, but you must put this to the human before interpreting |
| `next_steps[]` | suggested follow-up commands (check the decision points before running them) |

Exit codes: `0` ok; `2` actionable error, read `error.code` and `error.hint` and act on the hint;
`3` needs a human decision, read `error.ask_user.question` / `options`, ask, then rerun with the
answer; `1` unexpected failure (`internal_error`), rerun without `--json` for a traceback and report it.

Errors shared by all commands (`error.code`): `unknown_method` (MCP `run_analysis`: the hint lists the methods),
`job_not_found` (`genor job list`), `unknown_backend` and `unknown_refdata` (the hint lists known names),
`unknown_source` (`genor sumstats sources`: the hint lists the names), `not_downloadable` (GeNor will not fetch it, for licence
reasons: follow the hint to install it yourself, then `genor backend add`), `no_platform_build` (no pinned
build for this OS and CPU: install it yourself and `genor backend add NAME PATH`), `backend_archive` (the pinned
download did not contain the expected file: rerun, then report it), `bad_topic` (MCP `get_guidance`: not a
skill or reference path; the hint lists the skills), `skills_missing` (skill files absent from the installation: reinstall GeNor).

Report every `serious` warning to the user in plain words. Never hide a warning to make a result look cleaner.

## Long runs: jobs

```bash
genor job submit -- ldsc rg ex/bmi ex/mdd --out runs/rg   # returns job_id
genor job status <job_id>     # running | done | failed | cancelled
genor job result <job_id>     # the command's JSON once finished
genor job logs <job_id>; genor job cancel <job_id>; genor job list
```

MCP tools (`sumstats_load`, `run_analysis`, `refdata_fetch`, `backend_install`) already run as jobs:
they wait up to `wait_seconds` (default 40, capped at 50) and otherwise return a `job_id`. Poll
`job_status`, then `job_result`. Give MCP tools absolute paths (relative paths resolve against
`$GENOR_WORKDIR` or the server's working directory).

## MCP equivalents

`run_analysis(method, params)`: methods `sumstats.load`, `sumstats.liftover`, `meta`, `ldsc.h2`,
`ldsc.rg`, `ldsc.partitioned`, `ldsc.cts`, `clump`, `cojo.run`, `cojo.mt`, `gsem.ldsc`, `gsem.model`, `mr`, `pleio`, `finemap.abf`, `coloc.abf`, `finemap.susie`, `coloc.susie`, `magma.gene`, `magma.sets`, `genes`, `genes.map`, `qtl.fetch`;
params are CLI option names with underscores (`list_methods`). Also `plan(paths, mode, want, skip)`, `setup`, `get_guidance(topic)`,
`read_run`, `refdata_fetch(name, confirmed_by_user, allow_unpinned)`, `backend_add(name, path)`,
`lookup_*`, `report_build`. Set `confirmed_by_user` / `allow_unpinned` only after the user agrees.

## Stop and ask the human

Never guess these. Ask, record the answer, and pass it as an option:

- **Ancestry** of each GWAS sample (`--ancestry`); it picks the LD reference.
- **Genome build** when `build_inferred` is false or `build_conflict` fires.
- **Sample size** and, for binary traits, **case and control counts** if the file lacks them.
- **Population prevalence** for liability-scale h2 of a binary trait (not the sample prevalence).
- **Exposure and outcome definitions** for MR, and the direction of the question.
- **Sample overlap** between GWAS (`--overlap none|partial|substantial|unknown`).
- **Anything `genor setup` installs**: show licences, download size and disk size first.
- **Downloads over 100 MB** (`confirm_download`): state the size, then fetch with `--yes`
  (MCP: `confirmed_by_user=true`). Unpinned datasets (`unpinned_refdata`) also need the user's OK.
- **Which loci to follow up** after clumping, condFDR or MR.
- **Installing user-licensed tools** such as MAGMA: the user downloads it, accepts the licence,
  and registers it with `genor backend add magma <path>`.
- Relaxing thresholds (MR instrument p-value, FDR levels) or using approximate fallbacks
  (distance clumping).
- **Which analyses to run and what goes in the report** (see "Agree the plan").

### When you are unsure, ask instead of choosing

If a choice would change a result and the file or the user's words do not settle it, ask. Show
the evidence and offer the options. Examples:

- **Column mapping**: the file has both `N` and `Neff`, or `BETA` and `OR`, or two p-value
  columns; `columns_detected` mapped a column you would not have picked. Ask which one, then reload
  with `--col`.
- **Build conflict**: `build_conflict` or `build_from_header` fired, or two traits disagree. Show
  the evidence (`details`) and ask; never pick the majority.
- **Trait type**: no case/control counts but the phenotype sounds like a disease (a BOLT-LMM or
  linear-model GWAS of a binary trait), or an OR column on a trait the user called quantitative.
- **Which file is which trait**: file names like `sumstats_1.tsv.gz`, two files with the same
  phenotype, or a file whose N or top loci do not fit what the user said. Ask before loading.
- **Units**: whether an exposure is per SD, per unit or per log-odds (it changes how MR reads).
- **Cohorts**: whether two files are the same phenotype from different cohorts (meta-analysis)
  and whether they share participants.

## Which skill for which task

| Task | Skill |
|---|---|
| Load a file, column mapping, OR vs beta, build, liftover, QC report | `sumstats-qc` |
| Combine cohorts of one trait (IVW, sample-size, heterogeneity) | `meta-analysis` |
| SNP heritability, genetic correlation, intercepts; partitioned h2, cell-type enrichment (S-LDSC, LDSC-SEG) | `heritability-rg` |
| Common genetic factor or SEM over several traits (Genomic SEM) | `genomic-sem` |
| Causal effect of exposure on outcome, STROBE-MR | `mendelian-randomisation` |
| Shared or conditional loci across two traits (condFDR / conjFDR) | `pleiotropy-condfdr` |
| Credible sets in a locus (ABF, SuSiE-RSS); independent signals (COJO); effects adjusted for another trait (mtCOJO) | `fine-mapping` |
| Shared causal variant between two traits in a region | `colocalisation` |
| Genes at loci, STRING network, enrichment, GTEx tissues (`genor genes run`), evidence per gene (`genor genes map`), MAGMA | `gene-pathway-celltype` |
| Variant-to-gene and target evidence from Open Targets | `open-targets-triage` |
| Writing up results, building the report, wording limits | `interpretation-and-reporting` |
| Background on GWAS statistics and terms | `gwas-concepts` |

Not in GeNor yet: SMR/HEIDI (on hold), MR-PRESSO, multivariable MR,
LD proxies for missing instruments, S-LDSC for non-EUR traits, cross-ancestry rg (Popcorn),
MiXeR. Say so instead of improvising a substitute.
