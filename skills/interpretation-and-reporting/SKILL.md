---
name: interpretation-and-reporting
description: Build and write up GeNor results - genor report build (Markdown + HTML from run manifests with warnings, human decisions and citations), how to state effect sizes with confidence intervals and scales, multiple testing, causal language, reproducibility via manifest.json and SHA-256, STROBE-MR, and the research-use notice. Use when the user asks for a report, summary, write-up, methods or results text, figure legends, or asks what a result means and how strongly it can be claimed.
---
# Interpretation and reporting

Every GeNor analysis writes a run directory with `manifest.json` (inputs with SHA-256, parameters,
versions, reference data, backends, warnings, decisions for the human, outputs, citations) and
`result.json`. `genor report build` turns one or more run directories into `report.md` and
`report.html`. The HTML is one self-contained file (figures and tables embedded) with tabs:
Overview (the notice, **Findings**: one statement per analysis in pipeline order with its serious
warnings and warnings; **Not in this report**: analyses that were not run, each with the command that
adds it; **Decisions left to you**), Methods (a numbered sequence of the runs in order, then a methods
summary), Results (one block per analysis), Caveats, Files, References, and, when a `genor genes run`
directory is included, Genes, Network (interactive STRING graph), Pathways and Tissues & cells (GTEx and
Human Protein Atlas expression). Each tab with two or more sections has its own "On this page" outline;
light and dark themes. Tables sort, filter and download as CSV; figures download as PNG or SVG; "Save as
PDF" prints every tab in the light theme. The
agent's job is to add the interpretation the tool cannot: correct scales,
caveats, and wording that does not overstate.

## When to use

- At the end of any workflow, or when the user asks "what does this mean?", "write the methods",
  "summarise the results", or "make a report".
- Before sharing results: check that every warning and every `ask_user` entry is handled.

## Inputs and prerequisites

- Run directories from GeNor commands (each has `manifest.json`). List them with `genor runs`
  (MCP: `list_runs`); inspect one with MCP `read_run(run_dir)` or by reading `result.json`.
- Answers from the human to every `ask_user` question raised by the runs.
- For genes, networks, pathways and tissues in the report: a `genor genes run` directory
  (skill `gene-pathway-celltype`).
- For other lookups (Open Targets, VEP): the outputs you saved and the query date. `genor lookup`
  commands do not create run directories.

## Steps

1. Collect run directories: `genor runs --json`.
2. Review each run's `warnings` (severity `info`, `warning`, `serious`) and `ask_user`. Resolve
   open decisions with the user before interpreting. Never answer them yourself.
3. **Agree the content with the user before building.** The report contains exactly the run
   directories you pass, so list them for the user as sections in plain words, for example:
   "Overview and Traits table (BMI, MDD QC); SNP heritability for both; genetic correlation;
   MR BMI to MDD with its STROBE-MR checklist; 42 BMI loci; Genes, Network, Pathways and Tissues
   tabs from the gene mapping". `genor plan <traits> <run dirs> --json` gives each analysis's
   `adds_to_report` text and asks the same question. Then ask:
   - whether to add or leave out anything (exploratory runs, failed runs, a second MR direction);
   - whether to include gene-level follow-up (it is nearest-gene mapping, a hypothesis);
   - the title, and the facts only they can give (phenotype definitions, cohorts).
   Build only after they answer. The procedure for every checkpoint is in skill `genor`
   ("Agree the plan with the user").
4. Build the report. Put the output file in a directory that contains the run directories so
   figure links are relative and the HTML is portable:
   ```bash
   genor report build runs/bmi runs/clump_bmi runs/fm_bmi_rs796513 runs/coloc_bmi_mdd_rs2237324 \
     --out runs/report.md --title "BMI and MDD: post-GWAS analysis" --json
   ```
   MCP: `report_build(run_dirs=[...], out="runs/report.md", title="...")`.
   Output: `markdown`, `html`, `n_runs`, `n_citations`.
5. Add an interpretation section in your own words (the report contains numbers, not
   conclusions). Use the templates in
   [references/writing-results.md](references/writing-results.md).
6. Add lookup results and their citations by hand (see Reading the output).
7. For MR runs, point the user to the STROBE-MR checklist in the report and list the items marked
   **HUMAN** that they must complete (see `mendelian-randomisation`).
8. Give the user the paths to `report.md` and `report.html`. Tell them to open the HTML in a
   browser; "Save as PDF" there makes the PDF.
9. Close with a short summary in your words: the main findings with uncertainty and scale, every
   serious warning and open caveat, which decisions were the user's (direction, overlap,
   thresholds, loci), and what was **not** run and why (blocked by a download or tool the user
   declined, a missing fact, not chosen, or not in GeNor).

## Defaults and why

- `--out genor_report.md`, `--title "GeNor analysis report"`. HTML is written next to the
  Markdown with the same stem.
- The HTML shows file names, not full paths, so it can be shared without naming the user's folders;
  `manifest.json` keeps the full paths. Tables show the first 200 rows; the full files stay in the
  run directories.
- If any input is GeNor's bundled example, the report says so at the top.
- Every report starts with GeNor's research-use notice: "GeNor is research software. It is not a
  medical device and must not be used for clinical decisions, diagnosis, or commercial services."
  Keep it.
- Citations are deduplicated across runs, from the keys each run recorded (GeNor itself, plus the
  methods and data used, e.g. LDSC, coloc, Wakefield ABF, MAGMA, PLINK 2, 1000 Genomes,
  STROBE-MR).
- Reporting standards: STROBE-MR for MR (Skrivankova et al. 2021); for GWAS-derived analyses in
  general, the STREGA extension of STROBE is a useful checklist.

## Decision points

- **Ask the user which runs belong in the report** (step 3; exploratory and failed runs are
  included if passed; a failed run shows its error).
- **Ask the user to answer every open `ask_user`** (build, ancestry, N, population prevalence,
  sample overlap). Report unanswered ones as open limitations.
- **Ask the user for the facts only they know**: phenotype definitions, cohorts, consent and data
  access terms, funding, pre-registration, conflicts of interest.
- **Ask the user how to handle multiple testing** across the analyses they ran (see
  [references/writing-results.md](references/writing-results.md)).

## Reading the output

Each run becomes a section (layout in [references/build-output-layout.md](references/build-output-layout.md)):
heading with the command, run directory, status, GeNor version and timestamp; inputs with the
first 12 characters of the SHA-256; reference data and tools with versions; parameters; a result
table (flattened summary, first 60 rows); warnings as `[severity] code: message`; "Decisions for
the human"; figures (PNG outputs); the STROBE-MR table for MR runs; the error if the run failed.
A "References" list ends the report.

Not in the report automatically:
- Lookup results and their citations. Add them, e.g. "Open Targets Platform (queried 2026-11-25;
  Buniello et al. 2025)", "Ensembl VEP (McLaren et al. 2016)", "g:Profiler version from
  `gprofiler_version` (Kolberg et al. 2023)", "STRING v12.0, score >= 700 (Szklarczyk et al. 2023)".
- Interpretation, limitations, and anything requiring judgement.

## Failure signatures

| Code | Meaning | Fix |
|---|---|---|
| `not_a_run_dir` | Directory has no `manifest.json` | Pass directories written by GeNor commands (a trait directory from `sumstats load` is a run directory). |
| Broken images in HTML | Report written outside the run directories' parent, so image paths are absolute | Use `--out` inside the common parent directory. |
| Run section shows status `error` | That run failed; its error code is shown | Fix and rerun, or explain in the text why it is included. |

## What not to conclude

- Do not write "X causes Y" from association, colocalisation, or a single MR estimate. Use the
  wording table in [references/writing-results.md](references/writing-results.md).
- Do not present posterior probabilities (fine-mapping PP, coloc PP.H4) as p-values, or p-values
  as the probability that a hypothesis is true.
- Do not drop warnings because the main result looks good. A `serious` warning must appear in the
  limitations.
- Do not report simulated example data (BMI_sim, MDD_sim) as biology.
- Nothing in a GeNor report supports clinical decisions about individuals.

## Related skills

- `genor` (router), `mendelian-randomisation` (STROBE-MR), `heritability-rg`, `fine-mapping`,
  `colocalisation`, `gene-pathway-celltype`, `open-targets-triage`, `pleiotropy-condfdr`,
  `meta-analysis`, `gwas-concepts` (explaining terms to the user).
- References: [build-output-layout.md](references/build-output-layout.md),
  [writing-results.md](references/writing-results.md),
  [reproducibility.md](references/reproducibility.md).
