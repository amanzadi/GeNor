# Changelog

## 0.2.0 (2026-12-01)

- `genor plan` (MCP `plan`): reads the loaded traits and finished runs, runs nothing and downloads
  nothing, and lists what each analysis needs, what is blocked and why, and the questions to put to
  the user. The skills and `commands/plan.md` now follow plan-then-ask: propose, let the user choose,
  then run.
- SuSiE-RSS fine-mapping (`genor finemap susie`) and coloc-SuSiE (`genor coloc susie`), native, with LD
  from the 1000 Genomes panel of the trait's ancestry. Checked against susieR 0.14.2 and coloc 5.2.3
  (golden tests). They stop rather than guess N, rsIDs, build or ancestry.
- `genor genes run` writes gene annotations (`gene_annotations.tsv`: names and function summaries);
  if the service is down the run finishes with `gene_annotation_unavailable`.
- Report rebuilt again: Findings (one statement per analysis), a Results block per analysis, a numbered
  Methods sequence with a methods summary, "Not in this report" (analyses not run, with the command that
  adds each), and an "On this page" outline for each tab, in light and dark themes.
- One documentation page per method under `docs/methods/`, with a defaults and validation page; the
  report page is `methods/report.md`.
- Run start times are recorded in milliseconds, so quick steps keep their order in the report.
- New citation key `liability-scale` (Lee et al. 2011) in `citations.toml`.
- Skills and docs: corrected the Open Targets search options and `not_found` for an unknown study locus,
  the MR clumping summary key, accepted compressions (`.bz2`, `.xz`; `.zst` refused), the build-marker
  count, the HapMap3 SNP count, and added the warning and error codes that were undocumented. The MCP
  descriptions of `mr` and `sumstats.load` list `clump_r2`, `clump_kb` and `plots`.
- SMR/HEIDI and MiXeR are on hold until they run on both macOS and Linux (see the roadmap).

## 0.1.1 (2026-11-30)

- `genor setup`: choose what to install, with licences, download and on-disk sizes; shared items
  counted once; installs only with `--yes`; refuses when the disk is too small. European reference
  data is the default; other ancestries are listed and installed only on request. The registries
  now record on-disk size (the 1000 Genomes panels unpack to 1.5 to 1.7 GB). `doctor` no longer
  lists COJO and SMR, which have no command yet, as blocked analyses.
- More ancestries: LD clumping (and LD-clumped MR instruments) for AFR, AMR and SAS from the MRC IEU
  1000 Genomes reference (`g1000-ieu`), and LDSC h2/rg for EAS. Panels and LD scores follow the
  trait's recorded ancestry; nothing falls back to EUR (`no_ld_panel_for_ancestry`,
  `no_ldscores_for_ancestry`).
- `genor genes run`: nearest protein-coding gene per locus, STRING network, g:Profiler enrichment,
  GTEx v8 tissue expression and Human Protein Atlas single-cell-type expression in one run
  directory. g:Profiler terms are now sorted by p-value. If STRING or g:Profiler is down, the run
  still finishes with a serious warning (`network_unavailable`, `enrichment_unavailable`) and the
  parts that worked. Cell-type expression comes from Human Protein Atlas v25 (nCPM, 154 cell
  types), which is under CC BY 4.0.
- HTML report rebuilt: one self-contained file with the GeNor banner and favicon, light theme by
  default and a dark theme, tabs (overview, methods, results, genes, interactive network, pathways,
  tissues and cells, caveats, files, references), sortable tables with CSV download, figure
  downloads, links to Ensembl, dbSNP, QuickGO, Reactome, KEGG, STRING, GTEx, the Human Protein Atlas
  and DOIs, and Save as PDF. File names instead of full paths, also in the STROBE-MR checklist and
  in `report.md`.
- Input safeguards: column names with a build suffix (`Position_hg19`, `BP_GRCh37`) are recognised
  (`build_from_header`); a missing chromosome or position column is flagged
  (`position_column_missing`); losing more than half of the variants in QC is a serious warning with
  a question for the user (`qc_large_loss`) and losing 90% or more stops the run
  (`qc_most_variants_lost`, override `--allow-large-loss`). Manhattan labels are centred and read
  X, Y, XY, MT.
- Citations: DOIs added throughout; GWAS-SSF title corrected.
- The Claude Code plugin launcher no longer serves a stale cached build after the sources change
  (`[tool.uv] cache-keys`).

## 0.1.0

First usable release (plan milestones 1–3 plus agent surfaces).

- Summary statistics: format detection (incl. GWAS-VCF, PLINK 2, REGENIE, SAIGE, METAL, FinnGen),
  GWAS-SSF standardisation, build inference, QC, native liftover, plots, sources guide,
  bundled simulated example.
- Meta-analysis (IVW fixed/random, sample-size), LDSC h2/rg (vendored LDSC), PLINK 2 clumping,
  two-sample MR with STROBE-MR checklist, condFDR/conjFDR via the pleioFDR Python port,
  ABF fine-mapping, coloc ABF, MAGMA driver, Open Targets / Ensembl / STRING / g:Profiler lookups,
  Markdown/HTML reports.
- Run manifests, background jobs, refdata and backend registries with pinned checksums.
- CLI with JSON output, MCP server, 12 skills, Claude Code plugin and marketplace.
- Golden tests against TwoSampleMR, coloc, R meta and original LDSC.
- Pre-release audit fixes: unknown `--build` values are rejected (`bad_build`); P-values that
  underflow to 0 are kept (`p_underflow`); meta-analysis uses one variant key for all studies
  (`meta_no_overlap`, `meta_needs_position`) and keeps the binary trait type; liftover handles
  X/Y/MT; coloc no longer drops palindromic SNPs; pleioFDR refuses two traits with the same name
  (`pleio_same_trait_name`); MR needs beta and SE (`mr_needs_beta_se`); JSON output never
  contains NaN; bz2/xz input is read, zstd refused (`unsupported_compression`).
- Hardening: MCP `report_build` writes only inside the workspace, job IDs are validated,
  `backend add` needs the expected executable name, all reference data is SHA-256 pinned.
