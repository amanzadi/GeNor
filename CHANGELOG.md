# Changelog

## Unreleased

- Genomic SEM in GeNor's own private R. `genor setup r` (component `r`, opt-in) downloads micromamba
  2.10.0 (pinned) and builds R 4.5.3 with lavaan 0.6-21 from a conda-forge lock file shipped with GeNor
  (`src/genor/backends/r_env/`, every package SHA-256 pinned; regenerate with `scripts/make_r_lock.py`),
  then GenomicSEM 0.0.5 at commit da95d43 (GPL-3, tarball SHA-256 pinned): about 295 MB to download
  (335 MB on Linux), 1.1 GB on disk, in GeNor's directories (`~/Library/Caches/genor/r` on macOS). No
  system R or user R/conda configuration is used; `genor doctor` shows the R, lavaan and GenomicSEM
  versions. `genor gsem ldsc` (MCP `gsem.ldsc`): multivariable LDSC of two or more EUR or EAS traits,
  writing S, V, intercepts, h2 and rg tables and the covstruc (`ldsc.rds`). `genor gsem model` (MCP
  `gsem.model`): `--common-factor` or `--model FILE` (lavaan syntax), DWLS or ML, writing parameters
  and fit. New warnings `gsem_h2_weak`, `gsem_s_not_positive_definite`, `gsem_sample_overlap`,
  `gsem_n_definition_ambiguous`, `gsem_s_smoothed`, `gsem_v_smoothed`, `gsem_heywood`,
  `gsem_not_converged`, `gsem_residual_bound`, `gsem_saturated`, `gsem_lavaan_warning`; new errors
  `gsem_bad_trait_name`, `gsem_unknown_names`, `gsem_model_not_identified`, `gsem_not_ldsc_run`,
  `gsem_negative_h2`, `gsem_failed`, `r_path_has_space`. Opt-in in `genor plan` (question "do three or
  more traits share a common genetic factor"), report section "Genomic SEM", skill `genomic-sem`.
  Citation keys `genomic-sem`, `lavaan`. mtCOJO's LD-score inputs now carry only the M of the LD-score
  column used (EAS inputs change, EUR are identical).

- eQTL Catalogue by region: `genor lookup qtl-datasets` and `genor lookup qtl` (MCP `lookup_qtl_datasets`,
  `lookup_qtl`) read the tabix-indexed summary statistics of 758 uniformly processed datasets
  (release 7, GTEx v8 included) over HTTPS with pysam, which is now a core dependency (0.24.1; wheels for
  Linux and macOS). Only the `.tbi` index is downloaded, into the GeNor data directory; the dataset
  table is cached for 30 days. Regions are limited to 1 Mb and the build of given coordinates is asked,
  never assumed (GRCh37 is lifted). `genor lookup gtex-eqtl` (MCP `lookup_gtex_eqtl`): significant
  single-tissue eQTLs of a gene from the GTEx Portal API v2 (v10 and v8). The eQTL Catalogue's release 8
  (GTEx v10) is published as parquet only, so v10 is not readable by region.
- `genor qtl fetch` (MCP `qtl.fetch`): one gene's eQTL summary statistics in a region as a loaded GRCh38
  trait (same load and QC as `sumstats load`), ready for `genor coloc`. The dataset's ancestry is not in
  the table, so `--ancestry` is required (asked otherwise). New warnings `qtl_region_lifted`,
  `qtl_few_variants`; new errors `unknown_dataset`, `region_too_large`, `bad_region`,
  `qtl_gene_not_in_region`, `qtl_not_gene_level`, `liftover_failed`. Citation key `eqtl-catalogue`.
- `genor genes map` (MCP `genes.map`): per locus and gene, which of four evidence types support it:
  nearest gene, coding consequence (Ensembl VEP), Open Targets L2G, eQTL (eQTL Catalogue, aligned to
  the GWAS effect allele). Candidate variants are the SuSiE credible sets, else the ABF credible set,
  else the index variant. Writes `gene_map.tsv` with `n_evidence`; no composite score. New warnings
  `genes_map_lookup_failed`, `genes_map_unliftable`, `genes_map_eqtl_unaligned`, `genes_map_lifted`,
  `genes_map_variants_capped`, `genes_map_l2g_any_trait`, `genes_map_eqtl_not_colocalisation`; new error
  `finemap_trait_mismatch`. Opt-in in `genor plan` (question "which gene does a locus act through"),
  with a report section. `ensembl vep` lookups now return `gene_consequences` per gene.
- `genor ldsc partitioned` (MCP `ldsc.partitioned`): stratified LDSC with the baselineLD v2.2 model
  (97 annotations, 1000G EUR), reproducing `ldsc.py --h2 --overlap-annot --frqfile-chr
  --print-coefficients`: `partitioned.tsv` (share of SNPs and h2, enrichment with SE and p,
  coefficient with SE and z per category) and the total h2 (liability scale for binary traits).
  `genor ldsc cts` (MCP `ldsc.cts`): LDSC-SEG cell-type / tissue enrichment as `ldsc.py --h2-cts`,
  with the baseline v1.2 model and cell-type LD scores the user supplies (`--cts-ref <file.ldcts>`;
  the published sets are in a requester-pays bucket, see `genor sumstats sources ldsc-seg`). Both EUR
  only (`sldsc_eur_only`), opt-in in `genor plan` (question "which functional annotations or cell
  types are enriched"), with report sections. New refdata `ldsc-baselineld-eur`, `ldsc-frq-eur`,
  `ldsc-baseline-eur` (Zenodo 10515792, CC BY 4.0) and setup components `ldsc-partitioned`,
  `ldsc-cts`. New warnings `ldsc_partitioned_h2_nonpositive`, `ldsc_negative_enrichment`; new errors
  `sldsc_eur_only`, `cts_ref_missing`, `cts_ref_empty`, `cts_ldscores_missing_snps`. Citation keys
  `s-ldsc`, `baselineld`, `ldsc-seg`. Golden tests against the original `ldsc.py` (slow).
- LDSC h2/rg for AFR, AMR and SAS GWAS with the Pan-UKB LD scores (UK Biobank in-sample, HapMap3,
  GRCh37; one genome-wide file per population, used as scores and weights as Pan-UKB did): refdata
  `ldsc-panukb` (Zenodo 10666891 mirror, CC BY 4.0, checked identical to Pan-UKB's files), setup
  components `ldsc-afr`, `ldsc-amr`, `ldsc-sas`, citation key `pan-ukb`. SAS uses the CSA scores with
  the new serious warning `ldscores_proxy_population`. mtCOJO stays EUR/EAS. The LD score reader
  accepts one genome-wide file as well as per-chromosome files.
- Docs: `ldsc h2` does record the liability-scale reference (the LDSC page said it did not).

- `genor cojo run` (GCTA-COJO: independent signals with joint effects `bJ`, `bJ_se`, `pJ`, `LD_r`) and
  `genor cojo mt` (mtCOJO: effects on a target trait adjusted for covariate traits, with the GSMR
  effect of each covariate), driving the pinned GCTA 1.95.4 with the 1000 Genomes panel (and, for
  mtCOJO, the EUR or EAS LD scores). `genor setup cojo` installs GCTA. Frequency and N are never
  invented; binary traits need their sample and population prevalence for mtCOJO. New warnings
  `cojo_small_reference` (serious; the panel is far smaller than recommended), `cojo_freq_mismatch`,
  `cojo_variants_without_frequency_or_n`, `cojo_no_significant_variants`, `cojo_chromosome_no_shared_snps`,
  `cojo_binary_trait`, `mtcojo_ldsc_bxy`; new errors `cojo_needs_beta_se`, `cojo_needs_frequency`,
  `cojo_needs_rsid`, `cojo_no_variants`, `mtcojo_few_instruments`, `mtcojo_freq_mismatch`,
  `mtcojo_no_shared_snps`, `mtcojo_ldsc_failed`, `mtcojo_negative_h2`, `mtcojo_no_output`. Both are
  opt-in in `genor plan` and have report sections ("Conditional analysis (COJO)", "Adjusted effects
  (mtCOJO)"). Citation key `mtcojo`.
- GCTA's version is read from its banner (it printed a line of asterisks before).
- `genor plan` (MCP `plan`) asks first how to work: `--mode guided` (ask what to learn and what to leave
  out, then propose only those analyses) or `--mode automatic` (the standard analyses that can run now
  with what is installed; never downloads or installs, still stops for facts only the user has).
  `--want` / `--skip` (repeatable) choose analyses by name. Every `analyses[]` entry has `selected`;
  `next_steps` lists selected analyses only; automatic lists the rest in `available_on_request`. New
  errors `plan_bad_mode` and `plan_unknown_analysis`.
- CI and the nightly suite no longer run on push, pull request or schedule; start them with
  `gh workflow run CI` / `gh workflow run Nightly`.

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
