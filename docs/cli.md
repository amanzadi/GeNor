# CLI reference

Generated from the code by `scripts/gen_cli_docs.py`. Every command accepts `--json` (also the default when stdout is not a terminal). Exit codes: 0 ok, 2 actionable error, 3 a decision for the human is needed, 1 unexpected failure.

### `genor doctor`

Check platform, backends and reference data; say what each missing piece blocks.



### `genor setup`

Choose what to install. No arguments: every component with licences and sizes. With components:
the de-duplicated download and disk total for that choice; add --yes to install.

- `COMPONENTS` (one or more)
- `--yes`, `-y`: Install the chosen components

### `genor version`

Print the GeNor version.



### `genor example`

Copy the bundled simulated GWAS pair (BMI_sim, MDD_sim) for tests and walkthroughs.

- `--out`, `-o`:  (default: `genor_example`)

### `genor plan`

Plan before running: what each analysis needs, what is blocked and why, MR direction options,
and the questions to put to the user. Runs nothing and downloads nothing.

- `PATHS` (one or more)
- `--mode`: guided (ask what to run and what to leave out) or automatic (the standard analyses that can run now).
- `--want`: Analysis to run, e.g. ldsc.h2; repeatable.
- `--skip`: Analysis to leave out; repeatable.

### `genor runs`

List run directories under the current directory.



### `genor mcp`

Start the MCP server on stdio (for Claude Desktop, Claude Code, Codex, opencode).



## `genor sumstats`

Load, QC, lift over summary statistics; where to find GWAS.

### `genor sumstats sources`

Where to find GWAS summary statistics (GeNor never downloads them itself).

- `NAME`

### `genor sumstats load`

Parse a summary statistics file (any common format, GWAS-VCF), standardise, QC, plot.

- `FILE`
- `--trait`: Short trait name, e.g. BMI.
- `--out`, `-o`: Run directory to write (created).
- `--build`: GRCh37 or GRCh38 (inferred if omitted).
- `--ancestry`: EUR, EAS, AFR, AMR, SAS, MID, CSA, or multi.
- `--n`: Total sample size if not in the file.
- `--n-cases`: Number of cases (binary traits).
- `--n-controls`: Number of controls (binary traits).
- `--population-prevalence`: For liability-scale h2.
- `--effect-type`: beta or or (odds ratio).
- `--col`: Column override canonical=FILECOL, repeatable.
- `--maf`: Minimum MAF. (default: `0.01`)
- `--info`: Minimum imputation INFO. (default: `0.8`)
- `--drop-mhc`, `--no-drop-mhc`: Remove chr6:25-34 Mb (default: keep and flag).
- `--allow-large-loss`, `--no-allow-large-loss`: Continue (with a serious warning) when QC removes 90% or more of the variants.
- `--plots`, `--no-plots`: Write Manhattan and QQ plots. (default: `True`)

### `genor sumstats liftover`

Lift a loaded trait to another genome build (UCSC chain files).

- `TRAIT`
- `--to`: GRCh37 or GRCh38
- `--out`, `-o`: Run directory to write (created).

## `genor meta`

Meta-analysis (IVW fixed/random effects, sample-size weighted).

### `genor meta run`

Meta-analyse two or more loaded traits.

- `TRAITS` (one or more)
- `--out`, `-o`: Run directory to write (created).
- `--scheme`: ivw or samplesize (default: `ivw`)
- `--name`: Trait name for the result. (default: `meta`)

## `genor ldsc`

LD score regression: SNP heritability, genetic correlation, partitioned h2, cell types.

### `genor ldsc h2`

SNP heritability with LD score regression.

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--ref`: refdata name of LD scores (default: by trait ancestry)
- `--w`: refdata name of regression weights (default: by trait ancestry)
- `--pop-prev`: Population prevalence (binary traits).
- `--intercept`: Constrain the intercept.

### `genor ldsc rg`

Genetic correlation between two traits with LD score regression.

- `TRAIT1`
- `TRAIT2`
- `--out`, `-o`: Run directory to write (created).
- `--ref`: refdata name of LD scores (default: by trait1 ancestry)
- `--w`: refdata name of regression weights (default: by trait1 ancestry)
- `--pop-prev1`: Population prevalence of trait1 (binary)
- `--pop-prev2`: Population prevalence of trait2 (binary)

### `genor ldsc partitioned`

Partitioned heritability (stratified LDSC, baselineLD v2.2, EUR): enrichment per functional annotation.

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--pop-prev`: Population prevalence (binary traits).

### `genor ldsc cts`

Cell-type / tissue enrichment (LDSC-SEG, baseline v1.2, EUR) with user-supplied cell-type LD scores.

- `TRAIT`
- `--cts-ref`: .ldcts file of a cell-type LD score set (paths in it are relative to its folder)
- `--out`, `-o`: Run directory to write (created).

## `genor clump`

LD clumping into independent loci.

### `genor clump run`

Clump a trait into independent index variants.

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--mode`: plink (LD panel) or distance (no LD; approximate) (default: `plink`)
- `--preset`: loci (r2 0.1, 250 kb) or mr (r2 0.001, 10 Mb) (default: `loci`)
- `--p1`: Index p-value threshold (preset default 5e-8)
- `--r2`: LD r2 threshold (preset default)
- `--kb`: Window in kb (preset default)
- `--panel`: refdata name, e.g. g1000-eur

## `genor cojo`

GCTA conditional analysis: independent signals (COJO) and mtCOJO adjustment.

### `genor cojo run`

Stepwise selection of independent signals with joint effects (GCTA-COJO, 1000G LD).

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--p`: Selection p-value (GCTA --cojo-p) (default: `5e-08`)
- `--window-kb`: Collinearity window in kb (GCTA --cojo-wind) (default: `10000`)
- `--collinear`: Collinearity r2 cut-off (GCTA --cojo-collinear) (default: `0.9`)
- `--panel`: LD panel (default: from the trait's ancestry)
- `--region`: chr:start-end; default: every chromosome with a hit

### `genor cojo mt`

mtCOJO: effects on the target trait adjusted for covariate traits (GCTA, EUR and EAS).

- `--target`: Trait to adjust (trait directory)
- `--covariate`: Trait to adjust for; repeatable
- `--out`, `-o`: Run directory to write (created).
- `--gwas-thresh`: Instrument p-value (GCTA --gwas-thresh) (default: `5e-08`)
- `--clump-r2`: Instrument clumping r2 (GCTA --clump-r2) (default: `0.05`)
- `--panel`: LD panel (default: from the trait's ancestry)

## `genor gsem`

Genomic SEM: multivariable LDSC and structural equation models (GenomicSEM in GeNor's private R: genor setup r).

### `genor gsem ldsc`

Multivariable LDSC (GenomicSEM::ldsc): genetic covariance S, its sampling covariance V, rg, h2.

- `TRAITS` (one or more)
- `--out`, `-o`: Run directory to write (created).

### `genor gsem model`

Fit a structural equation model to a gsem ldsc run: parameters, standardised estimates and fit.

- `LDSC_RUN`
- `--out`, `-o`: Run directory to write (created).
- `--common-factor`, `--no-common-factor`: One factor on every trait (GenomicSEM::commonfactor)
- `--model`: lavaan model syntax file naming the traits of the ldsc run (GenomicSEM::usermodel)
- `--estimation`: DWLS or ML (default: `DWLS`)

## `genor mr`

Two-sample Mendelian randomisation with STROBE-MR report.

### `genor mr run`

Instrument selection, harmonisation, IVW/Egger/median/mode, diagnostics, plots, STROBE-MR.

- `--exposure`: Loaded exposure trait directory.
- `--outcome`: Loaded outcome trait directory.
- `--out`, `-o`: Run directory to write (created).
- `--p-threshold`: Instrument p-value threshold. (default: `5e-08`)
- `--clump-mode`: plink or distance (default: `plink`)
- `--panel`: LD panel refdata name (default from ancestry, e.g. g1000-eur)
- `--clump-r2`: Clumping r2 for instruments (default: `0.001`)
- `--clump-kb`: Clumping window (kb) (default: `10000`)
- `--instruments`: File whose first column lists instrument rsIDs.
- `--exclude-mhc`, `--no-exclude-mhc`: Drop instruments in chr6:25-34 Mb (default: keep)
- `--overlap`: Sample overlap stated by the user: none|partial|substantial|unknown
- `--nboot`: Bootstrap replicates (weighted median/mode SE) (default: `1000`)
- `--seed`: Random seed (default: `1`)

## `genor pleio`

condFDR / conjFDR with pleioFDR (Python port).

### `genor pleio run`

condFDR (trait1 conditional on trait2) or conjFDR (shared loci).

- `TRAIT1`
- `TRAIT2`
- `--out`, `-o`: Run directory to write (created).
- `--stat`: condfdr or conjfdr (default: `condfdr`)
- `--fdr`: Threshold (default 0.01 condFDR, 0.05 conjFDR)
- `--randprune-n`:  (default: `500`)
- `--seed`:  (default: `1`)
- `--keep-mhc`, `--no-keep-mhc`: Do not exclude the MHC
- `--prepare-only`, `--no-prepare-only`: Write MAT files and config, don't run
- `--ref-mat`: Existing pleioFDR reference .mat (instead of refdata)
- `--template`: Existing 9545380.ref SNP template (instead of refdata)

## `genor finemap`

Fine-mapping (ABF, single causal variant; SuSiE-RSS, several).

### `genor finemap abf`

Wakefield ABF fine-mapping with a credible set.

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--region`: chr:start-end
- `--lead`: Lead variant ID; region = lead +/- window
- `--window-kb`:  (default: `500`)
- `--p1`: Prior per variant (default: `0.0001`)
- `--level`: Credible set level (default: `0.95`)

### `genor finemap susie`

SuSiE-RSS fine-mapping (several causal variants) with LD from the 1000 Genomes panel.

- `TRAIT`
- `--out`, `-o`: Run directory to write (created).
- `--region`: chr:start-end
- `--lead`: Lead variant ID; region = lead +/- window
- `--window-kb`:  (default: `500`)
- `--L`: Maximum number of causal signals (SuSiE L) (default: `10`)
- `--coverage`: Credible set coverage (default: `0.95`)
- `--min-abs-corr`: Minimum purity (min |r|) to report a credible set (default: `0.5`)
- `--panel`: LD panel (default: from the trait's ancestry)

## `genor coloc`

Colocalisation (coloc ABF; coloc-SuSiE).

### `genor coloc abf`

Colocalisation of two traits in a region (coloc.abf).

- `TRAIT1`
- `TRAIT2`
- `--out`, `-o`: Run directory to write (created).
- `--region`: 
- `--lead`: 
- `--window-kb`:  (default: `500`)
- `--p1`:  (default: `0.0001`)
- `--p2`:  (default: `0.0001`)
- `--p12`:  (default: `1e-05`)

### `genor coloc susie`

coloc-SuSiE: colocalise every pair of SuSiE credible sets of two traits.

- `TRAIT1`
- `TRAIT2`
- `--out`, `-o`: Run directory to write (created).
- `--region`: 
- `--lead`: 
- `--window-kb`:  (default: `500`)
- `--L`: Maximum number of causal signals (SuSiE L) (default: `10`)
- `--coverage`: Credible set coverage (default: `0.95`)
- `--min-abs-corr`: Minimum purity (min |r|) to report a credible set (default: `0.5`)
- `--p1`:  (default: `0.0001`)
- `--p2`:  (default: `0.0001`)
- `--p12`: coloc.susie default 5e-6 (coloc abf uses 1e-5) (default: `5e-06`)
- `--panel`: LD panel (default: from the trait's ancestry)

## `genor magma`

MAGMA gene / gene-set / gene-property analysis (user-installed MAGMA).

### `genor magma gene`

MAGMA gene-based analysis.

- `TRAIT`
- `--gene-loc`: MAGMA gene location file
- `--ref-bfile`: MAGMA reference prefix, e.g. g1000_eur
- `--out`, `-o`: Run directory to write (created).
- `--up-kb`:  (default: `35`)
- `--down-kb`:  (default: `10`)

### `genor magma sets`

MAGMA gene-set or gene-property (cell type / tissue) analysis.

- `GENES_RAW`
- `--out`, `-o`: Run directory to write (created).
- `--set-annot`: Gene-set file (e.g. MSigDB)
- `--covar`: Gene-property file (e.g. tissue/cell-type expression)

## `genor genes`

Loci to genes, then STRING network, g:Profiler enrichment and GTEx expression.

### `genor genes run`

Nearest protein-coding gene per locus (Ensembl), STRING network, g:Profiler enrichment and,
if installed, GTEx tissue expression. The report shows these as interactive tabs.

- `--out`, `-o`: Run directory to write (created).
- `--loci`: Run directory of genor clump run (or its index_variants.tsv)
- `--gene`: Gene symbol, repeatable (instead of --loci)
- `--genes-file`: File with gene symbols, one per line (instead of --loci)
- `--build`: GRCh37 | GRCh38 (default: the clumped trait's build)
- `--top`: Map at most this many loci, smallest p first (default: `50`)
- `--window-kb`: Search window around each index variant (default: `500`)
- `--required-score`: STRING confidence cut-off (0-1000) (default: `700`)
- `--sources`: g:Profiler sources, comma-separated, e.g. GO:BP,REAC
- `--background`: File with background genes, one per line

### `genor genes map`

Per locus and gene, the evidence types that support it: nearest gene, coding consequence (Ensembl VEP),
Open Targets L2G and eQTLs (eQTL Catalogue), for the candidate variants of each locus. Queries online services.

- `--loci`: Run directory of genor clump run (or its index_variants.tsv)
- `--out`, `-o`: Run directory to write (created).
- `--finemap`: Run directory of genor finemap susie or abf, repeatable; its credible sets replace the index variant
- `--qtl-dataset`: eQTL Catalogue dataset ID, repeatable (genor lookup qtl-datasets)
- `--build`: GRCh37 | GRCh38 (default: the clumped trait's build)
- `--top`: Map at most this many loci, smallest p first (default: `50`)
- `--window-kb`: Search window around each index variant (default: `500`)
- `--qtl-p`: eQTL nominal p-value threshold at a candidate variant (default: `1e-05`)

## `genor qtl`

eQTL Catalogue summary statistics as loaded traits for colocalisation.

### `genor qtl fetch`

One gene's eQTL summary statistics in a region (GRCh38, from the eQTL Catalogue) as a trait directory for
genor coloc. Reads only the region, over HTTPS.

- `--dataset`: eQTL Catalogue dataset ID, e.g. QTD000001
- `--gene`: Gene symbol or Ensembl ID
- `--region`: chr:start-end, at most 1 Mb
- `--build`: GRCh37 | GRCh38 of the region (asked if missing; GRCh37 is lifted)
- `--ancestry`: Ancestry of the dataset's samples (the table does not say)
- `--out`, `-o`: Run directory to write (created).

## `genor lookup`

Open Targets, Ensembl, STRING, g:Profiler, eQTL Catalogue and GTEx lookups.

### `genor lookup search`

Search Open Targets for a gene, disease, variant or study ID.

- `TERM`
- `--entity`: target | disease | variant | study
- `--n`: Number of hits (default: `5`)

### `genor lookup target`

Open Targets target summary with top associated diseases and tractability.

- `ENSEMBL_ID`
- `--n`:  (default: `10`)

### `genor lookup disease`

Open Targets top targets for a disease (EFO/MONDO ID).

- `EFO_ID`
- `--n`:  (default: `25`)

### `genor lookup variant`

Open Targets credible sets and L2G genes that include a variant.

- `VARIANT_ID`
- `--n`:  (default: `10`)

### `genor lookup coloc`

Open Targets colocalisations for a credible set (studyLocusId).

- `STUDY_LOCUS_ID`
- `--n`:  (default: `20`)

### `genor lookup vep`

Ensembl VEP consequences and genes for up to 200 rsIDs.

- `RSIDS` (one or more)
- `--build`:  (default: `GRCh38`)

### `genor lookup genes`

Genes overlapping a region (Ensembl).

- `--region`: chr:start-end
- `--build`:  (default: `GRCh37`)

### `genor lookup string`

STRING v12 protein interaction network and PPI enrichment for a gene list.

- `GENES` (one or more)
- `--required-score`:  (default: `700`)

### `genor lookup enrich`

g:Profiler enrichment (GO, Reactome, KEGG, HPA).

- `GENES` (one or more)
- `--background`: File with background genes, one per line
- `--sources`: Comma-separated, e.g. GO:BP,REAC

### `genor lookup qtl-datasets`

eQTL Catalogue datasets that can be read by region (tabix over HTTPS), with their file URLs.

- `--study`: Text in the study name, or a QTS ID
- `--tissue`: Text in the tissue, cell type, sample group or condition
- `--method`: ge (gene expression), exon, tx, txrev, leafcutter, microarray, aptamer
- `--refresh`, `--no-refresh`: Download the dataset table again

### `genor lookup qtl`

eQTL Catalogue associations in a region or at one variant (GRCh38 coordinates in the result).

- `--dataset`: eQTL Catalogue dataset ID
- `--region`: chr:start-end, at most 1 Mb
- `--variant`: rsID or chr:pos
- `--gene`: Gene symbol or Ensembl ID
- `--build`: GRCh37 | GRCh38 of a region or chr:pos (asked if missing; GRCh37 is lifted)
- `--n`: Rows to return, smallest p first (default: `25`)

### `genor lookup gtex-eqtl`

Significant single-tissue eQTLs of a gene from the GTEx Portal (GRCh38).

- `GENE`
- `--dataset`: gtex_v10 or gtex_v8 (default: `gtex_v10`)
- `--tissue`: GTEx tissue ID, e.g. Liver

## `genor report`

Build reports from run directories.

### `genor report build`

Combine run directories into report.md + report.html with all citations and warnings.

- `RUN_DIRS` (one or more)
- `--out`, `-o`:  (default: `genor_report.md`)
- `--title`:  (default: `GeNor analysis report`)

## `genor refdata`

Reference data (LD scores, LD panels, chain files).

### `genor refdata list`

Reference datasets, sizes and whether they are downloaded.



### `genor refdata fetch`

Download reference datasets (checksum-verified).

- `NAMES` (one or more)
- `--yes`, `-y`: Confirm large downloads
- `--allow-unpinned`, `--no-allow-unpinned`: Allow datasets without a pinned checksum

### `genor refdata remove`

Delete a downloaded dataset.

- `NAME`

## `genor backend`

External tools (PLINK 2, GCTA, SMR, MAGMA, pleioFDR, micromamba, GeNor's private R).

### `genor backend list`

External tools and how to enable the missing ones.



### `genor backend install`

Download a pinned, redistributable binary (plink2, gcta, smr).

- `NAME`

### `genor backend add`

Register a tool you installed yourself (e.g. MAGMA).

- `NAME`
- `PATH`

### `genor backend remove`

Forget a registered tool.

- `NAME`

## `genor job`

Background jobs for long analyses.

### `genor job submit`

Run any genor command in the background: genor job submit -- ldsc rg A B --out R



### `genor job status`

Job state (running / done / failed / cancelled).

- `JOB_ID`

### `genor job result`

The finished job's result JSON.

- `JOB_ID`

### `genor job logs`

Last lines of the job's stdout/stderr.

- `JOB_ID`
- `--n`:  (default: `50`)

### `genor job cancel`

Stop a running job.

- `JOB_ID`

### `genor job list`

Recent jobs.

- `--limit`:  (default: `20`)

## `genor skills`

Agent skills: list, show, install for Claude/Codex/opencode.

### `genor skills list`

Skills shipped with GeNor.



### `genor skills show`

Print a skill (or a reference file: <skill>/references/<file>.md).

- `TOPIC`

### `genor skills install`

Copy GeNor's skills to .claude/skills or .agents/skills.

- `--agent`: claude | codex | opencode (default: `claude`)
- `--scope`: project | user (default: `project`)
- `--dest`: Explicit target directory
- `--force`, `--no-force`: 
