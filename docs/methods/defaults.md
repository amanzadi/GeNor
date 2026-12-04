# Defaults and validation status

This page lists the defaults GeNor applies and the reason for each. Every method has its own page
with requirements, inputs and outputs, how to read the result, warnings and references: start from
the [methods overview](index.md). The skills in `skills/` hold the same knowledge for AI
agents, including the points where an agent must stop and ask you.

## Where each method is described

| Area | Page | Implementation |
|---|---|---|
| Loading, QC, liftover | [sumstats](sumstats.md) | native; UCSC chain files for liftover |
| Meta-analysis | [meta-analysis](meta-analysis.md) | native (METAL cannot be redistributed) |
| Heritability, genetic correlation, partitioned h2, cell types | [ldsc](ldsc.md) | vendored LDSC regression code + Zenodo reference files |
| Clumping | [clumping](clumping.md) | PLINK 2 with 1000 Genomes panels |
| Mendelian randomisation | [mendelian-randomisation](mendelian-randomisation.md) | native |
| condFDR / conjFDR | [pleiofdr](pleiofdr.md) | pleioFDR Python port |
| Fine-mapping | [fine-mapping](fine-mapping.md), [susie](susie.md) | native (Wakefield ABF; SuSiE-RSS with PLINK 2 LD from 1000 Genomes panels) |
| Conditional analysis, mtCOJO | [cojo](cojo.md) | GCTA (pinned binary) with 1000 Genomes panels; mtCOJO also with LD scores |
| Genomic SEM | [genomic-sem](genomic-sem.md) | GenomicSEM (pinned commit) in GeNor's private R, with the LDSC reference files |
| Colocalisation | [colocalisation](colocalisation.md) | native (coloc ABF; coloc-SuSiE) |
| MAGMA | [magma](magma.md) | your own copy of MAGMA |
| Genes, networks, pathways, tissues, cell types | [genes](genes.md) | Ensembl, STRING, g:Profiler, GTEx, Human Protein Atlas |
| eQTL lookups, gene mapping | [qtl-and-gene-mapping](qtl-and-gene-mapping.md) | eQTL Catalogue (tabix), Ensembl VEP, Open Targets |
| Lookups | [lookups](lookups.md) | Open Targets, Ensembl, STRING, g:Profiler |
| Reports | [report](report.md) | native |

## Defaults and why

| Method | Setting | Default | Reason |
|---|---|---|---|
| Load | MAF | at least 0.01, if a frequency column exists | LD panels of about 500 people do not tag rarer variants; rare-variant estimates are noisy. |
| Load | INFO | at least 0.8, if the column exists | Poorly imputed variants add noise. LDSC applies its own stricter filter (0.9). |
| Load | Duplicates | keep the row with the smallest P | One row per variant. |
| Load | MHC, palindromic SNPs | kept and flagged | Resolved later (harmonisation) or excluded where a method needs it. |
| Load | Variant loss | over 30% removed: serious warning; over 50%: serious warning and a question for you; 90% or more: stops (`--allow-large-loss`) | A mis-detected column or wrong build is the usual cause. |
| Load | Build | inferred from about 4,000 marker SNPs with known GRCh37 and GRCh38 positions | Never guessed silently; asked when it cannot be inferred. |
| Meta-analysis | Scheme | fixed-effect inverse variance, plus DerSimonian-Laird random effects, Q and I-squared | The standard GWAS test, with heterogeneity next to it. |
| LDSC | Munging | SNVs only, no strand-ambiguous SNPs, INFO at least 0.9 and MAF above 0.01 when present, N at least N90/1.5 | As `munge_sumstats.py`. |
| LDSC | Regression | 200 jackknife blocks; two-step estimator (chi-squared cut-off 30) for h2 with a free intercept | As `ldsc.py`. |
| LDSC | Reference | 1000 Genomes Phase 3 HapMap3 LD scores for EUR or EAS; Pan-UKB (UK Biobank in-sample) HapMap3 LD scores for AFR, AMR and SAS (CSA scores, serious warning); chosen by the trait's ancestry | No other ancestry has scores in GeNor; CSA for SAS is the only stand-in, and it is flagged. |
| S-LDSC (`ldsc partitioned`) | Model | baselineLD v2.2 (97 annotations), EUR; overlap and shares over 1000G SNPs with MAF > 5%; chi-squared below max(0.001 x max N, 80); no two-step estimator | As `ldsc.py --overlap-annot --frqfile-chr --print-coefficients`; baselineLD v2.2 is the model its authors recommend for enrichment. |
| LDSC-SEG (`ldsc cts`) | Model | cell-type + control LD scores you supply, with the baseline v1.2 model (53 annotations), EUR; one-sided p of the cell-type coefficient | As `ldsc.py --h2-cts`; baseline v1.2 is the model its authors recommend for ranking cell types. |
| LDSC | Liability scale | needs the sample prevalence (from case and control counts) and your population prevalence | The case fraction of a GWAS is not the population prevalence. |
| Clumping | `loci` preset | p 5e-8, r-squared 0.1, 250 kb | Independent signals for locus work. |
| Clumping | `mr` preset | p 5e-8, r-squared 0.001, 10,000 kb | TwoSampleMR defaults. |
| Clumping | Panel | 1000 Genomes Phase 3 matching the trait's ancestry (EUR, EAS, AFR, AMR, SAS) | Nothing falls back to EUR. `--mode distance` keeps the strongest variant per window with no LD, always with a serious warning. |
| MR | Instruments | p below 5e-8, `mr` clumping | Genome-wide significance limits weak instruments. |
| MR | Harmonisation | TwoSampleMR `action = 2`: palindromic SNPs with MAF above 0.42 dropped | Strand cannot be inferred near 0.5. |
| MR | Main estimator | IVW with multiplicative random effects | Efficient with valid instruments; SEs absorb heterogeneity. |
| MR | Sensitivity | MR-Egger, weighted median, weighted and simple mode, IVW fixed effects, Wald ratios, leave-one-out, Cochran's Q, Steiger, F statistics | Each is consistent under different pleiotropy assumptions. |
| MR | Bootstrap | 1000 replicates, seed 1 | SEs for the median and mode; reproducibility. |
| MR | Sample overlap | asked unless `--overlap` is given | Overlap biases towards the observational estimate when instruments are weak. |
| condFDR / conjFDR | Thresholds | condFDR 0.01, conjFDR 0.05 | Convention of the pleioFDR literature. |
| condFDR / conjFDR | Pruning, MHC | 500 random prunings; MHC excluded; seed 1 | Limits LD-driven inflation; the MHC distorts the estimates. |
| Fine-mapping | Prior | 1e-4 per variant; effect SD 0.15 x sdY (quantitative) or 0.2 (case-control); 95% credible set | Wakefield; coloc defaults. |
| SuSiE-RSS | Model | L = 10, coverage 0.95, purity (minimum absolute correlation) 0.5, 500 kb window each side of the lead, prior variance estimated (optim), residual variance fixed | susieR 0.14.2 `susie_rss` defaults. LD comes from the 1000 Genomes panel of the trait's ancestry. |
| COJO | Thresholds | p 5e-8, window 10,000 kb, collinearity r-squared 0.9 | GCTA's own defaults. The 1000G panels are small, so every run warns (`cojo_small_reference`). |
| mtCOJO | Thresholds | instruments p 5e-8, clumping r-squared 0.05 | GCTA's own defaults; EUR and EAS only (LD scores). |
| Genomic SEM | Estimation | DWLS; `sep_weights = TRUE`, `stand = TRUE`; sample prevalence cases / total (0.5 if N is effective N); warn when h2 z < 4 | GenomicSEM's defaults and guidance; EUR and EAS only. |
| Colocalisation | Priors | p1 = p2 = 1e-4, p12 = 1e-5 | coloc defaults. |
| coloc-SuSiE | Priors | p1 = p2 = 1e-4, p12 = 5e-6 | coloc.susie defaults. |
| MAGMA | Annotation window | 35 kb upstream, 10 kb downstream | Common in MAGMA analyses. |
| Genes | Mapping | nearest protein-coding gene within 500 kb, at most 50 loci by smallest P | A heuristic, not evidence of causality. |
| Genes | STRING, g:Profiler | score of at least 700; g:SCS correction at 0.05; all annotated genes as background unless you give one | STRING high confidence; the default background is usually too broad for GWAS genes, so GeNor warns. |
| Gene mapping | Candidate variants, eQTL threshold | SuSiE credible sets, else the ABF 95% set, else the index variant; at most 10 per locus; eQTL nominal p < 1e-5 | Counts evidence types per gene (no composite score); the threshold is lenient on purpose and an eQTL is not colocalisation. |
| eQTL Catalogue | Reading | regions of at most 1 Mb; 2 s between tabix requests; GRCh38 | EBI blocks bursts of tabix requests; ancestry and build are asked. |
| Lookups | Rate limits | at least 1 s between STRING requests; retries up to three times | Polite use of public services. |

The GTEx and Human Protein Atlas expression in `genor genes run` is shown as is, without a test.
Tissue and cell-type tests are [LDSC-SEG](ldsc.md#cell-type-enrichment-ldsc-seg) (`genor ldsc cts`,
with cell-type LD scores you supply) and the [MAGMA](magma.md) gene-property analysis.

## Validation status

| Method | Checked against | Details |
|---|---|---|
| MR estimators | TwoSampleMR 0.7.14 | [Validation](../validation.md) |
| Meta-analysis | R `meta` 9.0.0 | [Validation](../validation.md) |
| coloc ABF (both sdY routes), fine-mapping ABF (sdY fixed at 1) | coloc 5.2.3 | [Validation](../validation.md) |
| SuSiE-RSS, coloc-SuSiE | susieR 0.14.2, coloc 5.2.3 | [Validation](../validation.md) |
| LDSC h2, rg, partitioned h2, `--h2-cts` | original `ldsc.py` | [Validation](../validation.md) |
| condFDR via pleioFDR | pleioFDR on its demo data | [Validation](../validation.md) |
| Loading and QC, liftover | unit tests (no external reference) | [Loading page](sumstats.md#validation) |
| COJO, mtCOJO | GCTA is run, not reimplemented; unit tests with a fake `gcta64`, and a real-binary smoke run ([page](cojo.md#validation)) | [Validation](../validation.md) |
| Genomic SEM | GenomicSEM is run, not reimplemented; fake `Rscript` unit tests and a slow real-R comparison with `genor ldsc rg` ([page](genomic-sem.md#validation)) | [Validation](../validation.md) |
| PLINK clumping, MAGMA, lookups, genes | PLINK, MAGMA and the services themselves; no golden test of GeNor's part | [Validation](../validation.md) |

Every page ends with its references and DOIs; the list GeNor records in run manifests is in
`src/genor/citations.toml`.
