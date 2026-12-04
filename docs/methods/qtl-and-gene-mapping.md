# eQTL Catalogue and gene mapping

Three things in one page, because they feed each other: reading **eQTL summary statistics** from the
eQTL Catalogue (`genor lookup qtl-datasets`, `genor lookup qtl`), turning one gene's eQTLs in a region
into a **trait for colocalisation** (`genor qtl fetch`), and collecting the **evidence behind each gene
of each locus** (`genor genes map`).

## What it answers

- **Which eQTL datasets exist, and what do they say at this region or variant?** `lookup qtl-datasets`
  lists the datasets (study, tissue or cell type, condition, quantification method, sample size).
  `lookup qtl` returns the associations in a region or at one variant.
- **Is the GWAS signal here the same as this gene's eQTL signal?** `qtl fetch` writes one gene's
  summary statistics in a region as an ordinary [loaded trait](sumstats.md). Give it to
  [`genor coloc abf`](colocalisation.md) or `coloc susie` with the GWAS trait.
- **Which gene does a locus act through?** `genes map` lists, for each locus, the genes with any of four
  kinds of evidence and counts how many kinds support each gene:

| Evidence | Source | Column |
|---|---|---|
| Positional | The nearest protein-coding gene to the index variant (Ensembl), within `--window-kb` | `nearest`, `distance_bp` |
| Consequence | A protein-coding consequence (stop gained, frameshift, splice acceptor or donor, stop lost, start lost, in-frame indel, missense, protein altering) of a candidate variant in the gene (Ensembl VEP, rsIDs only) | `coding_consequence`, `coding_variant` |
| L2G | The highest Open Targets locus-to-gene score among the credible sets that contain a candidate variant | `l2g_score`, `l2g_study`, `l2g_trait` |
| eQTL | A candidate variant with p below `--qtl-p` for the gene in an eQTL Catalogue dataset you name | `eqtl_best_p`, `eqtl_best_dataset`, `eqtl_best_variant`, `eqtl_direction`, `eqtl_datasets` |

`n_evidence` is the number of evidence types (0 to 4) that support the gene. Genes are **prioritised
by the number of supporting evidence types**. GeNor builds no composite score and does not name a
causal gene: the four kinds of evidence are not independent (L2G itself uses distance and eQTLs), and
none of them shows that the gene mediates the trait.

## Requirements

| Item | What it must contain |
|---|---|
| Internet | `lookup qtl`, `qtl fetch` and `genes map --qtl-dataset` read the eQTL Catalogue from `ftp.ebi.ac.uk` over HTTPS; `genes map` also uses Ensembl and Open Targets. No account, key or token. |
| pysam | A core dependency (htslib reads the tabix files). Wheels exist for Linux and macOS (checked on macOS arm64, pysam 0.24.1). |
| `lookup qtl` | `--dataset ID` and a region (`--region chr:start-end`, at most 1 Mb) or a variant (`--variant` rsID or `chr:pos`). **The build of a region or `chr:pos` is asked, never assumed**: pass `--build GRCh37` or `GRCh38`. GRCh37 coordinates are lifted to GRCh38 and need `genor setup liftover`. |
| `qtl fetch` | `--dataset`, `--gene` (symbol or Ensembl ID), `--region`, `--build`, and **`--ancestry`**: the eQTL Catalogue table does not state the ancestry of a dataset's samples, so GeNor asks. The population assignments per study are in the [eQTL-Catalogue-resources](https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources) repository (`data_tables/population_assignments.tsv`). |
| `genes map` | The run directory of `genor clump run` (it must record the clumped trait), whose index variants carry `variant_id`. Optional: `--finemap` run directories of `genor finemap susie` or `abf` of the **same trait**, and `--qtl-dataset` IDs. A GRCh37 trait needs `genor setup liftover` (Open Targets and the eQTL files are GRCh38). |

## The eQTL Catalogue data

GeNor reads the **tabix-indexed summary statistics** of the uniformly processed datasets, with the
table `tabix/tabix_ftp_paths.tsv` of the `eQTL-Catalogue/eQTL-Catalogue-resources` repository
(release 7; 758 datasets in 42 studies when checked on 2026-12-04). The table is cached under the
GeNor data directory for 30 days (`lookup qtl-datasets --refresh` downloads it again). Each file is
read in place by region; only its small `.tbi` index (1 to 2 MB) is downloaded, once, into the same
directory. The files are GRCh38, one dataset per study, tissue or cell type, condition and
quantification method (`ge` is gene expression; `exon`, `tx`, `txrev` and `leafcutter` have several
molecular traits per gene).

| File column | GeNor column | Note |
|---|---|---|
| `rsid` (else `variant`) | `variant_id` | The dbSNP v151 rsID; the `chr_pos_ref_alt` string when there is none. |
| `chromosome`, `position` | `chromosome`, `base_pair_location` | GRCh38; X is coded 23, as elsewhere in GeNor. |
| `alt`, `ref` | `effect_allele`, `other_allele` | The file's alt allele is the effect allele (`Columns.md`). |
| `beta`, `se`, `pvalue` | `beta`, `standard_error`, `p_value` | Slope of the normalised expression; the units are not those of a GWAS. |
| `ac / an` | `effect_allele_frequency` | `ac` is the alt allele count, `an` the number of alleles. |
| `an / 2` | `n` | Documented as the sample size for autosomal variants. |
| `molecular_trait_id`, `gene_id` | same | Kept. |

**GTEx.** The table carries GTEx **v8** (study `GTEx`, 245 datasets, 49 tissues). The repository's
release 8 metadata (`dataset_metadata_r8.tsv`) lists GTEx **v10** (`GTEx_v10`, 294 datasets) and the
FTP server holds `r8_beta` files, but those are **parquet files, not tabix**, and GeNor does not read
them by region. For GTEx v10 there is a separate lookup, `genor lookup gtex-eqtl GENE --dataset gtex_v10`
(MCP `lookup_gtex_eqtl`), which asks the GTEx Portal API v2 (open, no account) for the gene's
**significant single-tissue eQTLs**: tissue, rsID, GRCh38 position, p-value and normalised effect
size (alt allele), first 250 rows. It gives no standard error or frequency, so it cannot feed
colocalisation; it is a lookup only. GeNor does not use the GTEx requester-pays buckets.

## How to run it

```bash
genor lookup qtl-datasets [--study TEXT] [--tissue TEXT] [--method ge] [--refresh]
genor lookup qtl --dataset QTD000001 (--region CHR:START-END | --variant RSID_OR_CHR:POS) [--gene G] [--build GRCh37|GRCh38] [--n 25]
genor lookup gtex-eqtl GENE [--dataset gtex_v10|gtex_v8] [--tissue Liver]
genor qtl fetch --dataset ID --gene G --region CHR:START-END --build B --ancestry A [--out DIR]
genor genes map --loci CLUMP_RUN_DIR [--finemap RUN_DIR ...] [--qtl-dataset ID ...] [options]
```

| Option (`genes map`) | Default | Meaning |
|---|---|---|
| `--loci` | required | Run directory of `genor clump run`. |
| `--finemap` | none | Fine-mapping run directories (repeatable). |
| `--qtl-dataset` | none | eQTL Catalogue dataset IDs (repeatable). |
| `--build` | the clumped trait's build | Asked if it cannot be found. |
| `--top` | 50 | Map at most this many loci, smallest p first. |
| `--window-kb` | 500 | Window for the nearest gene; at most 2500. |
| `--qtl-p` | 1e-5 | Nominal eQTL p-value at a candidate variant that counts as evidence. |
| `--out`, `-o` | `genor_runs/genes_map` | Run directory. |

MCP: `lookup_qtl_datasets`, `lookup_qtl`, `lookup_gtex_eqtl`, and
`run_analysis("qtl.fetch", {"dataset": "QTD000116", "gene": "PCSK9", "region": "1:55000000-55100000", "build": "GRCh38", "ancestry": "EUR"})`,
`run_analysis("genes.map", {"loci": "runs/clump", "finemap": ["runs/susie"], "qtl_dataset": ["QTD000116"]})`.

### The candidate variants of a locus

For each locus (the index variant of the clump run) the candidate variants are, in this order:

1. the **SuSiE credible sets** (`genor finemap susie`) of any `--finemap` run whose region contains
   the index variant, all sets together, best posterior first;
2. else the **ABF credible set** (`genor finemap abf`): the smallest set of variants whose
   renormalised posteriors reach the run's credible-set level (95%), as that command defines it;
3. else the **index variant** alone.

`candidate_source` records which was used. At most **10** candidate variants per locus (those with
the highest posterior) go to Ensembl VEP, Open Targets and the eQTL files; the run says so
(`genes_map_variants_capped`).

### How each evidence type is collected

- **Consequence.** VEP is asked for the candidate rsIDs only (variants without an rsID are skipped).
  Only the protein-coding consequences listed above count; synonymous and non-coding consequences do
  not add a gene.
- **L2G.** Open Targets needs the GRCh38 `CHR_POS_REF_ALT`. A GRCh37 trait is lifted. The GWAS file
  does not say which allele is the reference, so both orders are tried. For each variant the first
  25 credible sets Open Targets returns are read (API order, not ranked), and each set's top 3
  predicted genes. Those credible sets come from **any study**, not necessarily your trait: the
  study and trait of the best score are in `l2g_study` and `l2g_trait`. L2G is a model score, not a
  probability that the gene is causal.
- **eQTL.** For each dataset and candidate variant, the rows at that position are read (one tabix
  request per variant and dataset, at least 2 s apart because EBI treats bursts as an attack).
  Rows with p below `--qtl-p` are aligned to the GWAS effect allele with the same harmonisation as MR
  (strand flips and palindromic variants resolved by frequency); rows that cannot be aligned are
  dropped and counted (`genes_map_eqtl_unaligned`). `eqtl_direction` is `same` when the eQTL effect
  (on the GWAS effect allele) has the same sign as the GWAS effect, otherwise `opposite`, for the
  strongest eQTL.

### Reading an eQTL next to a GWAS locus

An eQTL at a candidate variant says the variant is associated with the gene's expression. It does
**not** say the GWAS and the eQTL share a causal variant: both signals can lie on different variants
in linkage disequilibrium. To test that, fetch the gene and colocalise:

```bash
genor qtl fetch --dataset QTD000116 --gene PCSK9 --region 1:55000000-55100000 --build GRCh38 --ancestry EUR --out runs/eqtl_pcsk9
genor sumstats liftover runs/ldl --to GRCh38 --out runs/ldl38        # if the GWAS is GRCh37
genor coloc abf runs/ldl38 runs/eqtl_pcsk9 --region 1:55000000-55100000
```

`qtl fetch` records the trait as GRCh38 and quantitative, with the ancestry you stated and `n` from
the file (`an / 2`; the table's sample size is in the run summary). It reads one gene: a dataset
whose quantification method has several molecular traits per gene (`exon`, `tx`, `leafcutter`) stops
with `qtl_not_gene_level`; use a `ge` dataset. If the GWAS is GRCh37, lift one side with
`genor sumstats liftover` (coloc stops with `build_mismatch` otherwise).

## Defaults and why

| Choice | Value | Why |
|---|---|---|
| `--qtl-p` | 1e-5 | Nominal, not corrected: a candidate variant is one of a few, and the eQTL Catalogue provides nominal p-values only. It is a lenient filter for "any eQTL signal here"; raise the bar yourself in the table. |
| Candidate cap | 10 variants per locus | Each variant costs a tabix request per dataset and Open Targets queries; credible sets are usually smaller. |
| Open Targets credible sets | first 25 per variant | The API does not rank them; the study of the best score is reported. |
| Region cap | 1 Mb | A 100 kb window of one dataset holds tens of thousands of rows (every gene whose cis window overlaps). |
| Tabix pacing | 2 s between requests, 5 attempts | EBI asks for one request every couple of seconds; some handles come back without range support, and a new handle usually works. |
| Ancestry, build | asked | Not in the table; never guessed. |

## Outputs

`qtl fetch`: a trait directory (`sumstats.parquet`, `sumstats.json`, the usual QC in `result.json`)
plus `qtl_rows.tsv`, the rows as read.

`genes map`: `gene_map.tsv`, one row per locus and gene, sorted by locus (smallest p first) then by
`n_evidence`: `locus`, `chromosome`, `base_pair_location`, `candidate_source`, `n_candidates`, `gene`,
`gene_id`, `n_evidence`, and the columns of the table above. The run summary has a per-locus list
(candidate source, number of genes, the top genes with their `n_evidence`) and the lookup failures.
The [report](report.md) shows the table and the per-locus summary in "Genes, network and pathways".

## What to be aware of

**Decisions left to you.** Which eQTL datasets are relevant to the trait (tissue, cell type,
condition); the ancestry of a dataset's samples; which gene and region to fetch; whether a
nominal-p eQTL is enough to count as evidence.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `genes_map_lookup_failed` | warning | A service (Ensembl, Open Targets, an eQTL dataset) failed for some loci; its evidence is missing or partial. Named in `details.service`. Rerun later. |
| `genes_map_unliftable` | warning | Candidate variants that do not lift from GRCh37 were left out of the Open Targets and eQTL lookups. |
| `genes_map_eqtl_unaligned` | warning | eQTL rows that could not be aligned to the GWAS effect allele were left out. |
| `genes_map_lifted` | info | Positions were lifted to GRCh38 for Open Targets and the eQTL files. |
| `genes_map_variants_capped` | info | More than 10 candidates in a locus; the top 10 were used. |
| `genes_loci_truncated` | info | More loci than `--top`. |
| `genes_map_l2g_any_trait` | info | L2G comes from credible sets of any study; check `l2g_study`. |
| `genes_map_eqtl_not_colocalisation` | info | An eQTL is not colocalisation; run `genor qtl fetch` and `genor coloc`. |
| `nearest_gene_mapping` | info | The nearest gene is a hypothesis. |
| `qtl_region_lifted` | info | The region was lifted from GRCh37 to GRCh38. |
| `qtl_few_variants` | warning | Fewer than 100 variants in the fetched region. |

**Errors**

| Code | Meaning and fix |
|---|---|
| `unknown_dataset` | The ID is not in the table: `genor lookup qtl-datasets`. |
| `region_too_large` | More than 1 Mb: query the locus or the gene's window. |
| `bad_region` | The chromosome is not in the file (use 1-22 or X, no `chr`), or the region text is malformed. |
| `remote_unavailable` | The EBI server, GitHub (the table) or another service did not answer. Wait and retry; the table is served from the cache if it is not stale. |
| `qtl_gene_not_in_region` | No row for the gene in the region: check the gene, the region, and its build. |
| `qtl_not_gene_level` | The dataset has several molecular traits for the gene: use a `ge` dataset. |
| `liftover_failed` | An end of the region does not lift from GRCh37 to GRCh38: give GRCh38 coordinates. |
| `finemap_trait_mismatch` | A `--finemap` run was made on another trait than the clump run. |
| `refdata_missing` | A GRCh37 region or trait needs the chain file: `genor setup liftover`. |
| `needs_user_decision` | The build or the ancestry was not given. Ask the user. |

**Common mistakes.** Reading `n_evidence` as a probability; treating an eQTL at a candidate variant as
colocalisation; reading `l2g_score` as if it were about your trait; giving GRCh37 coordinates with
`--build GRCh38`; colocalising a GRCh37 GWAS with a `qtl fetch` trait without lifting one of them;
expecting GTEx v10 from `qtl fetch` (it is GTEx v8; v10 is the portal lookup).

## Validation

No golden test: GeNor reads and joins public data and runs no new statistic. Unit tests use a fake
`pysam.TabixFile` and recorded HTTP responses (dataset table, the candidate-variant rules, the
evidence merge and `n_evidence`, allele alignment, a failing service becoming a warning, `qtl fetch`
output loading and running through `coloc abf`). A nightly live test reads a small region of the
real server. See [Validation](../validation.md).

## References

- Kerimov N, et al. A compendium of uniformly processed human gene expression and splicing
  quantitative trait loci. Nat Genet 2021;53:1290-1299.
  doi:[10.1038/s41588-021-00924-w](https://doi.org/10.1038/s41588-021-00924-w)
- Open Targets, Ensembl and Ensembl VEP: see [lookups](lookups.md).
- The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues.
  Science 2020;369:1318-1330. doi:[10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776)

See also: [Colocalisation](colocalisation.md), [Fine-mapping](fine-mapping.md),
[SuSiE-RSS](susie.md), [Genes, pathways, tissues](genes.md), [Database lookups](lookups.md),
[CLI reference](../cli.md).
