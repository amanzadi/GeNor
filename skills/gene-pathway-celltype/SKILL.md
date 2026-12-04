---
name: gene-pathway-celltype
description: Move from GWAS loci to genes, pathways, and tissues or cell types - genor genes run (nearest gene per locus, gene names and functions, STRING network, g:Profiler enrichment, GTEx tissue and Human Protein Atlas cell-type expression in one run that the report shows as interactive tabs), positional mapping (genor lookup genes), variant consequences (genor lookup vep), Open Targets L2G, per-locus evidence per gene (genor genes map: nearest gene, coding consequence, L2G, eQTL), eQTL lookups (genor lookup qtl), MAGMA gene, gene-set and gene-property analysis (genor magma gene|sets), g:Profiler enrichment (genor lookup enrich) and STRING networks (genor lookup string). Use when the user asks which genes a locus implicates, what pathways or biology are enriched, which tissues or cell types are involved, or mentions MAGMA, GO, Reactome, KEGG, gene-set or PPI analysis.
---
# Loci to genes, pathways, tissues and cell types

GWAS finds variants. Getting to genes and biology needs several lines of evidence, each with its
own biases. GeNor offers:

| Step | Command | Needs |
|---|---|---|
| Loci to genes, network, enrichment and tissue and cell-type expression in one run | `genor genes run --loci <clump run>` | Internet (Ensembl, STRING, g:Profiler); GTEx and Human Protein Atlas tables optional (`genor setup genes`) |
| Per locus and gene: which evidence types support it (nearest gene, coding consequence, Open Targets L2G, eQTL); online | `genor genes map --loci <clump run> [--finemap <run>] [--qtl-dataset ID]` | Internet (Ensembl, Open Targets, eQTL Catalogue); `genor setup liftover` for a GRCh37 trait |
| eQTLs in a region or at a variant; GTEx v10 significant eQTLs of a gene | `genor lookup qtl`, `genor lookup gtex-eqtl` | Internet |
| Genes overlapping a region | `genor lookup genes --region chr:start-end --build GRCh37` | Internet (Ensembl REST) |
| Variant consequences | `genor lookup vep rs1 rs2 ... --build GRCh38` | Internet (Ensembl VEP) |
| Locus-to-gene (L2G) from public fine-mapping | `genor lookup variant CHR_POS_REF_ALT` | Internet (Open Targets), GRCh38 IDs |
| Gene-based association | `genor magma gene` | User-installed MAGMA + MAGMA auxiliary files |
| Gene-set / gene-property (tissue, cell type) | `genor magma sets` | MAGMA + gene-set or gene-property file |
| Functional enrichment of a gene list | `genor lookup enrich` | Internet (g:Profiler) |
| Protein interaction network | `genor lookup string` | Internet (STRING v12) |
| Heritability enrichment by functional annotation, tissue or cell type (S-LDSC, LDSC-SEG; EUR) | `genor ldsc partitioned`, `genor ldsc cts` (skill `heritability-rg`) | `genor setup ldsc-partitioned` / `ldsc-cts`; cell-type LD scores supplied by the user |

Not in GeNor yet: SMR/HEIDI (on hold), TWAS (FUSION, S-PrediXcan),
PoPS, chromatin-interaction mapping, DEPICT. Say so when asked.

## When to use

- After clumping (and ideally `fine-mapping`) to name candidate genes per locus.
- Genome-wide: MAGMA gene and gene-set analysis on the full summary statistics.
- To ask which tissues or cell types are enriched for trait heritability-related genes (MAGMA
  gene-property with an expression specificity file).

## Inputs and prerequisites

- A loaded trait (`genor sumstats load`), and for loci, `genor clump run` output.
- For MAGMA (see [references/magma.md](references/magma.md)):
  - MAGMA itself, downloaded by the user (licence forbids redistribution) and registered:
    `genor backend add magma /path/to/magma`. Check with `genor backend list`.
  - Gene location file matching the trait's build (e.g. `NCBI37.3.gene.loc` for GRCh37) and a
    reference panel `g1000_eur` (`.bed/.bim/.fam`) matching the GWAS ancestry, both from the MAGMA
    website (https://cncr.nl/research/magma/).
  - Trait `variant_id` as rsIDs (the MAGMA reference panels are keyed by rsID) and N.
- For enrichment and networks: gene symbols (or Ensembl IDs).

## Steps

0. The quick route, and the one the report draws from:
   ```bash
   genor genes run --loci runs/clump_bmi --out runs/genes_bmi --json
   genor genes run --gene FTO --gene MC4R --gene TMEM18 --out runs/genes_picked --json   # your own list
   ```
   MCP: `run_analysis(method="genes", params={"loci": "runs/clump_bmi", "out": "runs/genes_bmi"})`
   (or `"gene": ["FTO", "MC4R"]`). It writes `genes.tsv` (nearest protein-coding gene per index
   variant, distance, number of protein-coding genes in the window), `network.tsv` (STRING),
   `enrichment.tsv` (g:Profiler; its `genes` column lists the query genes in each term),
   `gene_annotations.tsv` (`gene`, `gene_id`, `name` and `biotype` from Ensembl, `function` from
   UniProt via Open Targets) and, when the GTEx table is installed, `expression.tsv` (median TPM
   in 54 tissues) and, when the Human Protein Atlas single-cell table is installed, `cells.tsv`
   (nCPM in 154 cell types, same layout; the summary has `cell_types` with its `unit`). Add the run directory to `genor report build` to get the Genes, Network, Pathways
   and Tissues & cells tabs. The steps below give finer control and other evidence.
0b. Evidence per gene (opt-in, online; ask first). Candidate variants per locus: the SuSiE credible sets of
   the `--finemap` runs, else the ABF 95% set, else the index variant (at most 10 per locus):
   ```bash
   genor genes map --loci runs/clump_bmi --finemap runs/susie_locus1 --qtl-dataset QTD000116 --out runs/genemap_bmi --json
   ```
   MCP: `run_analysis(method="genes.map", params={"loci": ..., "finemap": [...], "qtl_dataset": [...], "out": ...})`.
   `gene_map.tsv`: one row per locus and gene with `nearest`/`distance_bp`, `coding_consequence`, `l2g_score`
   (+ `l2g_study`, `l2g_trait`), `eqtl_best_p`, `eqtl_best_dataset`, `eqtl_direction` (same or opposite to the GWAS effect)
   and `n_evidence`, the number of evidence types (0-4). Genes are prioritised by that count only: GeNor makes
   no composite score and names no causal gene. Then `genor qtl fetch` + `genor coloc` for an eQTL gene.
1. Loci: `genor clump run runs/bmi --preset loci --out runs/clump_bmi --json`.
2. Positional mapping per locus (region up to 5 Mb; use the trait's build):
   ```bash
   genor lookup genes --region 16:53700000-53900000 --build GRCh37 --json
   ```
   MCP: `lookup_genes_in_region(region="16:53700000-53900000", build="GRCh37")`.
3. Variant consequences for credible-set variants (up to 200 rsIDs per call):
   ```bash
   genor lookup vep rs1421085 rs9939609 --build GRCh38 --json
   ```
   MCP: `lookup_variants(rsids=[...], build="GRCh38")`. Output per variant: `id`,
   `most_severe_consequence`, `location`, `genes` (up to 10 overlapping gene symbols).
4. L2G and existing credible sets (GRCh38 variant ID; see `open-targets-triage`):
   ```bash
   genor lookup variant 16_53767042_T_C --n 10 --json
   ```
5. **Ask the user whether to install MAGMA** (licence acceptance is theirs). If yes, after
   `genor backend add magma /path/to/magma`:
   ```bash
   genor magma gene runs/bmi --gene-loc aux/NCBI37.3.gene.loc --ref-bfile aux/g1000_eur --out runs/magma_bmi --json
   genor magma sets runs/magma_bmi/magma/genes.genes.raw --set-annot aux/gene_sets.txt --out runs/magma_sets_bmi --json
   genor magma sets runs/magma_bmi/magma/genes.genes.raw --covar aux/tissue_expression.txt --out runs/magma_tissue_bmi --json
   ```
   MCP: `run_analysis(method="magma.gene", params={"trait": ..., "gene_loc": ..., "ref_bfile": ...,
   "up_kb": 35, "down_kb": 10, "out": ...})` and `run_analysis(method="magma.sets",
   params={"genes_raw": ..., "set_annot": ... or "covar": ..., "out": ...})`.
6. Enrichment of a prioritised gene list, with an explicit background:
   ```bash
   genor lookup enrich FTO MC4R TMEM18 ... --background background_genes.txt --sources GO:BP,REAC --json
   ```
   MCP: `lookup_enrichment(genes=[...], background=[...], sources=["GO:BP","REAC"])`.
7. Network context:
   ```bash
   genor lookup string FTO MC4R TMEM18 ... --required-score 700 --json
   ```
   MCP: `lookup_string(genes=[...], required_score=700)`.
8. Combine evidence per locus in a table (see [references/locus-to-gene.md](references/locus-to-gene.md))
   and report.

## Defaults and why

| Setting | Default | Why |
|---|---|---|
| MAGMA gene window | 35 kb upstream, 10 kb downstream (`--up-kb`, `--down-kb`) | Captures nearby regulatory variants; widely used (e.g. in FUMA-style analyses and many MAGMA papers). |
| MAGMA gene significance | Bonferroni 0.05 / number of genes (`bonferroni_p` in output) | About 18-19k protein-coding genes gives ~2.7e-6. |
| g:Profiler correction | g:SCS, threshold 0.05 | g:Profiler's method accounts for the hierarchical dependence of GO terms. |
| g:Profiler sources | GO:BP, GO:MF, GO:CC, REAC, KEGG, HPA | Broad coverage; restrict with `--sources` to cut multiple testing. |
| g:Profiler background | All annotated genes unless `--background` given | Usually too broad for GWAS-derived lists; see below. |
| STRING score | 700 | STRING's "high confidence" cut-off (scores run 0-1000). |
| `genes run` mapping | nearest protein-coding gene within 500 kb (`--window-kb`) | One gene per locus keeps enrichment from being driven by gene-dense loci. It is a heuristic, not evidence. |
| `genes run` loci | 50 with the smallest p (`--top`) | One Ensembl request per locus. |
| `genes run` build | the clumped trait's build (`--build` to override) | Positions must match the Ensembl server queried. |
| `genes map` candidates | SuSiE sets, else ABF 95% set, else index variant; 10 per locus | Evidence is looked up at the variants that may be causal, not only at the lead. |
| `genes map --qtl-p` | 1e-5 nominal | Lenient on purpose: it asks "is there an eQTL signal here", not "is the eQTL the GWAS signal" (that is `genor coloc`). |
| `genes map` L2G | first 25 Open Targets credible sets per variant, any study | The API does not rank them; the study of the best score is shown (`l2g_study`, `l2g_trait`). |
| Tissue expression | GTEx v8 median TPM, shown as is | GeNor computes no tissue-enrichment statistic from it; for a test use MAGMA gene-property or LDSC-SEG (`genor ldsc cts`). |
| Cell-type expression | Human Protein Atlas v25 single-cell type nCPM, shown as is | Descriptive only (CC BY 4.0 data; cite Karlsson et al. 2021). It covers the cell types HPA sampled, not all cell types. |

Citations: MAGMA (de Leeuw et al. 2015) is recorded in MAGMA run manifests, and `genes run` records
Ensembl, STRING, g:Profiler, GTEx, the Human Protein Atlas, and Open Targets and UniProt (gene
function summaries) with the versions it saw. The `lookup` commands do not create
run directories, so cite Ensembl VEP (McLaren et al. 2016), Open Targets (Buniello et al. 2025),
STRING (Szklarczyk et al. 2023) and g:Profiler (Kolberg et al. 2023) by hand, with the date of the
query and the `gprofiler_version` / `string_version` from the output.

## Decision points

- **Ask the user which loci to follow up** (all genome-wide significant ones, or a subset).
- **Ask the user whether to install MAGMA** and confirm they accept its licence. Do not download
  it for them.
- **Ask the user which gene-set or gene-property file** to use (MSigDB collections, GO, tissue
  expression such as GTEx, single-cell atlases). They download it; check its licence and gene ID type.
- **Ask the user which enrichment background** is appropriate: all genes tested by MAGMA, all
  protein-coding genes, or all genes in GWAS loci. The choice changes results.
- **Ask the user how genes were prioritised** before running enrichment, to avoid circularity.
- **Before `genes map`: ask which fine-mapping runs and which eQTL datasets** (tissues or cell types that fit
  the trait), and tell them it queries Ensembl, Open Targets and the EBI server. Ask the ancestry of an eQTL
  dataset's samples before `qtl fetch` and the build of any coordinates; never guess either.

## Reading the output

- `lookup genes`: list of `gene_id`, `symbol`, `biotype`, `start`, `end`, `strand`. Includes
  non-coding genes and pseudogenes; filter by `biotype` deliberately and say so.
- `lookup vep`: `most_severe_consequence` across transcripts (e.g. `missense_variant`,
  `intron_variant`). A coding consequence in the credible set is strong evidence for that gene; an
  intronic one is not evidence for the host gene.
- `magma gene` summary: `n_genes`, `bonferroni_p`, `n_sig`, `top_genes` (GENE ID and P),
  `genes_out`, `genes_raw` (input for `magma sets`). Gene IDs follow the gene-loc file (Entrez IDs
  in the NCBI files); map to symbols before enrichment.
- `magma sets` summary: `n_sets`, `top` (10 lowest P rows from MAGMA's `.gsa.out`), `gsa_out`.
  GeNor does not correct across sets; apply Bonferroni or FDR over `n_sets` yourself.
- `lookup enrich`: `n_terms`, `terms` (up to 100: `source`, `term_id`, `name`, `p_value`
  (g:SCS adjusted), `term_size`, `intersection_size`), `gprofiler_version`, `background`.
- `lookup string`: `string_version`, `n_edges`, `edges` (up to 300), `ppi_enrichment`
  (STRING's test of more interactions than expected for a random set of the same size and degree).
- `genes run` summary: `mapping`, `build`, `n_loci`, `n_genes`, `genes`, `network` (`n_edges`,
  `ppi_enrichment`), `enrichment` (`n_terms`, `gprofiler_version`, `background`, `top`),
  `expression` (`n_genes_matched`, `n_tissues`), `annotations` (`n_named`, `n_with_function`). A
  STRING p-value of 0 means below STRING's precision (reported as p < 1e-16).
- The report's Genes tab joins these per gene: name, biotype and function summary, locus and
  distance, the three tissues (GTEx) and cell types (HPA) with the highest expression, the number of
  STRING partners and of enriched terms (expand the function for the term names and partners).
  "Top tissue" is where the gene is most expressed: descriptive, not enrichment. The function text
  is UniProt's curated summary, not evidence that the gene acts in this trait.

Details: [references/magma.md](references/magma.md),
[references/enrichment-and-networks.md](references/enrichment-and-networks.md).

## Failure signatures

| Code | Meaning | Fix |
|---|---|---|
| `backend_missing` | MAGMA not registered | User downloads MAGMA, then `genor backend add magma /path/to/magma`. |
| `backend_not_found` | Path given to `backend add` does not exist or lacks the executable | Point to the binary or its folder. |
| `backend_failed` | MAGMA exited non-zero; hint has the log tail | Read `magma_annotate.log` / `magma_gene.log` / `magma_sets.log` in the run's `magma/` folder. Common: IDs not matching the reference (non-rsID IDs), build mismatch between gene-loc and positions. |
| `file_not_found` | Gene-loc file or `<ref-bfile>.bed` missing | Download MAGMA auxiliary files; pass the prefix without `.bed`. |
| `n_missing` | Trait has no N | Reload with `--n`. |
| `bad_param` | `magma sets` without `--set-annot` or `--covar` | Give one. |
| `region_too_large` | Region > 5 Mb for `lookup genes` | Split it. |
| `too_many` | > 200 rsIDs to VEP, or > 500 genes to STRING | Batch the calls. |
| `network_unavailable` | STRING failed during `genes run` (serious); the run still finished without `network.tsv` | Rerun later; say in the answer that no network was drawn. |
| `enrichment_unavailable` | g:Profiler failed during `genes run` (serious); the run still finished without `enrichment.tsv` | Rerun later; do not describe pathways from this run. |
| `gene_annotation_unavailable` | Ensembl lookup or Open Targets failed during `genes run` (warning); the run finished with empty `name`/`biotype` or `function` columns in `gene_annotations.tsv` | Rerun later; do not describe gene functions from this run. |
| `remote_unavailable` | Service down / 5xx after 3 retries | Retry later; report it. The GRCh37 Ensembl mirror is less reliable than GRCh38. |
| `remote_bad_request` | API rejected the query | Check IDs and parameters. |
| `needs_user_decision` (`genes run`) | Build of the loci unknown | Ask the user, pass `--build`. |
| `simulated_data` (serious) | Loci come from GeNor's bundled example | Say plainly that the genes, network and enrichments mean nothing biologically. |
| `nearest_gene_mapping` | Genes are nearest-gene guesses | Say so; confirm with fine-mapping, coloc or L2G before naming a gene. |
| `genes_loci_truncated` | More loci than `--top` | Raise `--top` if the user wants all loci. |
| `genes_locus_without_gene` | No protein-coding gene in the window | Widen `--window-kb` (max 2500) or leave the locus unmapped. |
| `genes_too_few` | Fewer than 2 genes | No network or enrichment; nothing to fix. |
| `enrichment_default_background` | No `--background` given | Ask the user which background to use and rerun. |
| `enrichment_truncated`, `network_truncated` | More than 100 terms / 300 edges | The most significant terms are kept; narrow `--sources` or raise `--required-score`. |
| `genes_map_lookup_failed` (warning, `details.service`) | A service failed for some loci during `genes map`; its evidence columns are missing or partial there | Rerun later; say which evidence is missing. |
| `genes_map_unliftable` (warning), `genes_map_lifted` (info) | GRCh37 candidates do not lift / were lifted to GRCh38 | Report the count; the unlifted variants have no L2G or eQTL evidence. |
| `genes_map_eqtl_unaligned` (warning) | eQTL rows could not be aligned to the GWAS effect allele (palindromic, ambiguous frequency, incompatible alleles) | Mention it; `eqtl_*` may be missing for those variants. |
| `genes_map_variants_capped`, `genes_loci_truncated` (info) | More than 10 candidates in a locus / more loci than `--top` | Raise `--top` if the user wants all loci. |
| `genes_map_l2g_any_trait` (info) | L2G credible sets are from any study | Read `l2g_study` and `l2g_trait` before using a score. |
| `genes_map_eqtl_not_colocalisation` (info) | An eQTL at a candidate variant is not colocalisation | `genor qtl fetch` then `genor coloc`. |
| `finemap_trait_mismatch` | A `--finemap` run used another trait than the clump run | Fine-map the clumped trait. |
| `refdata_missing` (`genes map`, GRCh37) | Chain file for liftover not installed | Ask, then `genor setup liftover --yes`. |
| `unknown_dataset`, `region_too_large`, `bad_region`, `qtl_gene_not_in_region`, `qtl_not_gene_level`, `liftover_failed` | `lookup qtl`/`qtl fetch` input errors | See `colocalisation` Failure signatures. |
| `gtex_not_installed` | No GTEx table | Ask the user, then `genor setup genes --yes` (6.6 MB) and rerun. |
| `hpa_cells_not_installed` | No Human Protein Atlas single-cell table | Ask the user, then `genor setup genes --yes` (16.3 MB download, 149 MB on disk) and rerun. |

## What not to conclude

- An eQTL at a candidate variant (`eqtl_*` columns) is not colocalisation: both signals can sit on different
  variants in LD. Only `genor qtl fetch` + `genor coloc` tests a shared causal variant.
- `n_evidence` counts evidence types; they are not independent (L2G uses distance and eQTLs) and no count
  proves a gene. The nearest gene is a hypothesis. An L2G score is a model output from any study's credible
  set, not a probability that the gene is causal for this trait.

- High expression of the mapped genes in a cell type (`cells.tsv`, `expression.tsv`) is descriptive. It
  does not show that the cell type or tissue is enriched for the trait: genes expressed everywhere
  or in abundant cell types look high. For a test, use MAGMA gene-property with a cell-type covariate.
- The nearest gene is not necessarily the causal gene. In benchmark sets of loci with known
  causal genes it is right in only part of cases (estimates vary by study, often around half to
  two-thirds). The FTO obesity variants act on IRX3/IRX5, not FTO.
- A gene in a credible-set region is a candidate, not a finding.
- MAGMA gene p-values are not independent between neighbouring genes; adjacent significant genes
  often reflect one signal.
- Enrichment of a gene list built from GWAS hits is biased towards long, well-annotated,
  well-studied genes. Significance does not show that the pathway is causal.
- STRING networks reflect what has been studied as much as biology. Literature-derived edges can
  reflect the trait itself (circularity).
- Tissue or cell-type enrichment shows that trait-associated genes are specifically expressed
  there, not that the disease process starts there.

## Related skills

- `fine-mapping`, `colocalisation` (QTL link from variant to gene), `open-targets-triage` (L2G,
  tractability), `interpretation-and-reporting`, `gwas-concepts`.
- References: [locus-to-gene.md](references/locus-to-gene.md), [magma.md](references/magma.md),
  [enrichment-and-networks.md](references/enrichment-and-networks.md).
