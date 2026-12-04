# Genes, networks, pathways, tissues and cell types

## What it answers

`genor genes run` takes the loci from [clumping](clumping.md) (or a list of gene symbols you
provide) and gives a first biological picture: the **nearest protein-coding gene** to each index
variant, the gene's name and function, the **protein interaction network** among the genes (STRING),
**pathway and ontology enrichment** (g:Profiler), and where the genes are expressed, across **tissues**
(GTEx) and **cell types** (Human Protein Atlas). The [report](report.md) shows these as the Genes,
Network, Pathways and Tissues & cells tabs.

This is descriptive and positional. The nearest gene is often not the causal gene, and GeNor
computes no tissue or cell-type enrichment statistic: for a test, use the
[MAGMA](magma.md) gene-property analysis. For several kinds of evidence per gene (consequence, Open Targets L2G, eQTL) use
[`genor genes map`](qtl-and-gene-mapping.md). Do not name a causal gene from this output alone;
confirm with fine-mapping, colocalisation or Open Targets locus-to-gene scores (see
[lookups](lookups.md)).

## Requirements

| Item | What it must contain |
|---|---|
| Loci | The run directory of `genor clump run` (or its `index_variants.tsv`) with `chromosome` and `base_pair_location`, and a known build. The build is read from the clumped trait; pass `--build` if it cannot be found. |
| Or genes | `--gene SYMBOL` (repeatable) or `--genes-file` with one symbol per line. Exactly one of loci or genes, not both. |
| Internet | Ensembl REST (the GRCh37 or GRCh38 server for the build), STRING v12, g:Profiler and Open Targets. No account or key. |
| Optional data | `genor setup genes` installs the GTEx v8 median TPM table (6.6 MB) and the Human Protein Atlas v25 single-cell-type table (16.3 MB download, 149 MB on disk); together 22 MB download, 149 MB on disk. Without them the run finishes without the tissue and cell-type files. |

## How to run it

```bash
genor genes run --loci CLUMP_RUN_DIR [options]
genor genes run --gene FTO --gene MC4R --gene TMEM18 [options]
```

| Option | Default | Meaning |
|---|---|---|
| `--loci` | none | Run directory of `genor clump run`, or its `index_variants.tsv`. |
| `--gene`, `--genes-file` | none | Gene symbols instead of loci. |
| `--build` | the clumped trait's build | `GRCh37` or `GRCh38`. Positions must match the Ensembl server queried. |
| `--top` | 50 | Map at most this many loci, smallest P first. |
| `--window-kb` | 500 | Search window around each index variant; at most 2500. |
| `--required-score` | 700 | STRING confidence cut-off (0-1000). |
| `--sources` | all six | g:Profiler sources, comma-separated: `GO:BP`, `GO:MF`, `GO:CC`, `REAC`, `KEGG`, `HPA`. |
| `--background` | all annotated genes | File with background genes, one per line. |
| `--out`, `-o` | `genor_runs/genes` | Run directory to write. |

MCP: `run_analysis("genes", {"loci": "runs/clump", "out": "runs/genes"})`, or `{"gene": ["FTO", "MC4R"]}`;
`background` is a file path.

### Worked example

The example loci are simulated, so the genes are placeholders; the run says so
(`simulated_data`, serious).

```bash
genor setup genes --yes
genor clump run runs/bmi --mode distance --out runs/clump
genor genes run --loci runs/clump --out runs/genes
```

Result (abridged from a real run):

```json
{"status": "ok", "command": "genes", "run_dir": "runs/genes",
 "summary": {"mapping": "nearest protein-coding gene", "build": "GRCh37", "n_loci": 50, "n_genes": 46,
             "annotations": {"n_named": 45, "n_with_function": 41},
             "network": {"string_version": "12.0", "required_score": 700, "n_edges": 0,
                         "ppi_enrichment": {"number_of_nodes": 44, "number_of_edges": 0, "p_value": 1.0}},
             "enrichment": {"n_terms": 3, "gprofiler_version": "e114_eg62_p19_9dc92ac8",
                            "background": "annotated genes (default)",
                            "top": [{"source": "GO:BP", "name": "sensory perception of chemical stimulus",
                                     "p_value": 0.0086}]},
             "expression": {"source": "GTEx v8 median TPM", "n_genes_matched": 45, "n_tissues": 54},
             "cell_types": {"source": "Human Protein Atlas v25 single-cell type nCPM", "unit": "nCPM",
                            "n_genes_matched": 45, "n_cell_types": 154}},
 "warnings": [{"code": "simulated_data", "severity": "serious"},
              {"code": "genes_loci_truncated", "severity": "info"},
              {"code": "nearest_gene_mapping", "severity": "info"},
              {"code": "genes_locus_without_gene", "severity": "info"},
              {"code": "enrichment_default_background", "severity": "warning"}]}
```

Here 50 of the 220 loci were mapped (the default `--top`), four of them had no protein-coding gene
within 500 kb, and the top enriched terms (sensory perception, olfactory transduction) are a chance finding on
simulated data.

## Inputs in detail

- **Nearest gene.** For each of the top loci GeNor asks Ensembl for the genes overlapping the
  index variant +/- `--window-kb`, keeps protein-coding genes, and picks the one with the smallest
  distance from the variant to the gene body (0 when the variant lies inside the gene). Loci with
  no protein-coding gene in the window are left without a gene.
- **Annotations.** The name and biotype come from Ensembl and the first function summary from
  UniProt through Open Targets. A service that fails leaves its columns empty and raises
  `gene_annotation_unavailable`; the run goes on. Symbols supplied with `--gene` are looked up on
  GRCh38.
- **Network.** STRING v12.0 interactions among the genes at the required score; at most 500 genes.
- **Enrichment.** g:Profiler with the g:SCS correction at a significance threshold of 0.05. Without
  `--background` the background is all annotated genes, which is usually too broad for genes taken
  from GWAS loci.
- **Expression.** GTEx v8 median TPM across 54 tissues and Human Protein Atlas v25 single-cell-type
  expression (nCPM) across 154 cell types, matched by Ensembl gene ID, else by symbol.

## Outputs in detail

| File | Contents |
|---|---|
| `genes.tsv` | With loci: `locus`, `chromosome`, `base_pair_location`, `p_value`, `gene`, `gene_id`, `distance_bp`, `n_protein_coding_in_window`. With gene symbols: `gene`, `gene_id` (empty until annotated). |
| `gene_annotations.tsv` | `gene`, `gene_id`, `name`, `biotype`, `function`. |
| `network.tsv` | STRING edges: `a`, `b`, `score` (0 to 1); at most 300 are kept. Header only when there are no edges. |
| `enrichment.tsv` | `source`, `term_id`, `name`, `p_value` (g:SCS adjusted), `term_size`, `intersection_size`, `genes` (the query genes in the term); the 100 most significant terms. |
| `expression.tsv` | One row per gene, one column per GTEx tissue: median TPM. Only if the GTEx table is installed. |
| `cells.tsv` | One row per gene, one column per cell type: nCPM (nTPM in older tables). Only if the Human Protein Atlas table is installed. |
| `manifest.json`, `result.json` | Provenance with the service versions that answered, and the citations. |

Keys of the JSON `summary`:

| Key | Meaning |
|---|---|
| `mapping` | `nearest protein-coding gene` or `user-supplied genes`. |
| `build`, `n_loci`, `n_genes`, `genes` | Build, loci mapped, distinct genes, and up to 60 gene symbols. |
| `annotations` | `n_named`, `n_with_function`. |
| `network` | `string_version`, `required_score`, `n_edges`, `ppi_enrichment` (STRING's test that the genes interact more than expected for a random set of the same size and degree: `number_of_nodes`, `number_of_edges`, `average_node_degree`, `local_clustering_coefficient`, `expected_number_of_edges`, `p_value`). A P of 0 is below STRING's precision. |
| `enrichment` | `n_terms`, `gprofiler_version`, `background`, `top` (10 terms: `source`, `name`, `p_value`). |
| `expression` | `source`, `n_genes_matched`, `n_tissues`. |
| `cell_types` | `source`, `unit`, `n_genes_matched`, `n_cell_types`. |

## How to read the result

- `distance_bp` of 0 means the index variant is inside the gene. A large distance, or several
  protein-coding genes in the window (`n_protein_coding_in_window`), means the assignment is weak.
- A network with many edges and a small `ppi_enrichment.p_value` means the genes are more connected
  than chance. STRING networks reflect what has been studied as much as biology, and
  literature-derived edges can reflect the trait itself.
- Enrichment P values are already corrected within each g:Profiler query, but you may have run
  several queries. Enrichment of genes taken from GWAS hits is biased towards long, well-studied
  genes, and significance does not show that a pathway is causal.
- High expression of the mapped genes in a tissue or cell type is descriptive. Genes expressed
  everywhere, or in abundant cell types, look high; it does not show that the tissue or cell type is
  enriched for the trait.

## What to be aware of

**Decisions left to you.**

- Which loci to follow up, and how the genes were prioritised before enrichment (to avoid
  circularity).
- Which enrichment **background** is appropriate: all genes tested, all protein-coding genes, or all
  genes in GWAS loci. The choice changes the result; GeNor asks through the
  `enrichment_default_background` warning.
- Whether to install the GTEx and Human Protein Atlas tables.

**Warnings**

| Code | Severity | Meaning and action |
|---|---|---|
| `simulated_data` | serious | The loci come from GeNor's bundled example: the genes, network and enrichments carry no biological meaning. |
| `nearest_gene_mapping` | info | Genes are nearest-gene guesses. Confirm before naming a gene. |
| `genes_loci_truncated` | info | More loci than `--top`; raise it to map all. |
| `genes_locus_without_gene` | info | No protein-coding gene in the window; widen `--window-kb` (maximum 2500) or leave it. |
| `gene_annotation_unavailable` | warning | Ensembl or Open Targets could not be reached; the name or function columns are empty. Rerun later. |
| `network_unavailable` | serious | STRING failed; the run finished without `network.tsv`. Do not describe a network from this run. |
| `network_truncated` | info | More than 300 edges; the first 300 are kept. Raise `--required-score`. |
| `enrichment_unavailable` | serious | g:Profiler failed; do not describe pathways from this run. |
| `enrichment_truncated` | info | More than 100 terms; the most significant are kept. Narrow `--sources`. |
| `enrichment_default_background` | warning | No `--background` given. Ask which one to use and rerun. |
| `genes_too_few` | warning | Fewer than 2 genes: no network or enrichment. |
| `gtex_not_installed` | info | No tissue table. `genor setup genes --yes`, then rerun. |
| `hpa_cells_not_installed` | info | No cell-type table. `genor setup genes --yes`, then rerun. |

**Errors:** `bad_param` (loci and genes both or neither; `--window-kb` above 2500),
`file_not_found` (no `index_variants.tsv`), `needs_user_decision` (build unknown: pass `--build`),
`too_many` (more than 500 genes to STRING), `remote_unavailable` and `remote_bad_request`
(Ensembl failures stop the run; the GRCh37 Ensembl server is less reliable than GRCh38).

**Known limits.** Positional mapping only: no eQTL, chromatin-interaction or PoPS mapping, no TWAS,
no cell-type enrichment test. The tissue and cell-type tables cover what GTEx and the Human Protein
Atlas sampled, not all tissues or cell types.

## Validation

There is no reference implementation to compare with. The unit tests run on recorded responses of
the four services (`tests/fixtures/http`), and a nightly job against the live services checks that
they still answer in the expected shape. See [Validation](../validation.md).

## References

- Dyer SC, et al. Ensembl 2025. Nucleic Acids Res 2025;53:D948-D957.
  doi:[10.1093/nar/gkae1071](https://doi.org/10.1093/nar/gkae1071)
- Szklarczyk D, et al. The STRING database in 2023. Nucleic Acids Res 2023;51:D638-D646.
  doi:[10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
- Kolberg L, et al. g:Profiler - interoperable web service for functional enrichment analysis and
  gene identifier mapping (2023 update). Nucleic Acids Res 2023;51:W207-W212.
  doi:[10.1093/nar/gkad347](https://doi.org/10.1093/nar/gkad347)
- The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues.
  Science 2020;369:1318-1330. doi:[10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776)
- Karlsson M, et al. A single-cell type transcriptomics map of human tissues. Sci Adv
  2021;7:eabh2169. doi:[10.1126/sciadv.abh2169](https://doi.org/10.1126/sciadv.abh2169)
- Buniello A, et al. Open Targets Platform: facilitating therapeutic hypotheses building in drug
  discovery. Nucleic Acids Res 2025;53:D1467-D1475.
  doi:[10.1093/nar/gkae1128](https://doi.org/10.1093/nar/gkae1128)
- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Res
  2025;53:D609-D617. doi:[10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)

See also: [Reference data and tools](../reference-data.md), [CLI reference](../cli.md).
