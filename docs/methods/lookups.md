# Database lookups (Open Targets, Ensembl, STRING, g:Profiler)

## What it answers

The `genor lookup` commands ask four public services a single question each and print the answer:

| Service | Question | Commands |
|---|---|---|
| Open Targets Platform | Which public credible sets, locus-to-gene (L2G) scores and colocalisations include this variant? What is known about this gene or disease? | `lookup search`, `target`, `disease`, `variant`, `coloc` |
| Ensembl | Which genes overlap this region? What is the most severe consequence of these variants? | `lookup genes`, `lookup vep` |
| STRING v12 | Do these genes interact? | `lookup string` |
| g:Profiler | Which GO terms, pathways or tissues are enriched in this gene list? | `lookup enrich` |
| eQTL Catalogue | Which eQTL datasets exist, and what are the associations in this region or at this variant? | `lookup qtl-datasets`, `lookup qtl` ([page](qtl-and-gene-mapping.md)) |
| GTEx Portal API v2 | Which tissues have significant single-tissue eQTLs for this gene (GTEx v10 or v8)? | `lookup gtex-eqtl` (MCP `lookup_gtex_eqtl`; GRCh38; first 250 rows) |

Use them for targeted follow-up of a few variants or genes. For a whole set of loci, `genor genes run`
([Genes, networks, pathways, tissues](genes.md)) combines several of them and writes a run
directory. Lookups are not analyses of your data: they bring in public evidence, which may overlap
your own GWAS samples, so agreement is not independent replication.

## Requirements

Internet access. No account, key or reference data. Requests are paced per service (Ensembl 0.07 s,
Open Targets 0.1 s, g:Profiler 0.5 s, STRING 1 s between requests, 0.2 s for the GRCh37 Ensembl
server) and retried up to three times on rate-limit or server errors.

## How to run it

| CLI | MCP | Arguments and defaults |
|---|---|---|
| `genor lookup search TERM` | `lookup_open_targets(kind="search", query=TERM, n=10, entity=None)` | `--entity target\|disease\|variant\|study`; `--n` (CLI default 5). |
| `genor lookup target ENSEMBL_ID` | `kind="target"` | `--n` associated diseases, default 10. |
| `genor lookup disease EFO_ID` | `kind="disease"` | `--n` top targets, default 25. |
| `genor lookup variant CHR_POS_REF_ALT` | `kind="variant"` | `--n` credible sets, default 10. GRCh38 IDs such as `16_53767042_T_C`. |
| `genor lookup coloc STUDY_LOCUS_ID` | `kind="coloc"` | `--n` colocalisations, default 20. |
| `genor lookup vep RSID [RSID ...]` | `lookup_variants(rsids, build="GRCh38")` | `--build` GRCh38 (default) or GRCh37; at most 200 rsIDs. |
| `genor lookup genes --region CHR:START-END` | `lookup_genes_in_region(region, build="GRCh37")` | `--build` GRCh37 (default) or GRCh38; at most 5 Mb. |
| `genor lookup qtl-datasets` | `lookup_qtl_datasets(study, tissue, method, refresh)` | text filters; first 100 datasets. See [eQTL Catalogue and gene mapping](qtl-and-gene-mapping.md). |
| `genor lookup qtl --dataset ID` | `lookup_qtl(dataset, region, variant, gene, build, n)` | `--region` (at most 1 Mb) or `--variant`; `--build` is asked for coordinates; `--n` rows, default 25. |
| `genor lookup gtex-eqtl GENE` | `lookup_gtex_eqtl(gene, dataset="gtex_v10", tissue)` | `--dataset gtex_v10\|gtex_v8`; `--tissue` a GTEx tissue ID such as `Liver`. |
| `genor lookup string GENE [GENE ...]` | `lookup_string(genes, required_score=700)` | `--required-score` 0-1000, default 700; at most 500 genes. |
| `genor lookup enrich GENE [GENE ...]` | `lookup_enrichment(genes, background, sources)` | `--background FILE` (one gene per line), `--sources GO:BP,REAC`. |

Add `--json` to any CLI call (it is on automatically when the output is not a terminal).

### Worked example

These commands call the live services (run on 2026-12-01). Open Targets is GRCh38 only.

```bash
genor lookup search FTO --entity target --n 2
genor lookup variant 16_53767042_T_C --n 1
genor lookup genes --region 16:53700000-53900000 --build GRCh37
genor lookup vep rs9939609
genor lookup string FTO MC4R LEP LEPR POMC
genor lookup enrich FTO MC4R LEP LEPR POMC --sources GO:BP
```

Abridged results:

```json
{"hits": [{"id": "ENSG00000140718", "entity": "target", "name": "FTO",
           "description": "FTO alpha-ketoglutarate dependent dioxygenase"}]}

{"variant": {"id": "16_53767042_T_C", "rsIds": ["rs1421085"],
             "credibleSets": {"count": 1701, "rows": [{"studyLocusId": "004159df29e3d2ae3c7dfd4bb06c8991",
               "pValueMantissa": 9.93, "pValueExponent": -40,
               "study": {"id": "GCST90310141", "studyType": "gwas"},
               "l2GPredictions": {"rows": [{"score": 0.989, "target": {"approvedSymbol": "FTO"}}]}}]},
             "note": "First 1 of 1701 credible sets in API order (not ranked by p-value); raise n to see more."}}

{"genes": [{"gene_id": "ENSG00000103494", "symbol": "RPGRIP1L", "biotype": "protein_coding", "start": 53631595, "end": 53737850, "strand": -1},
           {"gene_id": "ENSG00000140718", "symbol": "FTO", "biotype": "protein_coding", "start": 53737875, "end": 54155853, "strand": 1}]}

{"variants": [{"id": "rs9939609", "most_severe_consequence": "intron_variant", "location": "16:53786615", "genes": ["FTO"]}]}

{"string_version": "12.0", "n_edges": 9, "edges": [{"a": "MC4R", "b": "POMC", "score": 0.999}, "..."],
 "ppi_enrichment": {"number_of_nodes": 5, "number_of_edges": 9, "average_node_degree": 3.6, "...": "..."}}
```

The variant `16_53767042_T_C` is in 1,701 public credible sets; the first returned (not the most
significant) has FTO as its top L2G gene at 0.989. That is a statement about that study's
fine-mapping, not about FTO being the causal gene for your trait.

## Inputs in detail

- **Variant IDs for Open Targets** are `CHR_POS_REF_ALT` on **GRCh38**. A GRCh37 position or an
  rsID must be converted first (`lookup search RSID --entity variant` finds the ID; confirm it by
  the `rsIds` field of `lookup variant`, because search is fuzzy).
- **Gene and disease IDs**: Ensembl gene IDs (`ENSG...`) for `target`; EFO or MONDO IDs with an
  underscore (`EFO_0004340`) for `disease`. Use `search` to find them.
- **STRING and g:Profiler** take gene symbols or Ensembl IDs. g:Profiler uses the g:SCS correction at
  0.05, and the sources GO:BP, GO:MF, GO:CC, REAC, KEGG and HPA unless you restrict them. A
  `--background` file switches to a custom background.
- **Ensembl** servers: `rest.ensembl.org` for GRCh38 and `grch37.rest.ensembl.org` for GRCh37.

## Outputs in detail

Lookups print one JSON object (`status`, plus the result under a key named after the command). They
write **no run directory and no manifest**, so they do not appear in
[`genor report build`](report.md); record the query date and add the citations by hand. Output keys:

| Command | Result | Fields |
|---|---|---|
| `search` | `hits` | `id`, `entity`, `name`, `description` |
| `target` | `target` | `id`, `approvedSymbol`, `approvedName`, `biotype`, `functionDescriptions` (first 2), `tractability` (entries with a true value: `modality`, `label`, `value`), `associatedDiseases` (`count`, `rows` of `score` and `disease` `id`, `name`) |
| `disease` | `disease` | `id`, `name`, `associatedTargets` (`count`, `rows` of `score` and `target` `id`, `approvedSymbol`) |
| `variant` | `variant` | `id`, `rsIds`, `credibleSets` (`count`, `rows` of `studyLocusId`, `pValueMantissa`, `pValueExponent`, `study` (`id`, `traitFromSource`, `studyType`), `l2GPredictions` (top 3: `score`, `target`)), `note` |
| `coloc` | `credible_set` | `studyLocusId`, `study`, `colocalisation` (`count`, `rows` of `colocalisationMethod`, `h4`, `clpp`, `otherStudyLocus` with its `study`) |
| `vep` | `variants` | `id`, `most_severe_consequence`, `location`, `genes` (up to 10 symbols) |
| `genes` | `build`, `genes` | `gene_id`, `symbol`, `biotype`, `start`, `end`, `strand` |
| `string` | top level | `string_version`, `n_edges`, `edges` (up to 300: `a`, `b`, `score` 0 to 1), `ppi_enrichment` |
| `enrich` | top level | `n_terms`, `terms` (up to 100: `source`, `term_id`, `name`, `p_value`, `term_size`, `intersection_size`, `genes`), `gprofiler_version`, `background` |

## How to read the result

- **L2G score** (0 to 1) is a machine-learning prediction that a gene is the causal gene for that
  credible set; 0.5 or more is commonly used as a confident assignment. It is specific to a
  credible set, biased towards well-studied genes, and not proof.
- **Credible sets of a variant** are returned in API order, not ranked by P or relevance. Raise
  `--n` when a variant sits in hundreds of credible sets.
- **Colocalisation rows**: `h4` is the coloc posterior for a shared causal variant between the two
  credible sets, `clpp` the eCAVIAR colocalisation posterior; `studyType` is `gwas` or a QTL type
  (`eqtl`, `pqtl`, `sqtl`).
- **Association scores** (0 to 1) rank evidence of all kinds; they are not probabilities and grow
  with literature volume. **Tractability** is about the protein, not about whether modulating it
  would treat the disease.
- **VEP**: a coding consequence in a credible set is strong evidence for that gene; an intronic one
  is not evidence for the host gene. `lookup genes` returns non-coding genes and pseudogenes too.
- **STRING**: `ppi_enrichment.p_value` tests whether the set has more interactions than expected
  for a random set of the same size and degree. A value of 0 is below STRING's precision.
- **g:Profiler** P values are g:SCS adjusted. Without a background, all annotated genes are used,
  which is usually too broad for gene lists from GWAS loci.

## What to be aware of

**Decisions left to you.** Which loci and genes to look up and for what purpose (biology or drug
target); which disease identifier fits your phenotype when search returns several; which
enrichment background to use; whether to lift a whole trait to GRCh38 (usually unnecessary for a
handful of variants).

**Errors** (exit code 2): `not_found` (unknown variant, target, disease or credible set; for
variants use GRCh38 `CHR_POS_REF_ALT` and try swapping REF and ALT), `remote_bad_request` (the
service rejected the query; the message is included), `remote_unavailable` (server error or network
failure after three tries; the GRCh37 Ensembl server is less reliable than GRCh38, and the hint
suggests lifting the region to GRCh38), `region_too_large` (more than 5 Mb), `too_many` (more than
200 rsIDs to VEP or 500 genes to STRING), `bad_region`, `bad_param`, `bad_build`.

**Common mistakes.** Using GRCh37 positions with Open Targets; treating a high L2G, a high association
score or an absent record as settled (absence from Open Targets is not evidence of no association);
forgetting that lookups leave no manifest, so they are missing from the report unless you add them.

## Validation

There is no reference implementation to compare with. The unit tests run on recorded responses
(`tests/fixtures/http`), and a nightly job against the live services checks that they still answer
in the expected shape. See [Validation](../validation.md).

## References

- Buniello A, et al. Open Targets Platform: facilitating therapeutic hypotheses building in drug
  discovery. Nucleic Acids Res 2025;53:D1467-D1475.
  doi:[10.1093/nar/gkae1128](https://doi.org/10.1093/nar/gkae1128)
- Dyer SC, et al. Ensembl 2025. Nucleic Acids Res 2025;53:D948-D957.
  doi:[10.1093/nar/gkae1071](https://doi.org/10.1093/nar/gkae1071)
- McLaren W, et al. The Ensembl Variant Effect Predictor. Genome Biol 2016;17:122.
  doi:[10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
- Szklarczyk D, et al. The STRING database in 2023. Nucleic Acids Res 2023;51:D638-D646.
  doi:[10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
- Kolberg L, et al. g:Profiler - interoperable web service for functional enrichment analysis and
  gene identifier mapping (2023 update). Nucleic Acids Res 2023;51:W207-W212.
  doi:[10.1093/nar/gkad347](https://doi.org/10.1093/nar/gkad347)

Open Targets, VEP, STRING and g:Profiler results are not recorded in a manifest: cite them by hand
with the date of the query and the `gprofiler_version` and `string_version` from the output.

See also: [CLI reference](../cli.md), [MCP tools](../mcp.md).
