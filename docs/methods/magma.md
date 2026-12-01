# MAGMA gene and gene-set analysis

## What it answers

[MAGMA](https://cncr.nl/research/magma/) combines the variant P values of a GWAS into a P value for
each **gene** (accounting for LD between the variants, from a reference panel), and then tests
whether **sets of genes** (pathways) or a **gene property** (for example the expression of each gene
in a tissue or cell type) are associated with the trait. Unlike `genor genes run`, which maps
loci to nearby genes and describes them, MAGMA works genome-wide on the full summary statistics and
gives a test.

GeNor drives a copy of MAGMA that you install. MAGMA's licence (free for academic use, no
redistribution) forbids GeNor from bundling or downloading it.

## Requirements

| Item | What it must contain |
|---|---|
| Input trait | A genome-wide trait from [`genor sumstats load`](sumstats.md) with rsIDs in `variant_id` (the MAGMA reference panels are keyed by rsID), `chromosome`, `base_pair_location`, `p_value` and N (`n`); without N the run stops with `n_missing`. |
| MAGMA | Version 1.10 is the one in GeNor's registry. You download it from the MAGMA website, accept its licence and register it (below). |
| Gene location file | From the MAGMA website, **in the same genome build as the trait** (for example `NCBI37.3.gene.loc` for GRCh37). Gene IDs follow this file (Entrez IDs in the NCBI files). |
| Reference panel | A PLINK file set (`.bed`, `.bim`, `.fam`) matching the GWAS ancestry, for example `g1000_eur`; pass the prefix without extension. |
| For gene sets or properties | A gene-set file (`--set-annot`: one set per row, set name then gene IDs) or a gene-property file (`--covar`: first column gene ID, one column per tissue or cell type), with gene IDs that match the gene location file. |

Setup: `genor setup magma` downloads nothing. It lists the manual step. Register your copy with:

```bash
genor backend add magma /path/to/magma      # the executable, or the folder that contains it
genor backend list                          # check that magma is available
```

## How to run it

```bash
genor magma gene TRAIT_DIR --gene-loc GENE_LOC --ref-bfile PANEL_PREFIX [--up-kb 35] [--down-kb 10] [--out DIR]
genor magma sets GENES_RAW (--set-annot FILE | --covar FILE) [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--gene-loc` | required | MAGMA gene location file. |
| `--ref-bfile` | required | Prefix of the reference PLINK files. |
| `--up-kb`, `--down-kb` | 35, 10 | Annotation window upstream and downstream of each gene. |
| `--out`, `-o` | `genor_runs/magma_<trait dir>` (gene), `genor_runs/magma_sets` (sets) | Run directory to write. |
| `GENES_RAW` (sets) | required | The `genes.genes.raw` file written by `magma gene` (path in its `summary.genes_raw`). |
| `--set-annot` | none | Competitive gene-set analysis. |
| `--covar` | none | Gene-property analysis. If both are given, `--covar` is used. |

GeNor passes no `--model` options, so MAGMA's defaults apply. Without `--set-annot` and `--covar`
the command stops with `bad_param`.

MCP: `run_analysis("magma.gene", {"trait": "runs/bmi", "gene_loc": "aux/NCBI37.3.gene.loc", "ref_bfile": "aux/g1000_eur", "up_kb": 35, "down_kb": 10, "out": "runs/magma"})`
and `run_analysis("magma.sets", {"genes_raw": "runs/magma/magma/genes.genes.raw", "set_annot": "aux/sets.txt", "out": "runs/magma_sets"})`.

### Example

Not run here, and no example output is shown: MAGMA cannot be redistributed, so it is not installed
where this page was written, and the example files `bmi_sim` and `mdd_sim` are a HapMap3 subset
that would make a gene-level result meaningless. The commands would be:

```bash
genor magma gene runs/bmi --gene-loc aux/NCBI37.3.gene.loc --ref-bfile aux/g1000_eur --out runs/magma_bmi
genor magma sets runs/magma_bmi/magma/genes.genes.raw --set-annot aux/gene_sets.txt --out runs/magma_sets_bmi
```

## Inputs in detail

`magma gene` writes `snp.loc` (variant ID, chromosome, position) and `pvals.txt` (SNP, P, N, using the
per-variant N when the trait has it, otherwise the trait-level N), then runs

1. `magma --annotate window=UP,DOWN --snp-loc snp.loc --gene-loc GENE_LOC --out annot`
2. `magma --bfile PANEL --pval pvals.txt use=SNP,P ncol=N --gene-annot annot.genes.annot --out genes`

`magma sets` runs `magma --gene-results GENES_RAW --set-annot FILE` (competitive gene-set analysis)
or `magma --gene-results GENES_RAW --gene-covar FILE` (gene-property analysis).

## Outputs in detail

The run's `files` entry is empty; all files are in `<out>/magma/`:

| File | Contents |
|---|---|
| `genes.genes.out` | MAGMA's gene table (MAGMA's own columns, including the gene ID and `P`). |
| `genes.genes.raw` | The input for `magma sets`. |
| `snp.loc`, `pvals.txt`, `annot.genes.annot` | Inputs and the SNP-to-gene annotation. |
| `geneset.gsa.out` or `geneprop.gsa.out` | MAGMA's gene-set or gene-property table. |
| `magma_annotate.log`, `magma_gene.log`, `magma_sets.log` | The commands and MAGMA's output. Read them first when a run fails. |
| `../manifest.json`, `../result.json` | Provenance, with the MAGMA path and version. |

Keys of the JSON `summary`:

| Run | Key | Meaning |
|---|---|---|
| gene | `n_genes` | Genes tested. |
| gene | `bonferroni_p` | `0.05 / n_genes`. |
| gene | `n_sig` | Genes with P below `bonferroni_p`. |
| gene | `top_genes` | The 10 smallest P values: `GENE`, `P`. Gene IDs follow the gene location file; map them to symbols before enrichment. |
| gene | `genes_raw`, `genes_out` | Paths to the two files above. |
| sets | `n_sets` | Rows in MAGMA's `.gsa.out`. |
| sets | `top` | The 10 rows with the smallest `P`, with MAGMA's columns. |
| sets | `gsa_out` | Path to the table. |

## How to read the result

- **Gene P values** use MAGMA's default SNP-wise mean model with LD from the panel. With about
  18,000-19,000 protein-coding genes the Bonferroni threshold is about 2.7e-6. P values of neighbouring
  genes are not independent: adjacent significant genes often reflect one signal.
- **Gene sets** are tested **competitively**: whether genes in the set are more associated than other
  genes, not merely associated. By default MAGMA conditions on gene size, gene density and minor
  allele count.
- **Gene properties** regress the gene association on a continuous covariate per gene; each column is
  tested separately. Tissue analyses published with FUMA condition on average expression across
  tissues, which GeNor cannot pass yet, so results are not directly comparable to FUMA's.
- **Multiple testing.** GeNor reports raw P values for sets and properties. Apply Bonferroni or FDR
  over `n_sets` (or over the number of tissues or cell types) and state which.
- Gene-set enrichment of genes taken from GWAS hits is biased towards long, well-studied genes;
  significance does not show that a pathway is causal.

## What to be aware of

**Decisions left to you.**

- Whether to install MAGMA at all: the licence is yours to accept.
- Which gene-set or gene-property files to use (MSigDB needs registration; check each licence and
  the gene ID type) and which background and correction to apply.
- The annotation window, if your field uses another.

**Warnings.** GeNor adds none for MAGMA runs.

**Errors:** `backend_missing` (MAGMA not registered), `backend_not_found` (path given to
`backend add` does not exist or lacks the executable), `backend_failed` (MAGMA exited with an error;
the hint holds the log tail), `file_not_found` (gene location file or `<ref-bfile>.bed`),
`n_missing`, `bad_param` (`magma sets` without `--set-annot` or `--covar`).

**Common mistakes.** Variant IDs that are not rsIDs (annotation works, then almost no variant matches
the reference: check the SNP counts in `magma_gene.log`); a gene location file in another build than
the trait; a reference panel of a different ancestry; gene IDs in the set file that do not match the
gene location file (zero-size sets). Not in GeNor: other MAGMA models and conditioning options,
partitioned LDSC, and automatic download of auxiliary files.

## Validation

GeNor's MAGMA wrapper has no automated test, because MAGMA cannot be installed in continuous
integration. The statistics are MAGMA's own. See [Validation](../validation.md).

## References

- de Leeuw CA, Mooij JM, Heskes T, Posthuma D. MAGMA: generalized gene-set analysis of GWAS data.
  PLoS Comput Biol 2015;11:e1004219.
  doi:[10.1371/journal.pcbi.1004219](https://doi.org/10.1371/journal.pcbi.1004219)

See also: [Genes, networks, pathways, tissues](genes.md), [CLI reference](../cli.md).
