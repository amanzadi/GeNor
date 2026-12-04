# Roadmap

Release 0.1 covers milestones 1–3 of the plan (skeleton, sumstats, core statistics) plus the
agent surfaces (skills, MCP server, Claude Code plugin) and parts of the locus and biology
milestones (ABF fine-mapping, coloc ABF, MAGMA driver, Open Targets / Ensembl / STRING /
g:Profiler lookups).

Release 0.1.1 added `genor setup`, `genor genes run`, the new HTML report, AFR/AMR/SAS clumping,
EAS LDSC and input safeguards. Since then: native SuSiE-RSS fine-mapping with LD from the
1000 Genomes panel (`genor finemap susie`) and coloc-SuSiE (`genor coloc susie`), validated against
susieR 0.14.2 and coloc 5.2.3, plus GCTA-COJO (`genor cojo run`) and mtCOJO (`genor cojo mt`), which
drive the pinned GCTA binary, partitioned h2 (`genor ldsc partitioned`, baselineLD v2.2) and
LDSC-SEG (`genor ldsc cts`), validated against the original `ldsc.py`, LDSC h2/rg for AFR, AMR
and SAS with the Pan-UKB LD scores, eQTL Catalogue lookups and `genor qtl fetch` (tabix over HTTPS),
a local SNP2GENE, `genor genes map`, and Genomic SEM (`genor gsem ldsc`, `genor gsem model`)
in GeNor's own private R (`genor setup r`). See the
[changelog](https://github.com/amanzadi/GeNor/blob/main/CHANGELOG.md).

## Next

- **Locus level**: eQTL Catalogue release 8 (GTEx v10) by region once EBI publishes tabix files (today
  they are parquet only).
- **Biology**: MAGMA auxiliary files via refdata; gene-property (tissue / cell type) inputs.
- **LDSC**: S-LDSC and LDSC-SEG for non-EUR traits (needs frequency files and baseline LD scores
  for those panels); a public, account-free source of the LDSC-SEG cell-type LD scores (they are
  only in a requester-pays bucket, so `genor ldsc cts` takes user-supplied files); mtCOJO with the
  Pan-UKB (genome-wide) LD scores.
- **More methods in GeNor's private R** (`genor setup r`, today Genomic SEM only): Genomic SEM GWAS
  (`userGWAS`, `commonfactorGWAS`), susieR cross-check, MR-PRESSO, MVMR, CAUSE.
- **PRS weights** (PRS-CS, vendored MIT) and PGS Catalog lookup; no genotype scoring.
- **Release**: PyPI (trusted publishing; needs the maintainer's PyPI project), docs site,
  recorded end-to-end agent demo, validated `.mcpb` Desktop extension.

## On hold

Anything that does not run on both macOS and Linux waits here until it does.

- [ ] **SMR/HEIDI.** The driver, the QTL catalogue (GTEx v8 lite pinned; eQTLGen, Westra, BrainMeta,
  GTEx v8 full and v10 as pointers) and the tests are written and verified against the Linux x86-64
  binary. On hold because the pinned macOS arm64 SMR 1.4.3 binary crashes with a segmentation fault
  on macOS 27.2.1 when it reads a QTL file. Resume when a working macOS build exists (an upstream
  fix, or a source build that passes the end-to-end test). The work is kept on the branch `on-hold/smr`.
- [ ] **MiXeR / GSA-MiXeR.** Not started beyond design. Upstream ships only a Linux x86-64 container
  (which also bundles MAGMA, so GeNor must not download it) and the build is x86-only (an upstream
  request for ARM is open); it needs about 32 GB RAM and a 6.6 GB reference. Resume when it can run
  on both platforms, or as a Linux-only opt-in if the owner decides to allow one.

Open follow-ups that are not platform problems:

- [ ] One PLINK call instead of 22 for the multi-population (AFR, AMR, SAS) panels.
- [ ] An automated browser test for the report's page script.
- [ ] Test SuSiE on the EAS and AFR/AMR/SAS panels and on real public GWAS data.

## Release gate

1. `uv run pytest` and `uv run pytest -m slow` pass on Linux x86-64 and macOS arm64.
2. Clean-machine run: `uvx --from . genor doctor` and the example pipeline with no R/conda/Docker.
3. End-to-end on the example plus two public traits downloaded by hand (e.g. PGC MDD and a GWAS
   Catalog BMI study); report inspected by hand.
4. Agent test in Claude Code (plugin) and Claude Desktop (MCP only): "estimate the genetic
   correlation and causal effect of BMI on depression from these two files" completes and stops
   to ask about ancestry, prevalence, sample overlap and large downloads. Codex and opencode:
   smoke run of the same prompt.
