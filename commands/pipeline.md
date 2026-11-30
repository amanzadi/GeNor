---
description: Run the standard post-GWAS pipeline on the user's summary statistics
argument-hint: "<sumstats files and what you want to know>"
---
Use the `genor` skill, then run the standard pipeline for: $ARGUMENTS

1. `genor doctor --json`. If something the analysis needs is missing, go through `genor setup` with the user.
2. Load and QC each file (`sumstats-qc` skill). Ask the user for ancestry, sample size or case/control
   counts, and the build if it is not inferred. Never guess these.
3. LDSC h2 for each trait and rg between traits (`heritability-rg`), if the reference data is
   available or the user agrees to fetch it.
4. Clump into loci. Then do only what the user's question needs (MR, condFDR, fine-mapping, coloc,
   gene mapping).
5. If the user wants genes, networks, pathways or tissues: `genor genes run --loci <clump run>`
   (`gene-pathway-celltype` skill).
6. Build a report with `genor report build`, give the user the path to the `.html` file, and
   summarise: key numbers with uncertainty, every serious warning, and the decisions that were left
   to the user.

Stop and ask whenever a result contains `ask_user` or the exit code is 3.
