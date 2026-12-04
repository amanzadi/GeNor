---
description: Run the standard post-GWAS pipeline on the user's summary statistics
argument-hint: "<sumstats files and what you want to know>"
---
Use the `genor` skill, then run the standard pipeline for: $ARGUMENTS
The user decides what is analysed and what goes in the report; stop at every **STOP**.

1. `genor doctor --json`.
2. Load and QC each file (`sumstats-qc` skill). Ask the user for ancestry, sample size or
   case/control counts, and the build if it is not inferred. Never guess these. If a column
   mapping, the trait type or which file is which trait is unclear, ask.
3. **STOP: plan.** `genor plan <trait dirs> --json`. Tell the user in plain words what can run
   now, what needs a download (with size) or a tool, what is blocked and why, and what each
   analysis adds to the report. Ask the plan's `ask_user` questions, the first being guided or automatic
   (rerun with `--mode`, `--want`, `--skip`; automatic never downloads): what they want to learn,
   which analyses, and for MR the exposure, outcome, direction(s) and sample overlap. Install
   (`genor setup`) only the components they agree to.
4. Run only the chosen analyses, in the plan's order: LDSC h2 and rg (`heritability-rg`), then
   clumping. **STOP after clumping:** show the loci and ask which to follow up with fine-mapping,
   colocalisation or gene mapping. Then MR (`mendelian-randomisation`), condFDR, locus work and
   `genor genes run` (`gene-pathway-celltype`) as chosen.
5. **STOP before the report:** list the sections the report will contain (one per run directory,
   plus the gene tabs) and ask whether to add or leave out anything. Then `genor report build`
   and give the user the path to the `.html` file.
6. Summarise: key numbers with uncertainty, every serious warning, the decisions that were the
   user's, and what was not run and why.

Stop and ask whenever a result contains `ask_user` or the exit code is 3.
