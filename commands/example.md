---
description: Walk through GeNor on the bundled simulated GWAS pair
---
Run `genor example --out genor_example --json` and load both traits with the commands in its
`next_steps` (the example's ancestry, sample sizes and prevalence are given there; with real data
you would ask the user for them). Make clear the data are simulated.

Then show the interactive flow as it would run on real data:

1. `genor plan genor_example/bmi genor_example/mdd --json`: explain in plain words what can run
   now, what needs a download (with size), and what each analysis adds to the report.
2. Present the MR suggestions and ask the user which direction to run (the simulation planted an
   effect of BMI_sim on MDD_sim, but let them choose). The samples do not overlap (`--overlap none`).
   Without the LD panel use `--clump-mode distance`, and say it is approximate.
3. Clump (`genor clump run ... --mode distance`), show the loci and ask which to follow up; map
   genes (`genor genes run`) only if they want gene-level follow-up.
4. Tell them which sections the report will contain, ask whether to change anything, then build
   it and give them the path to the `.html` file.

Compare the results with the simulation truth in `genor_example/truth.json`, and list what was
not run.
