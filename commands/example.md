---
description: Walk through GeNor on the bundled simulated GWAS pair
---
Run `genor example --out genor_example --json`, then follow its `next_steps` to load both traits,
run MR with `--clump-mode distance --overlap none`, clump, map genes (`genor genes run`) and build a
report; give the user the path to the `.html` file. Explain each step briefly
and compare the results with the simulation truth in `genor_example/truth.json`. Make clear the data
are simulated.
