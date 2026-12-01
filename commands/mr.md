---
description: Two-sample Mendelian randomisation with sensitivity analyses and a STROBE-MR checklist
argument-hint: "<exposure sumstats> <outcome sumstats> [notes]"
---
Use the `mendelian-randomisation` skill for: $ARGUMENTS

1. Load both files if they are not loaded yet (ask for the ancestry of both GWAS, N or case/control
   counts, and the build if it is not inferred).
2. Run `genor plan <dir A> <dir B> --json` and present `mr.pairs[0]`: the variants at p < 5e-8,
   beta/SE, trait type and ancestry of each trait, and the `suggestions` with their reasons
   (either direction, both directions, or why a direction is not advisable). Do not treat the
   order of the arguments as the user's choice of direction.
3. Ask the user, and wait for the answers: which trait is the exposure and which the outcome (or
   both directions), the exposure's units, and whether the samples overlap
   (none/partial/substantial/unknown). If the LD panel is missing, show its size and ask before
   `genor setup`.
4. Run `genor mr run --exposure <dir> --outcome <dir> --overlap <answer> --json` (and the reverse
   run if they chose both directions).
5. Report the IVW estimate (OR for binary outcomes) with its 95% CI, the sensitivity estimators,
   heterogeneity, Egger intercept, Steiger direction and F statistics, and point to
   `strobe_mr.md` for the items the authors must complete. Before building a report, agree its
   sections with the user.
