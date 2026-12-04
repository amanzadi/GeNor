---
description: Plan a GeNor analysis with the user before running anything
argument-hint: "<loaded trait directories> [earlier run directories]"
allowed-tools: Bash(genor *)
---
Use the `genor` skill ("Agree the plan with the user"). Run `genor plan $ARGUMENTS --json`. If a
path is a raw GWAS file rather than a loaded trait directory, load it first (`sumstats-qc` skill),
asking for ancestry, sample size or case/control counts and build as needed.

The first `ask_user` question is how to work: `guided` (you ask what they want to learn and what to
leave out, then propose only those analyses) or `automatic` (the standard analyses that can run now;
it never downloads or installs, and still asks for facts only they have). Ask it first, then rerun
`genor plan ... --mode guided|automatic [--want <analysis>]... [--skip <analysis>]...` (analysis names as
in `analyses[].analysis`). Run and report only `selected` analyses.

Present the plan in plain language, not as JSON:

1. What GeNor knows about each trait and what is missing (`traits[].missing`).
2. What can run now, what needs a download (component, download and disk size) or a tool the
   user installs, and what is blocked by a missing fact, each with one line on what it adds to
   the report.
3. For each pair, the MR suggestions with their reasons (`mr.pairs[].suggestions`). Do not pick
   a direction.

Then put the `ask_user` questions to the user, in order. Do not run, download or install
anything in this command. When the user has answered, follow `next_steps` for the analyses they
chose only, stopping at each checkpoint in the `genor` skill.
