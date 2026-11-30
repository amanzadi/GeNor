---
description: Check GeNor's setup (backends, reference data) and say what is blocked
allowed-tools: Bash(genor *)
---
Run `genor doctor --json` and summarise for the user in a few lines: platform, which analyses work
now, and what is blocked. For what can be installed, with licences, download and disk sizes, use
`genor setup --json` (or `/genor:setup`). Do not download or install anything; ask first.
