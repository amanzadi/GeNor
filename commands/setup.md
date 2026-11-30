---
description: Choose which GeNor tools and reference data to install, with licences and sizes
allowed-tools: Bash(genor *)
---
Run `genor setup --json`. European reference data is the default: show the European components
(`"default": true`) first, then the ancestry-neutral ones, one row per component that is not installed: what it enables, the licence
of each item, the download size and the size on disk. Say which components their planned analysis
needs and ask which ones they want (`ask_user`). Do not offer other ancestries: the components under
`on_request` (East Asian, African, admixed American, South Asian) are installed only when the user
asks for one, or when their GWAS is of that ancestry. If they do ask, show that component's licences
and sizes like any other. Setup never sets a trait's ancestry; that is always asked and given with
`--ancestry`.

Then run `genor setup <chosen components> --json` and show `to_install`, `total_download`, `total_disk`
and any `manual_steps` (MAGMA and the pleioFDR package are installed by the user). Only after the user
agrees to that total and those licences, run `genor setup <chosen components> --yes --json`.
