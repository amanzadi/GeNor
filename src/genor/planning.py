# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""``genor plan``: what GeNor can do with a set of loaded traits, and what to ask the user first.

Runs no analysis and downloads nothing. Availability comes from the code the analyses use
(``methods.ldsc.refs_for``, ``methods.clump.panel_for``, ``refdata.is_installed``,
``backends.find``) and sizes from ``genor.bundles``, so the plan cannot drift from what a run
would do.
"""

from __future__ import annotations

import json
from itertools import combinations, permutations
from pathlib import Path
from typing import Any

import pandas as pd

from genor import backends, bundles, refdata
from genor.errors import GenorError, NeedsUserDecision
from genor.guards import ANCESTRIES, check_ancestry

GWS = 5e-8
EVERY_RUN = "Every run also adds to Methods, Caveats (its warnings) and References (its citations)."
REPORT = {
    "ldsc.h2": "A Findings sentence and a Results block under 'Heritability'",
    "ldsc.rg": "A Findings sentence and a Results block under 'Genetic correlation' (with the cross-trait intercept)",
    "clump": "A Findings sentence and a Results block under 'Loci' (index variants)",
    "mr": "A Findings sentence and a Results block under 'Mendelian randomisation' (estimates, sensitivity "
          "analyses, scatter, forest, funnel, leave-one-out, STROBE-MR checklist)",
    "pleio": "A Findings sentence and a Results block under 'Pleiotropy (condFDR/conjFDR)'",
    "finemap": "A Findings sentence and a Results block under 'Fine-mapping' (credible set), one per locus",
    "finemap.susie": "A Findings sentence and a Results block under 'Fine-mapping' beside ABF (credible sets, locus "
                     "plot, per-variant and LD-diagnostics tables)",
    "coloc": "A Findings sentence and a Results block under 'Colocalisation' (PP.H0 to PP.H4), one per locus",
    "coloc.susie": "A Findings sentence and a Results block under 'Colocalisation' (table of credible-set pairs "
                   "with PP.H0 to PP.H4)",
    "genes": "A Findings sentence, a Results block under 'Genes, network and pathways', and the Genes, Network, "
             "Pathways and Tissues & cells tabs",
    "magma": "A Findings sentence and a Results block under 'Gene analysis (MAGMA)'",
    "meta": "A Findings sentence and a Results block under 'Traits and QC'; the result is a new trait",
    "liftover": "A Results block under 'Traits and QC' and a Methods step (the lifted trait replaces the original as input)",
    "qc": "A Findings sentence and a Results block under 'Traits and QC' (QC counts, Manhattan, QQ)",
}
QUESTION_SETS = {
    "are these traits genetically related": ["ldsc.h2 (each trait)", "ldsc.rg (each pair)"],
    "does A affect B": ["ldsc.rg (cross-trait intercept: evidence on sample overlap)", "mr (the chosen direction)"],
    "which genes or pathways are involved": ["clump (each trait)", "genes (each clumped trait)"],
    "which variant in a locus is causal, and is it shared with another trait": [
        "finemap.abf or finemap.susie (the locus)", "coloc.abf or coloc.susie (the locus, both traits)"],
}


# ------------------------------------------------------------------ helpers


def _setup_cost(component: str) -> dict[str, Any]:
    p = bundles.plan([component])
    out = {"component": component, "download": p["total_download"], "disk": p["total_disk"],
           "install": f"genor setup {component} --yes   (after the user agrees to the licences and size)"}
    if p["manual_steps"]:
        out["manual_steps"] = p["manual_steps"]
    return out


def _blocked(fn) -> str | None:
    """Run an availability check from the analysis code; return the reason it would stop, or None."""
    try:
        fn()
    except NeedsUserDecision as e:
        return f"{e.message} Ask: {e.question}"
    except GenorError as e:
        return e.message + (f" {e.hint}" if e.hint else "")
    return None


def _ldsc_block(t: dict[str, Any]) -> tuple[str | None, dict[str, Any] | None]:
    from genor.methods.ldsc import REFS, refs_for

    if why := _blocked(lambda: refs_for(t["ancestry"])):
        return why, None
    if not t["n"]:
        return f"{t['name']} has no sample size; LDSC needs N. Reload with --n (or --n-cases/--n-controls).", None
    ref, w = refs_for(t["ancestry"])
    if not (refdata.is_installed(ref) and refdata.is_installed(w)):
        cost = _setup_cost(REFS[t["ancestry"]][2])
        return (f"LD scores for {t['ancestry']} are not installed ({cost['download']} download). "
                f"Ask the user, then: {cost['install'].split('   ')[0]}"), cost
    return None, None


def _clump_block(t: dict[str, Any]) -> tuple[str | None, dict[str, Any] | None, bool]:
    """Why PLINK clumping (the default for loci and MR instruments) cannot run for this trait, its setup
    cost, and whether distance pruning is a reasonable fallback to offer."""
    from genor.methods.clump import COMPONENTS, panel_for
    from genor.sumstats.load import TraitMeta

    meta = TraitMeta(trait=t["name"], ancestry=t["ancestry"], build=t["build"])
    if why := _blocked(lambda: panel_for(meta, None)):
        return why, None, False
    panel = panel_for(meta, None)
    pbuild = refdata.entry(panel)["build"]
    if not t["has_positions"]:
        return f"{t['name']} has no chromosome/position columns. Reload with --col chromosome=... " \
               "--col base_pair_location=...", None, False
    if t["build"] != pbuild:
        return (f"The LD panel is {pbuild} but {t['name']} is on {t['build'] or 'an unknown build'}. "
                f"Lift it over first: genor sumstats liftover {t['dir']} --to {pbuild}"), None, False
    if not t["has_rsids"]:
        return f"PLINK clumping matches by rsID and {t['name']} has none. Use --mode distance (ask the user).", None, True
    comp = COMPONENTS[t["ancestry"]]
    if backends.find("plink2") is None or not refdata.is_installed(panel):
        cost = _setup_cost(comp)
        return (f"PLINK 2 and the 1000 Genomes {t['ancestry']} panel are needed ({cost['download']} download, "
                f"{cost['disk']} on disk). Ask the user, then: {cost['install'].split('   ')[0]}"), cost, True
    return None, None, False


def _susie_block(t: dict[str, Any]) -> tuple[str | None, dict[str, Any] | None]:
    """Why SuSiE-RSS (finemap.susie, coloc.susie) cannot run for this trait: PLINK 2, the panel for its ancestry,
    positions, and a known N (the same checks as the commands; the panel check is the clumping one)."""
    why, cost, _ = _clump_block(t)
    if why:
        return why, cost
    if not (t["n"] or t["has_variant_n"]):  # commands._susie_n: per-variant n column first, then the trait N
        return f"{t['name']} has no sample size; SuSiE-RSS needs N. Reload with --n (or --n-cases/--n-controls).", None
    return None, None


def _entry(analysis: str, traits: list[str], command: str, *, why_not: str | None = None,
           cost: dict[str, Any] | None = None, decisions: list[str] | None = None,
           report: str | None = None, extra: dict[str, Any] | None = None) -> dict[str, Any]:
    return {"analysis": analysis, "traits": traits, "available": why_not is None, "why_not": why_not,
            "command": command, "adds_to_report": report or REPORT.get(analysis) or REPORT[analysis.split(".")[0]],
            "decisions": decisions or [], "cost": {"downloads": [cost] if cost else [], **(extra or {})}}


# ------------------------------------------------------------------ trait facts


def trait_facts(d: Path) -> dict[str, Any]:
    import pyarrow.parquet as pq

    from genor.commands import example_sha256

    meta = json.loads((d / "sumstats.json").read_text()) if (d / "sumstats.json").exists() else {"trait": d.name}
    cols = set(pq.read_schema(d / "sumstats.parquet").names)
    df = pd.read_parquet(d / "sumstats.parquet", columns=[c for c in ("p_value", "variant_id", "n") if c in cols])
    binary = meta.get("trait_type") == "binary"
    t = {"dir": str(d), "name": meta["trait"], "trait_type": meta.get("trait_type", "quantitative"),
         "n": meta.get("n"), "n_cases": meta.get("n_cases"), "n_controls": meta.get("n_controls"),
         "ancestry": meta.get("ancestry"), "build": meta.get("build"), "build_inferred": meta.get("build_inferred"),
         "n_variants": len(df), "n_genome_wide_sig": int((df["p_value"] < GWS).sum()) if "p_value" in df else 0,
         "has_beta_se": {"beta", "standard_error"} <= cols,
         "has_positions": {"chromosome", "base_pair_location"} <= cols,
         "has_rsids": bool("variant_id" in df and df["variant_id"].astype(str).str.startswith("rs").any()),
         "has_allele_frequency": "effect_allele_frequency" in cols,
         "has_variant_n": bool("n" in df and df["n"].notna().any()),
         "population_prevalence": meta.get("population_prevalence"),
         "prevalence_known": meta.get("population_prevalence") is not None if binary else None,
         "simulated_example": meta.get("source_sha256") in example_sha256(),
         "source": meta.get("source")}
    reload = f"genor sumstats load {t['source'] or '<file>'} --trait {t['name']} --out {d}"
    miss = []

    def need(fact: str, why: str, fix: str) -> None:
        miss.append({"fact": fact, "why": why, "fix": fix})

    if t["ancestry"] in (None, "UNKNOWN"):
        need("ancestry", "Picks the LD reference for LDSC, clumping and MR; never guessed.", f"{reload} --ancestry <EUR|EAS|...>")
    elif t["ancestry"] == "multi":
        need("ancestry", "Multi-ancestry GWAS: LD-based methods will ask whether to use a single-ancestry panel.",
             "Ask the user which ancestry makes up most of the sample.")
    if t["build"] is None:
        need("build", "Positions could not be matched to GRCh37 or GRCh38; LD panels and coloc need it.",
             f"{reload} --build <GRCh37|GRCh38>")
    if not t["n"]:
        need("n", "LDSC and MR diagnostics need the sample size.", f"{reload} --n <N>  (or --n-cases/--n-controls)")
    if binary and not (t["n_cases"] and t["n_controls"]):
        need("case_control_counts", "Liability-scale h2 needs the sample prevalence.",
             f"{reload} --n-cases <cases> --n-controls <controls>")
    if binary and t["population_prevalence"] is None:
        need("population_prevalence", "Converts h2 to the liability scale (not the sample prevalence).",
             f"{reload} --population-prevalence <K>  (or genor ldsc h2 --pop-prev <K>)")
    if not t["has_beta_se"]:
        need("beta_and_se", "MR needs per-variant beta and SE; this trait has Z/P only.",
             "Reload from a file with beta (or OR) and standard error columns.")
    if not t["has_positions"]:
        need("positions", "Clumping, fine-mapping, colocalisation and gene mapping need positions.",
             f"{reload} --col chromosome=<COL> --col base_pair_location=<COL>")
    if t["n_genome_wide_sig"] == 0:
        need("genome_wide_significant_variants", "No variant has p < 5e-8: clumping finds no loci and the "
             "trait cannot be an MR exposure at the default threshold.", "Nothing to reload; see the mr block.")
    t["missing"] = miss
    return t


# ------------------------------------------------------------------ existing runs


def _runs(dirs: list[Path]) -> list[dict[str, Any]]:
    out = []
    for d in dirs:
        m = json.loads((d / "manifest.json").read_text())
        res = json.loads((d / "result.json").read_text()) if (d / "result.json").exists() else {}
        traits = [str(Path(i["path"]).parent.resolve()) for i in m.get("inputs", [])]
        out.append({"dir": str(d), "command": m.get("command"), "status": m.get("status"),
                    "trait_dirs": traits, "trait_names": [i.get("trait") for i in m.get("inputs", [])],
                    "params": m.get("params") or {}, "summary": res.get("summary") or {}})
    return out


def _done(runs: list[dict[str, Any]], command: str, *trait_dirs: str) -> str | None:
    want = [str(Path(t).resolve()) for t in trait_dirs]
    for r in runs:
        if r["command"] == command and r["status"] == "ok" and r["trait_dirs"][:len(want)] == want:
            return r["dir"]
    return None


# ------------------------------------------------------------------ the plan


def plan(paths: list[Path]) -> dict[str, Any]:
    trait_dirs, run_dirs = [], []
    for p in map(Path, paths):
        if (p / "sumstats.parquet").exists():
            trait_dirs.append(p)
        elif (p / "manifest.json").exists():
            run_dirs.append(p)
        else:
            raise GenorError(f"{p} is neither a loaded trait nor a run directory.", code="not_a_trait_dir",
                             hint="Pass the --out directories of genor sumstats load (and, optionally, of "
                                  "earlier genor runs).")
    if not trait_dirs:
        raise GenorError("No trait directories given.", code="plan_needs_traits",
                         hint="Load the GWAS first: genor sumstats load <file> --trait NAME --out DIR, then "
                              "genor plan DIR [DIR ...].")
    traits = [trait_facts(d) for d in trait_dirs]
    runs = _runs(run_dirs)
    base = Path(trait_dirs[0]).parent
    analyses: list[dict[str, Any]] = []

    def add(e: dict[str, Any], command: str, *dirs: str) -> None:
        e["done"] = _done(runs, command, *dirs)
        analyses.append(e)

    for t in traits:
        add(_entry("qc", [t["name"]], f"(done by genor sumstats load; read {t['dir']}/result.json)",
                   decisions=["Review lambda_gc, QC losses and every serious warning with the user."]),
            "sumstats.load")
        analyses[-1]["done"] = t["dir"]
    builds = {t["build"] for t in traits if t["build"]}
    if len(builds) > 1:
        for t in traits:
            if t["build"] != "GRCh37":
                ok = refdata.is_installed("chain-hg38-to-hg19")
                add(_entry("liftover", [t["name"]], f"genor sumstats liftover {t['dir']} --to GRCh37 "
                           f"--out {base}/{Path(t['dir']).name}_GRCh37",
                           why_not=None if ok else "The chain files are not installed. Ask the user, then: "
                                                   "genor setup liftover --yes",
                           cost=None if ok else _setup_cost("liftover"),
                           decisions=["The traits are on different builds. GRCh37 matches GeNor's LD panels and "
                                      "LD scores; agree the target build with the user."]),
                    "sumstats.liftover", t["dir"])
    for t in traits:
        why, cost = _ldsc_block(t)
        dec = []
        if t["trait_type"] == "binary":
            dec = [f"Uses the population prevalence recorded at load ({t['population_prevalence']}) for the "
                   "liability scale; confirm it with the user." if t["population_prevalence"] is not None else
                   f"Population prevalence of {t['name']} for the liability scale (--pop-prev)."]
        add(_entry("ldsc.h2", [t["name"]], f"genor ldsc h2 {t['dir']} --out {base}/h2_{Path(t['dir']).name}",
                   why_not=why, cost=cost, decisions=dec), "ldsc.h2", t["dir"])
    for a, b in combinations(traits, 2):
        why, cost = _ldsc_block(a)
        why = why or _ldsc_block(b)[0]
        if not why and a["ancestry"] != b["ancestry"]:
            why = (f"{a['name']} is {a['ancestry']} and {b['name']} is {b['ancestry']}: standard LDSC rg needs one "
                   "ancestry. Cross-ancestry rg (Popcorn) is not in GeNor.")
        add(_entry("ldsc.rg", [a["name"], b["name"]],
                   f"genor ldsc rg {a['dir']} {b['dir']} --out {base}/rg_{Path(a['dir']).name}_{Path(b['dir']).name}",
                   why_not=why, cost=cost), "ldsc.rg", a["dir"], b["dir"])
    clump_why = {t["name"]: _clump_block(t) for t in traits}
    for t in traits:
        why, cost, distance_ok = clump_why[t["name"]]
        if not why and t["n_genome_wide_sig"] == 0:
            why = f"{t['name']} has no variant with p < 5e-8, so there are no loci to clump."
        e = _entry("clump", [t["name"]], f"genor clump run {t['dir']} --out {base}/clump_{Path(t['dir']).name}",
                   why_not=why, cost=cost,
                   decisions=["Which loci to follow up (asked after clumping)."])
        if why and distance_ok and t["n_genome_wide_sig"]:
            e["fallback"] = {"command": e["command"] + " --mode distance",
                             "caveat": "Distance pruning ignores LD (approximate; serious warning). Only if the "
                                       "user agrees."}
        add(e, "clump", t["dir"])
    for x, y in permutations(traits, 2):
        why = None
        if not (x["has_beta_se"] and y["has_beta_se"]):
            why = "MR needs beta and SE in both traits: " + ", ".join(
                t["name"] for t in (x, y) if not t["has_beta_se"]) + " has none (mr_needs_beta_se)."
        elif x["n_genome_wide_sig"] == 0:
            why = (f"{x['name']} has no variant with p < 5e-8, so it has no instruments. Relaxing the threshold "
                   "(e.g. --p-threshold 5e-6) adds weak instruments: only if the user agrees.")
        cw, cost, distance_ok = clump_why[x["name"]]
        why = why or cw
        cmd = (f"genor mr run --exposure {x['dir']} --outcome {y['dir']} --overlap <none|partial|substantial|unknown> "
               f"--out {base}/mr_{Path(x['dir']).name}_{Path(y['dir']).name}")
        e = _entry("mr", [x["name"], y["name"]], cmd, why_not=why, cost=cost,
                   decisions=["Exposure, outcome and direction (see the mr block).", "Sample overlap (--overlap)."],
                   extra={"note": "1000 bootstrap replicates; over MCP it may return a job_id to poll."})
        e["exposure"], e["outcome"] = x["name"], y["name"]
        if why and why == cw and distance_ok:
            e["fallback"] = {"command": cmd + " --clump-mode distance",
                             "caveat": "Instruments pruned by distance only (approximate; serious warning). Only "
                                       "if the user agrees."}
        add(e, "mr", x["dir"], y["dir"])
    pcost = _setup_cost("pleio")
    p_missing = not (backends.find("pleiofdr") and refdata.is_installed("pleiofdr-template")
                     and refdata.is_installed("pleiofdr-ref-eur"))
    for stat, pairs in (("condfdr", list(permutations(traits, 2))), ("conjfdr", list(combinations(traits, 2)))):
        for a, b in pairs:
            # the same check pleio.run makes: its reference is 1000G EUR only
            why = next(filter(None, (_blocked(lambda t=t: check_ancestry(
                t["ancestry"], "EUR", f"the pleioFDR reference (1000G EUR) for {t['name']}")) for t in (a, b))), None)
            needs_setup = not why and p_missing
            if needs_setup:
                why = (f"pleioFDR and its EUR reference are not installed ({pcost['download']} download, "
                       f"{pcost['disk']} on disk, about 12 GB RAM). Ask the user, then: genor setup pleio --yes")
            add(_entry(f"pleio.{stat}", [a["name"], b["name"]],
                       f"genor pleio run {a['dir']} {b['dir']} --stat {stat} --out "
                       f"{base}/{stat}_{Path(a['dir']).name}_{Path(b['dir']).name}",
                       why_not=why, cost=pcost if needs_setup else None,
                       decisions=[f"FDR threshold (default {0.01 if stat == 'condfdr' else 0.05})."]),
                f"pleio.{stat}", a["dir"], b["dir"])
    for t in traits:
        usable = t["has_positions"] and (t["has_beta_se"] or (t["has_allele_frequency"] and t["n"]))
        why = None if usable else f"{t['name']} needs positions and beta+SE (or allele frequency and N)."
        if not why and t["n_genome_wide_sig"] == 0:
            why = f"{t['name']} has no genome-wide significant locus to fine-map."
        add(_entry("finemap.abf", [t["name"]], f"genor finemap abf {t['dir']} --lead <variant from clumping>",
                   why_not=why, report=REPORT["finemap"],
                   decisions=["Which loci (asked after clumping)."]), "finemap.abf", t["dir"])
    for a, b in combinations(traits, 2):
        why = next((f"{t['name']} needs positions and beta+SE (or allele frequency and N)." for t in (a, b)
                    if not (t["has_positions"] and (t["has_beta_se"] or (t["has_allele_frequency"] and t["n"])))), None)
        if not why and a["build"] != b["build"]:
            why = f"Builds differ ({a['build']} vs {b['build']}): lift one trait over first (see liftover)."
        add(_entry("coloc.abf", [a["name"], b["name"]],
                   f"genor coloc abf {a['dir']} {b['dir']} --lead <variant from clumping>",
                   why_not=why, report=REPORT["coloc"], decisions=["Which loci (asked after clumping)."]),
            "coloc.abf", a["dir"], b["dir"])
    sdec = ["Number of effects L (default 10): the most causal signals the region may hold.",
            "Credible-set coverage (default 0.95) and minimum purity (0.5).",
            "Whether to trust credible sets from a meta-analysed GWAS: its LD differs from the panel's, so flagged "
            "variants and mismatch warnings need the user's judgement.",
            "Whether to trust the credible sets when the LD check flags variants, or to fix the alleles/build and "
            "rerun (flagged variants are kept and reported; there is no option to drop them).",
            "Which loci (asked after clumping)."]
    for t in traits:
        why, cost = _susie_block(t)
        add(_entry("finemap.susie", [t["name"]], f"genor finemap susie {t['dir']} --lead <variant from clumping> --out "
                   f"{base}/susie_{Path(t['dir']).name}", why_not=why, cost=cost, decisions=sdec,
                   extra={"note": "Uses LD from the 1000 Genomes panel of the trait's ancestry (out-of-sample LD): "
                                  "check the diagnostics before trusting a credible set."}),
            "finemap.susie", t["dir"])
    for a, b in combinations(traits, 2):
        why, cost = _susie_block(a)
        if not why:
            why, cost = _susie_block(b)
        if not why and a["build"] != b["build"]:
            why = f"Builds differ ({a['build']} vs {b['build']}): lift one trait over first (see liftover)."
        if not why and a["ancestry"] != b["ancestry"]:
            why = f"{a['name']} is {a['ancestry']} and {b['name']} is {b['ancestry']}: both traits share one LD panel."
        add(_entry("coloc.susie", [a["name"], b["name"]], f"genor coloc susie {a['dir']} {b['dir']} --lead <variant "
                   f"from clumping> --out {base}/coloc_susie_{Path(a['dir']).name}_{Path(b['dir']).name}",
                   why_not=why, cost=cost, decisions=sdec,
                   extra={"note": "Tests every pair of credible sets; needs a credible set in both traits. coloc-SuSiE "
                                  "uses p12 = 5e-6, ABF uses 1e-5."}),
            "coloc.susie", a["dir"], b["dir"])
    gcost = _setup_cost("genes")
    for t in traits:
        clump_ok = next(e for e in analyses if e["analysis"] == "clump" and e["traits"] == [t["name"]])
        why = None if t["n_genome_wide_sig"] and t["has_positions"] else f"{t['name']} has no loci to map."
        if not why and not clump_ok["done"] and not clump_ok["available"]:
            why = (f"Needs a clump run of {t['name']} first, and clumping is blocked: see the clump entry "
                   "(its fix, or its --mode distance fallback if the user agrees).")
        add(_entry("genes", [t["name"]], f"genor genes run --loci {clump_ok['done'] or base / ('clump_' + Path(t['dir']).name)}"
                   f" --out {base}/genes_{Path(t['dir']).name}", why_not=why,
                   decisions=["Whether to include gene-level follow-up at all; a background gene list "
                              "for enrichment (--background)."],
                   extra={"online": "Queries Ensembl, STRING and g:Profiler over the internet.",
                          "optional_download": gcost if gcost["download"] != "0 B" else None,
                          "needs": "a clump run of this trait"}),
            "genes", t["dir"])
    magma = backends.find("magma")
    for t in traits:
        add(_entry("magma.gene", [t["name"]],
                   f"genor magma gene {t['dir']} --gene-loc <file> --ref-bfile <prefix>",
                   why_not=None if magma else "MAGMA is not installed; its licence forbids bundling. "
                                              + backends.entry("magma")["install"],
                   report=REPORT["magma"],
                   decisions=["The gene location file and MAGMA reference (the user supplies both)."]),
            "magma.gene", t["dir"])
    groups: dict[str, list[dict[str, Any]]] = {}
    for t in traits:
        # shortcut: cohorts of one trait are spotted by a shared first name token (BMI_ukb, BMI_giant)
        groups.setdefault("".join(ch if ch.isalnum() else " " for ch in t["name"].lower()).split()[0], []).append(t)
    for g in (g for g in groups.values() if len(g) > 1):
        why = None if len({t["build"] for t in g}) == 1 else "Builds differ: lift over first."
        add(_entry("meta", [t["name"] for t in g], "genor meta run " + " ".join(t["dir"] for t in g)
                   + f" --name <trait name> --out {base}/meta", why_not=why,
                   decisions=["Are these cohorts of the same phenotype, without overlapping samples?"]), "meta")

    mr = _mr_block(traits, runs)
    out = {"status": "ok", "command": "plan",
           "summary": {"n_traits": len(traits), "n_runs_given": len(runs),
                       "n_available": sum(e["available"] for e in analyses),
                       "n_blocked": sum(not e["available"] for e in analyses)},
           "traits": traits, "analyses": analyses, "report_note": EVERY_RUN, "mr": mr,
           "recommended_sets": QUESTION_SETS,
           "ask_user": _questions(traits, analyses, mr, runs),
           "next_steps": _next_steps(traits, analyses, base),
           "policy": "Nothing has been run or downloaded. Agree the plan with the user before running anything; "
                     "run only analyses the user chose."}
    if any(t["simulated_example"] for t in traits):
        out["note"] = "These are GeNor's simulated example traits: results demonstrate the methods only."
    return out


def _mr_block(traits: list[dict[str, Any]], runs: list[dict[str, Any]]) -> dict[str, Any]:
    pairs = []
    for a, b in combinations(traits, 2):
        rg = next((r for r in runs if r["command"] == "ldsc.rg" and r["status"] == "ok" and
                   set(r["trait_dirs"]) == {str(Path(a["dir"]).resolve()), str(Path(b["dir"]).resolve())}), None)
        stated = next((r["params"].get("overlap") for r in runs if r["command"] == "mr" and r["params"].get("overlap")
                       and set(r["trait_dirs"]) == {str(Path(a["dir"]).resolve()), str(Path(b["dir"]).resolve())}), None)
        overlap = {"stated_by_user": stated or "not stated: ask"}
        if rg:
            s = rg["summary"]
            overlap["ldsc_cross_trait_intercept"] = {k: s.get(k) for k in ("gencov_intercept", "gencov_intercept_se",
                                                                             "gencov_intercept_p")}
        else:
            overlap["ldsc_cross_trait_intercept"] = "not run: genor ldsc rg gives evidence on overlap"
        facts = {t["name"]: {"n_genome_wide_sig": t["n_genome_wide_sig"], "has_beta_se": t["has_beta_se"],
                             "trait_type": t["trait_type"], "ancestry": t["ancestry"], "n": t["n"]} for t in (a, b)}
        same_anc = a["ancestry"] is not None and a["ancestry"] == b["ancestry"]
        sugg = []
        viable = []
        for x, y in ((a, b), (b, a)):
            reasons = []
            if not (x["has_beta_se"] and y["has_beta_se"]):
                reasons.append("beta/SE missing in " + " and ".join(t["name"] for t in (x, y) if not t["has_beta_se"]))
            if x["n_genome_wide_sig"] == 0:
                reasons.append(f"{x['name']} has no variant at p < 5e-8 to use as instruments")
            if reasons:
                sugg.append({"option": f"not advisable: {x['name']} as exposure, {y['name']} as outcome",
                             "why": "; ".join(reasons) + "."})
                continue
            viable.append((x, y))
            why = (f"{x['name']} has {x['n_genome_wide_sig']} variants at p < 5e-8 (instrument candidates before "
                   f"clumping); {y['name']} has {y['n_genome_wide_sig']}.")
            if x["trait_type"] == "binary":
                why += (f" {x['name']} is binary: the estimate is per unit log-odds of liability to it, not the "
                        "effect of having it.")
            sugg.append({"option": f"{x['name']} as exposure, {y['name']} as outcome", "exposure": x["name"],
                         "outcome": y["name"], "why": why})
        if len(viable) == 2:
            sugg.append({"option": "both directions (bidirectional MR), compared", "why": (
                "Two separate runs. An effect in both directions, or a Steiger test pointing the other way, "
                "suggests reverse causation, shared pleiotropy or confounding rather than a one-way effect.")})
        if not same_anc:
            sugg.append({"option": "caution: ancestries differ or are unknown", "why": (
                f"{a['name']} is {a['ancestry'] or 'unknown'}, {b['name']} is {b['ancestry'] or 'unknown'}: variant "
                "effects may not transport across ancestries (mr_ancestry_mismatch, serious).")})
        pairs.append({"traits": [a["name"], b["name"]], "facts": facts, "same_ancestry": same_anc,
                      "sample_overlap": overlap, "suggestions": sugg,
                      "why_the_user_decides": (
                          "Which trait is the exposure is a scientific question about temporality and biology: "
                          "which can plausibly cause the other. Instrument counts say which direction is "
                          "testable, not which is true. Only the user can choose.")})
    return {"pairs": pairs} if pairs else {"pairs": [], "note": "MR needs two traits."}


def _questions(traits, analyses, mr, runs) -> list[dict[str, Any]]:
    qs: list[dict[str, Any]] = []
    for t in traits:
        for m in t["missing"]:
            if m["fact"] == "genome_wide_significant_variants":
                continue
            n = t["name"]
            q = {"ancestry": f"What is the genetic ancestry of the {n} GWAS sample (most of it, if mixed)?",
                 "build": f"Which genome build are the {n} positions on?",
                 "n": f"What is the sample size of the {n} GWAS?",
                 "case_control_counts": f"How many cases and controls does the {n} GWAS have?",
                 "population_prevalence": f"What is the population prevalence of {n} (not the share of cases "
                                          "in the GWAS)?",
                 "beta_and_se": f"{n} has no effect sizes with standard errors. Is there a version of the file "
                                "that has them?",
                 "positions": f"Which columns of the {n} file hold the chromosome and the position?"}[m["fact"]]
            opts = {"ancestry": sorted(ANCESTRIES - {"multi"}), "build": ["GRCh37", "GRCh38"]}.get(m["fact"], [])
            qs.append({"question": q, "options": opts, "why": f"{m['why']} Then: {m['fix']}"})
        if t["trait_type"] == "quantitative":
            qs.append({"question": f"GeNor treats {t['name']} as quantitative (no case/control counts, effects are "
                                   "betas). Is that right?",
                       "options": ["yes, quantitative", "no, it is binary (give case and control counts)"],
                       "why": "A binary trait analysed with a linear model (e.g. BOLT-LMM) looks quantitative; the "
                              "trait type changes h2 scale and MR interpretation."})
    avail = [f"{e['analysis']} ({', '.join(e['traits'])})" + (
        "" if e["available"] else f" - needs genor setup {e['cost']['downloads'][0]['component']}, "
                                  f"{e['cost']['downloads'][0]['download']}")
        for e in analyses if (e["available"] or e["cost"]["downloads"]) and not e["done"]]
    for e in analyses:
        if e["analysis"] == "meta":
            qs.append({"question": f"Are {' and '.join(e['traits'])} the same phenotype from different cohorts, "
                                   "to be meta-analysed?", "options": ["yes, no shared participants", "no"],
                       "why": "The names look alike; GeNor cannot tell whether the files measure the same trait."})
    qs.append({"question": "What do you want to learn from these traits?", "options": list(QUESTION_SETS),
               "why": "Each question has a minimal set of analyses (recommended_sets); run only what answers it."})
    qs.append({"question": "Which analyses should I run? (Some need a download first; its size is shown.)", "options": avail,
               "why": "Blocked analyses (available: false) need the fix in why_not first; downloads and tools "
                      "need the user's agreement."})
    for p in mr["pairs"]:
        opts = [s["option"] for s in p["suggestions"] if not s["option"].startswith(("not advisable", "caution"))]
        if opts:
            qs.append({"question": f"For MR between {' and '.join(p['traits'])}: which is the exposure, which the "
                                   "outcome, and one direction or both?",
                       "options": opts + ["no MR"], "why": p["why_the_user_decides"]})
            if p["sample_overlap"]["stated_by_user"] == "not stated: ask":
                qs.append({"question": f"Do the {' and '.join(p['traits'])} GWAS share participants?",
                           "options": ["none", "partial", "substantial", "unknown"],
                           "why": "Overlap with weak instruments biases MR towards the observational estimate "
                                  "(--overlap). The LDSC cross-trait intercept is evidence."})
    loci = []
    for r in runs:
        if r["command"] == "clump" and r["status"] == "ok":
            f = Path(r["dir"]) / "index_variants.tsv"
            if f.exists():
                top = pd.read_csv(f, sep="\t").nsmallest(10, "p_value")
                name = next(filter(None, r["trait_names"]), "")
                loci += [f"{name}: {v} (chr{c}:{p}, p={pv:.1e})" for v, c, p, pv in
                         zip(top.get("variant_id", top.index), top["chromosome"], top["base_pair_location"],
                             top["p_value"], strict=True)]
    qs.append({"question": "Which loci should I follow up with fine-mapping, colocalisation or gene mapping?",
               "options": loci, "why": "Asked after clumping; the options are the strongest index variants."
               if loci else "Ask this after genor clump run, showing the index variants."})
    sections = {e["analysis"]: e["adds_to_report"] for e in analyses
                if e["available"] or e["done"] or e["cost"]["downloads"]}
    qs.append({"question": "Which sections should the report contain?",
               "options": [f"{k}: {v}" for k, v in sections.items()],
               "why": "The report contains exactly the run directories passed to genor report build. " + EVERY_RUN})
    qs.append({"question": "Include gene-level follow-up (genes, network, pathways, tissues) in the report?",
               "options": ["yes", "no"],
               "why": "Nearest-gene mapping is a hypothesis, not the causal gene; it queries online services."})
    return qs


def _next_steps(traits, analyses, base: Path) -> list[str]:
    order = ("liftover", "ldsc.h2", "ldsc.rg", "clump", "mr", "genes")
    todo = [e for name in order for e in analyses if e["analysis"] == name and not e["done"]
            and (e["available"] or e["cost"]["downloads"] or name == "genes")]
    comps = list(dict.fromkeys(e["cost"]["downloads"][0]["component"] for e in todo if e["cost"]["downloads"]))
    steps = []
    if comps:
        p = bundles.plan(comps)
        steps.append(f"Ask the user, then: genor setup {' '.join(comps)} --yes   ({p['total_download']} download, "
                     f"{p['total_disk']} on disk; drop the components of analyses they do not want)")
    for e in todo:
        if e["analysis"] == "mr":  # the user picks the direction; never pre-filled
            steps.append("genor mr run --exposure <exposure the user chose> --outcome <outcome the user chose> "
                         f"--overlap <the user's answer> --out {base}/mr_<exposure>_<outcome>")
        else:
            steps.append(e["command"])
    steps.append(f"genor report build <the run directories the user chose> --out {base}/report.md")
    return list(dict.fromkeys(steps))
