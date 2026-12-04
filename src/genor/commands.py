# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Command implementations shared by the CLI and the MCP server.

Each analysis function opens a :class:`~genor.runs.Run`, does the work, records
inputs/parameters/warnings/citations, and returns the short result dict that the
CLI prints and MCP tools return.
"""

from __future__ import annotations

import json
import platform
import shutil
import sys
from dataclasses import asdict
from importlib import resources
from pathlib import Path
from typing import Any

import pandas as pd

from genor import RESEARCH_USE_NOTICE, __version__, backends, refdata
from genor.errors import GenorError, NeedsUserDecision
from genor.runs import Run, _jsonable
from genor.sumstats.load import TraitMeta, load, open_trait, save_trait

# ============================================================== environment


def doctor() -> dict[str, Any]:
    bk = backends.status()
    rd = refdata.status()
    from genor.bundles import NOT_YET_METHODS, NOT_YET_USABLE

    blocked: dict[str, list[str]] = {}
    for b in bk:
        if not b["available"]:
            for m in set(b["provides"]) - NOT_YET_METHODS:
                blocked.setdefault(m, []).append(f"backend {b['name']}: {b['how_to_enable']}")
    for r in rd:
        if not r["installed"]:
            for m in set(r["provides"]) - NOT_YET_METHODS:
                blocked.setdefault(m, []).append(f"refdata {r['name']} ({r['size']}): genor refdata fetch {r['name']}")
    for v in blocked.values():  # the 1000 Genomes panels are alternatives, one per ancestry
        if sum("refdata g1000-" in x for x in v) > 1:
            v.append("only the g1000 panel matching the GWAS ancestry is needed")
    ready_now = ["sumstats.load", "sumstats.qc", "meta", "mr (with --clump-mode distance)",
                 "finemap.abf", "coloc.abf", "genes (without tissue expression)", "report", "lookup.*", "example"]
    from genor.config import data_dir, jobs_dir
    return {
        "status": "ok",
        "genor_version": __version__,
        "python": sys.version.split()[0],
        "platform": backends.platform_key(),
        "supported_platform": platform.system() in ("Linux", "Darwin"),
        "data_dir": str(data_dir()),
        "jobs_dir": str(jobs_dir()),
        "backends": [{k: v for k, v in b.items() if k in ("name", "available", "version", "how_to_enable", "mode")}
                     for b in bk],
        "refdata": [{k: v for k, v in r.items() if k in ("name", "installed", "size", "ancestry", "build")}
                    for r in rd],
        "works_without_downloads": ready_now,
        "blocked_until_setup": blocked,
        "not_yet_usable": NOT_YET_USABLE,
        "setup": "genor setup lists installable components with licences, download and disk sizes; "
                 "genor setup <component> ... --yes installs the ones the user chooses.",
        "policy": "Summary statistics only. Users supply their own GWAS files; GeNor never "
                  "downloads GWAS or handles credentials.",
        "notice": RESEARCH_USE_NOTICE,
    }


def sources(name: str | None = None) -> dict[str, Any]:
    import tomllib

    src = tomllib.loads(resources.files("genor.sumstats").joinpath("sources.toml").read_text())
    if name:
        if name not in src:
            raise GenorError(f"Unknown source '{name}'", code="unknown_source", hint=", ".join(src))
        return {"status": "ok", "source": {"key": name, **src[name]}}
    return {"status": "ok", "note": "GeNor does not download GWAS. The user downloads the file "
            "(accepting the provider's terms) and passes a local path.",
            "sources": [{"key": k, "name": v["name"], "url": v["url"], "build": v.get("build"),
                         "access": v["access"]} for k, v in src.items()]}


def example(out: Path) -> dict[str, Any]:
    out.mkdir(parents=True, exist_ok=True)
    pkg = resources.files("genor.data").joinpath("example")
    files = {}
    for name in ("bmi_sim.tsv.gz", "mdd_sim.tsv.gz", "truth.json"):
        with resources.as_file(pkg.joinpath(name)) as p:
            shutil.copy(p, out / name)
            files[name] = str(out / name)
    truth = json.loads((out / "truth.json").read_text())
    return {
        "status": "ok", "files": files,
        "description": ("Simulated GWAS (not real data) on ~98k HapMap3 SNPs, GRCh37, EUR. "
                        "BMI_sim (quantitative, N=300k) and MDD_sim (case-control 60k/140k) with "
                        "a planted causal effect for MR and a genetic correlation for LDSC."),
        "truth": {k: truth[k] for k in ("h2_exposure", "h2_outcome_observed", "rg", "causal_effect",
                                        "n_instruments_planted")},
        "next_steps": [
            f"genor sumstats load {out}/bmi_sim.tsv.gz --trait BMI_sim --ancestry EUR --out {out}/bmi",
            f"genor sumstats load {out}/mdd_sim.tsv.gz --trait MDD_sim --ancestry EUR --population-prevalence 0.15 --out {out}/mdd",
            f"genor ldsc rg {out}/bmi {out}/mdd --out {out}/rg   (needs: genor refdata fetch ldsc-ldscores-eur ldsc-weights-eur)",
            f"genor mr run --exposure {out}/bmi --outcome {out}/mdd --clump-mode distance --overlap none --out {out}/mr",
            f"genor clump run {out}/bmi --mode distance --out {out}/clump",
            f"genor genes run --loci {out}/clump --out {out}/genes   (genes are placeholders: the data are simulated)",
            f"genor report build {out}/bmi {out}/mdd {out}/mr {out}/clump {out}/genes --out {out}/report.md   (open report.html)",
        ],
    }


# ============================================================== sumstats


def sumstats_load(file: Path, trait: str, out: Path, *, build: str | None = None,
                  ancestry: str | None = None, n: float | None = None, n_cases: float | None = None,
                  n_controls: float | None = None, population_prevalence: float | None = None,
                  effect_type: str | None = None, columns: dict[str, str] | None = None,
                  maf: float = 0.01, info: float = 0.8, drop_mhc: bool = False,
                  allow_large_loss: bool = False, plots: bool = True) -> dict[str, Any]:
    from genor.report import plots as P
    from genor.sumstats.qc import run_qc

    params = dict(file=file, trait=trait, build=build, ancestry=ancestry, n=n, n_cases=n_cases,
                  n_controls=n_controls, population_prevalence=population_prevalence,
                  effect_type=effect_type, columns=columns, maf=maf, info=info, drop_mhc=drop_mhc,
                  allow_large_loss=allow_large_loss)
    with Run("sumstats.load", out, params) as run:
        run.add_input(file, "sumstats")
        run.cite("gwas-ssf")
        df, meta, _ = load(Path(file), trait, run.dir, build=build, ancestry=ancestry, n=n,
                           n_cases=n_cases, n_controls=n_controls,
                           population_prevalence=population_prevalence, effect_type=effect_type,
                           columns=columns, w=run.warnings)
        meta.source_sha256 = run.inputs[0].get("sha256")
        # load() drops no rows, so n_input in the QC report is the file's row count.
        clean, report, _ = run_qc(df, meta.build, maf=maf, info=info, drop_mhc=drop_mhc,
                                  allow_large_loss=allow_large_loss, w=run.warnings)
        meta.qc = report
        if report.get("large_loss"):
            run.ask(f"QC removed most variants ({report['n_input'] - report['n_output']} of "
                    f"{report['n_input']}). Is that expected for this file?", ["yes, continue", "no, re-map columns"],
                    "See the qc_large_loss warning for the reasons; a mis-detected column or wrong "
                    "build is the usual cause.")
        save_trait(clean, meta, run.dir)
        run.output("sumstats", run.dir / "sumstats.parquet")
        run.output("trait_meta", run.dir / "sumstats.json")
        if plots and len(clean):
            if "chromosome" in clean:
                run.output("manhattan", P.manhattan(clean, run.path("manhattan.png"), trait))
            run.output("qq", P.qq(clean["p_value"], run.path("qq.png"), trait, report["lambda_gc"]))
        run.meta = {"trait": asdict(meta)}
        run.summary = {"trait": trait, "n_variants": report["n_output"], "build": meta.build,
                       "build_inferred": meta.build_inferred, "ancestry": meta.ancestry,
                       "n": meta.n, "n_cases": meta.n_cases, "n_controls": meta.n_controls,
                       "trait_type": meta.trait_type, "lambda_gc": report["lambda_gc"],
                       "mean_chi2": report["mean_chi2"], "n_genome_wide_sig": report["n_genome_wide_sig"],
                       "columns_detected": meta.columns, "qc": report}
        if meta.build is None:
            run.ask("Which genome build is this file on (GRCh37 or GRCh38)?", ["GRCh37", "GRCh38"],
                    "Build could not be inferred; LD-based methods need it.")
        if meta.ancestry is None:
            run.ask("What is the genetic ancestry of this GWAS sample?", ["EUR", "EAS", "AFR", "AMR", "SAS"],
                    "Needed to choose an LD reference panel.")
        if meta.n is None:
            run.ask("What is the sample size (or case/control counts)?", [], "LDSC and MR diagnostics need N.")
        run.next_steps = [f"genor ldsc h2 {run.dir}", f"genor clump run {run.dir}"]
    return run.result()


def sumstats_liftover(trait_dir: Path, to: str, out: Path) -> dict[str, Any]:
    from genor.guards import norm_build
    from genor.sumstats.liftover import lift, load_chain

    target = norm_build(to)
    with Run("sumstats.liftover", out, {"trait_dir": trait_dir, "to": target}) as run:
        df, meta = open_trait(trait_dir)
        run.add_input(Path(trait_dir) / "sumstats.parquet", "sumstats")
        if meta.build is None:
            raise NeedsUserDecision("Source build unknown.", "Which build is the source on?",
                                    ["GRCh37", "GRCh38"])
        if meta.build == target:
            raise GenorError(f"Already on {target}.", code="nothing_to_do")
        name = "chain-hg19-to-hg38" if target == "GRCh38" else "chain-hg38-to-hg19"
        chain = load_chain(refdata.file_in(name))
        run.add_refdata(name, **refdata.info_for_manifest(name))
        run.cite("liftover")
        c, p = lift(chain, df["chromosome"].astype(str), df["base_pair_location"])
        ok = p.notna()
        df = df[ok.to_numpy()].copy()
        df["chromosome"] = c[ok].to_numpy()
        df["base_pair_location"] = p[ok].astype(int).to_numpy()
        meta.build = target
        meta.build_inferred = False
        save_trait(df, meta, run.dir)
        run.output("sumstats", run.dir / "sumstats.parquet")
        run.summary = {"from": "GRCh37" if target == "GRCh38" else "GRCh38", "to": target,
                       "n_mapped": int(ok.sum()), "n_unmapped": int((~ok).sum())}
        if (~ok).mean() > 0.05:
            run.warn("liftover_many_unmapped", f"{(~ok).mean():.1%} of variants did not map.", "warning")
    return run.result()


# ============================================================== meta-analysis


def meta_run(traits: list[Path], out: Path, scheme: str = "ivw", trait_name: str = "meta") -> dict[str, Any]:
    from genor.methods.meta import meta_analyse

    with Run("meta", out, {"traits": traits, "scheme": scheme}) as run:
        tabs, metas = [], []
        for t in traits:
            d, m = open_trait(t)
            run.add_input(Path(t) / "sumstats.parquet", "sumstats", trait=m.trait)
            tabs.append(d)
            metas.append(m)
        res, summary = meta_analyse(tabs, metas, scheme, run.warnings)
        run.cite("metal", "higgins-i2", "dersimonian-laird")
        nm = TraitMeta(trait=trait_name, build=metas[0].build,
                       ancestry=metas[0].ancestry if len({m.ancestry for m in metas}) == 1 else "multi",
                       n=float(res["n"].max()) if res["n"].notna().any() else None,
                       trait_type="binary" if all(m.trait_type == "binary" for m in metas) else "quantitative",
                       source="genor meta: " + ", ".join(m.trait for m in metas))
        keep = [c for c in ("variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele",
                            "beta", "standard_error", "p_value", "z", "n", "effect_allele_frequency") if c in res]
        save_trait(res[keep], nm, run.dir)
        res.to_csv(run.path("meta_results.tsv.gz"), sep="\t", index=False)
        run.output("sumstats", run.dir / "sumstats.parquet")
        run.output("table", run.path("meta_results.tsv.gz"))
        if scheme == "samplesize":
            run.warn("meta_no_beta", "The sample-size scheme gives Z and P only (no beta/SE): the "
                     "result can be clumped or used for LDSC, but not as MR or coloc input.", "warning")
        if any(m.trait_type == "binary" for m in metas):
            run.warn("meta_binary_counts", "Case/control counts are not carried into the meta-analysed "
                     "trait; give --n-cases/--n-controls when reusing it for liability-scale h2.", "info")
        run.summary = summary
        run.next_steps = [f"genor clump run {run.dir}"]
    return run.result()


# ============================================================== LDSC


def _ld_inputs(run: Run, ref: str | None, w: str | None, ancestry: str | None):
    from genor.methods.ldsc import PANUKB, load_reference, refs_for

    if ref is None or w is None:  # pick by the trait's recorded ancestry; never guessed
        dr, dw = refs_for(ancestry)
        ref, w = ref or dr, w or dw
    ld = load_reference(ref, w, ancestry)
    for name in dict.fromkeys((ref, w)):
        run.add_refdata(name, **refdata.info_for_manifest(name))
        if refdata.entry(name).get("panels") and ancestry in PANUKB:
            run.warn("ldscores_proxy_population", f"No {ancestry} LD scores exist in GeNor; the Pan-UKB "
                     f"{PANUKB[ancestry]} UK Biobank LD scores stand in for them. Estimates are approximate "
                     "where the GWAS population's LD differs.", "serious", population=PANUKB[ancestry])
    run.cite("ldsc", *dict.fromkeys(refdata.entry(n)["citation"] for n in (ref, w)))
    return ld


def ldsc_h2(trait: Path, out: Path, *, ref: str | None = None, w: str | None = None,
            pop_prev: float | None = None, intercept: float | None = None) -> dict[str, Any]:
    from genor.methods import ldsc

    with Run("ldsc.h2", out, {"trait": trait, "ref": ref, "w": w, "pop_prev": pop_prev,
                              "intercept": intercept}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        ld = _ld_inputs(run, ref, w, meta.ancestry)
        res = ldsc.h2(df, meta, ld, run.warnings, pop_prev=pop_prev, intercept=intercept)
        run.summary = {"trait": meta.trait, **res}
        _liability(run, meta, res)
        (run.path("h2.json")).write_text(json.dumps(_jsonable(res), indent=2))
        run.output("h2", run.path("h2.json"))
    return run.result()


def _liability(run: Run, meta: TraitMeta, res: dict[str, Any]) -> None:
    if res.get("h2_liability") is not None:
        run.cite("liability-scale")
    if meta.trait_type == "binary" and res.get("h2_liability") is None:
        if meta.sample_prevalence is None:
            run.ask(f"How many cases and controls does the {meta.trait} GWAS have?", [],
                    "Sample prevalence is needed for liability-scale h2; reload the trait "
                    "with --n-cases/--n-controls.")
        else:
            run.ask(f"What is the population prevalence of {meta.trait}?", [],
                    "Needed to convert h2 to the liability scale (--pop-prev).")


def _sldsc_inputs(run: Run, *names: str) -> None:
    for name in (*names, "ldsc-weights-eur"):
        refdata.require(name)  # before the slow reads: a missing download stops here
        run.add_refdata(name, **refdata.info_for_manifest(name))
    run.cite("ldsc", "s-ldsc", "ldsc-ref-zenodo")


def ldsc_partitioned(trait: Path, out: Path, *, pop_prev: float | None = None) -> dict[str, Any]:
    from genor.methods import ldsc

    with Run("ldsc.partitioned", out, {"trait": trait, "pop_prev": pop_prev}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        ldsc.require_eur(meta.ancestry, "Partitioned h2 (S-LDSC, baselineLD v2.2)")
        _sldsc_inputs(run, ldsc.BASELINE_LD, ldsc.FRQ)
        run.cite("baselineld")
        ld = ldsc.load_annotated(ldsc.BASELINE_LD)
        ov, m_tot = ldsc.overlap_matrix(refdata.ldscore_prefix(ldsc.BASELINE_LD), refdata.ldscore_prefix(ldsc.FRQ))
        tab, res = ldsc.partitioned(df, meta, ld, ov, m_tot, run.warnings, pop_prev=pop_prev)
        tab.to_csv(run.path("partitioned.tsv"), sep="\t", index=False)
        run.output("table", run.path("partitioned.tsv"))
        top = tab.drop(index=0).nsmallest(10, "Enrichment_p")  # row 0 is `base` (all SNPs)
        run.summary = {"trait": meta.trait, "model": "baselineLD v2.2", "n_categories": len(tab), **res,
                       "top": _jsonable(top.to_dict(orient="records"))}
        _liability(run, meta, res)
        run.path("partitioned.json").write_text(json.dumps(_jsonable(run.summary), indent=2))
        run.output("summary", run.path("partitioned.json"))
    return run.result()


def ldsc_cts(trait: Path, out: Path, *, cts_ref: Path) -> dict[str, Any]:
    from genor.methods import ldsc

    with Run("ldsc.cts", out, {"trait": trait, "cts_ref": cts_ref}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        if not Path(cts_ref).is_file():
            raise GenorError(f"No .ldcts file at {cts_ref}", code="cts_ref_missing",
                             hint="Pass the .ldcts file of a cell-type LD score set (genor sumstats sources ldsc-seg says where "
                                  "to get them).")
        run.add_input(Path(cts_ref), "ldcts")
        ldsc.require_eur(meta.ancestry, "Cell-type enrichment (LDSC-SEG, baseline v1.2)")
        _sldsc_inputs(run, ldsc.BASELINE)
        run.cite("ldsc-seg")
        tab = ldsc.cts(df, meta, ldsc.load_annotated(ldsc.BASELINE), Path(cts_ref), run.warnings)
        tab.to_csv(run.path("cell_types.tsv"), sep="\t", index=False)
        run.output("table", run.path("cell_types.tsv"))
        run.summary = {"trait": meta.trait, "n_tested": len(tab),
                       "bonferroni_p": 0.05 / len(tab), "top": _jsonable(tab.head(10).to_dict(orient="records"))}
    return run.result()


def ldsc_rg(trait1: Path, trait2: Path, out: Path, *, ref: str | None = None,
            w: str | None = None, pop_prev1: float | None = None,
            pop_prev2: float | None = None) -> dict[str, Any]:
    from genor.methods import ldsc

    with Run("ldsc.rg", out, {"trait1": trait1, "trait2": trait2, "ref": ref, "w": w}) as run:
        d1, m1 = open_trait(trait1)
        d2, m2 = open_trait(trait2)
        run.add_input(Path(trait1) / "sumstats.parquet", "sumstats", trait=m1.trait)
        run.add_input(Path(trait2) / "sumstats.parquet", "sumstats", trait=m2.trait)
        ld = _ld_inputs(run, ref, w, m1.ancestry)
        run.cite("ldsc-rg")
        res = ldsc.rg(d1, m1, d2, m2, ld, run.warnings, pop_prev=(pop_prev1, pop_prev2))
        (run.path("rg.json")).write_text(json.dumps(_jsonable(res), indent=2))
        run.output("rg", run.path("rg.json"))
        run.summary = res
    return run.result()


# ============================================================== clumping


def _record_plink(run: Run) -> None:
    p = backends.find("plink2")
    if p:
        run.add_backend("plink2", path=p, version=backends._version("plink2", p))
    run.cite("plink2", "1000g")


def clump_run(trait: Path, out: Path, *, mode: str = "plink", preset: str = "loci",
              p1: float | None = None, r2: float | None = None, kb: int | None = None,
              panel: str | None = None) -> dict[str, Any]:
    from genor.methods.clump import clump

    with Run("clump", out, {"trait": trait, "mode": mode, "preset": preset, "p1": p1, "r2": r2,
                            "kb": kb, "panel": panel}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        res, info = clump(df, meta, run.path("work"), mode=mode, preset=preset, p1=p1, r2=r2, kb=kb,
                          panel=panel, w=run.warnings)
        if mode == "plink":
            _record_plink(run)
            run.add_refdata(info["panel"], **refdata.info_for_manifest(info["panel"]))
            run.cite(refdata.entry(info["panel"])["citation"])
        res.to_csv(run.path("index_variants.tsv"), sep="\t", index=False)
        run.output("index_variants", run.path("index_variants.tsv"))
        top = res.nsmallest(15, "p_value")
        run.summary = {**info, "top": [
            {"variant_id": r.get("variant_id"), "chr": r.get("chromosome"), "pos": r.get("base_pair_location"),
             "p": r["p_value"]} for _, r in top.iterrows()]}
        run.next_steps = ["genor finemap abf <trait> --lead <variant>",
                          f"genor lookup genes --region chr:start-end --build {meta.build or 'GRCh37'}"]
    return run.result()


# ============================================================== COJO, mtCOJO


def _record_gcta(run: Run, info: dict[str, Any]) -> None:
    p = backends.find("gcta")
    run.add_backend("gcta", path=p, version=backends._version("gcta", p))
    run.add_refdata(info["panel"], **refdata.info_for_manifest(info["panel"]))
    run.cite(refdata.entry(info["panel"])["citation"])


def cojo_run(trait: Path, out: Path, *, p: float = 5e-8, window_kb: int = 10_000, collinear: float = 0.9,
             panel: str | None = None, region: str | None = None) -> dict[str, Any]:
    from genor.methods.cojo import run_cojo

    with Run("cojo", out, {"trait": trait, "p": p, "window_kb": window_kb, "collinear": collinear,
                           "panel": panel, "region": region}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        res, info = run_cojo(df, meta, run.path("work"), run.warnings, p=p, wind_kb=window_kb,
                             collinear=collinear, panel=panel, region=region)
        _record_gcta(run, info)
        run.cite("gcta-cojo")
        res.to_csv(run.path("independent_signals.tsv"), sep="\t", index=False)
        run.output("independent_signals", run.path("independent_signals.tsv"))
        run.summary = {"trait": meta.trait, "trait_type": meta.trait_type, **info,
                       "signals": [{k: r[k] for k in ("variant_id", "chromosome", "base_pair_location", "p_value",
                                                      "bJ", "pJ")} for _, r in res.head(15).iterrows()]}
        if meta.trait_type == "binary":
            run.warn("cojo_binary_trait", f"{meta.trait} is binary: GCTA is given log odds ratios and N as stored "
                     "and treats them like a quantitative trait; joint effects (bJ) are on the log-odds scale.", "info")
        run.next_steps = ["genor finemap susie <trait> --region chr:start-end   (credible sets per signal)"]
    return run.result()


def mtcojo_run(target: Path, covariate: list[Path], out: Path, *, gwas_thresh: float = 5e-8,
               clump_r2: float = 0.05, panel: str | None = None) -> dict[str, Any]:
    from genor.methods.cojo import run_mtcojo

    if not covariate:
        raise GenorError("Give at least one --covariate trait.", code="bad_param")
    with Run("mtcojo", out, {"target": target, "covariate": covariate, "gwas_thresh": gwas_thresh,
                             "clump_r2": clump_r2, "panel": panel}) as run:
        t = open_trait(target)
        cv = [open_trait(c) for c in covariate]
        run.add_input(Path(target) / "sumstats.parquet", "target", trait=t[1].trait)
        for c, (_, m) in zip(covariate, cv, strict=True):
            run.add_input(Path(c) / "sumstats.parquet", "covariate", trait=m.trait)
        res, info = run_mtcojo(t, cv, run.path("work"), run.warnings, gwas_thresh=gwas_thresh, clump_r2=clump_r2,
                               panel=panel)
        _record_gcta(run, info)
        for r in (info["ld_scores"], info["ld_weights"]):
            run.add_refdata(r, **refdata.info_for_manifest(r))
            run.cite(refdata.entry(r)["citation"])
        run.cite("mtcojo")
        res.to_csv(run.path("mtcojo.tsv.gz"), sep="\t", index=False)
        run.output("mtcojo", run.path("mtcojo.tsv.gz"))
        m = t[1]
        run.summary = {"target": m.trait, "covariates": [x.trait for _, x in cv], **info}
        name = f"{m.trait}_adj_{'_'.join(x.trait for _, x in cv)}"
        run.next_steps = [f"genor sumstats load {run.path('mtcojo.tsv.gz')} --trait {name} --out <dir> "
                          f"--build {m.build} --ancestry {m.ancestry} --col beta=bC --col standard_error=bC_se "
                          "--col p_value=bC_pval   (the adjusted effects as a new trait; N and the other columns "
                          "are read from the file)"]
    return run.result()


# ============================================================== Genomic SEM


def _record_r(run: Run) -> None:
    p = backends.require("r")
    run.add_backend("r", path=p, version=backends._version("r", p),
                    genomicsem_commit=backends.entry("r")["genomicsem_commit"])
    run.cite("genomic-sem")


def gsem_ldsc(traits: list[Path], out: Path) -> dict[str, Any]:
    from genor.guards import check_ancestry, check_build
    from genor.methods import gsem
    from genor.methods.cojo import mtcojo_refs

    if len(traits) < 2:
        raise GenorError("Give at least two traits (Genomic SEM models need three or more).", code="bad_param")
    with Run("gsem.ldsc", out, {"traits": traits}) as run:
        loaded = [open_trait(t) for t in traits]
        for t, (_, m) in zip(traits, loaded, strict=True):
            run.add_input(Path(t) / "sumstats.parquet", "sumstats", trait=m.trait)
        names = gsem.check_names([m for _, m in loaded])
        m0 = loaded[0][1]
        ref, wref = mtcojo_refs(m0.ancestry, "Genomic SEM")
        for _, m in loaded[1:]:
            check_ancestry(m.ancestry, m0.ancestry, f"the first trait {m0.trait}")
            if m.build != m0.build:
                check_build(m.build, m0.build, f"the first trait {m0.trait}")
        _record_r(run)
        ld = _ld_inputs(run, ref, wref, m0.ancestry)
        work = run.path("work")
        job = gsem.write_inputs(loaded, ld, ref, wref, work, run.warnings)
        gsem.run_r("gsem_ldsc", job, work, "ldsc")
        res = gsem.read_ldsc(work, names, job, run.warnings)
        (work / "ldsc.rds").replace(run.path("ldsc.rds"))
        run.output("covstruc", run.path("ldsc.rds"))
        for key in ("S", "V", "I"):
            res[key].to_csv(run.output(key, run.path(f"{key}.tsv")), sep="\t", index_label="")
        for key in ("h2", "rg"):
            res[key].to_csv(run.output(key, run.path(f"{key}.tsv")), sep="\t", index=False)
        if (res["h2"]["scale"] == "liability").any():
            run.cite("liability-scale")
        run.summary = {"traits": names, "ancestry": m0.ancestry, "ld_scores": ref, "ld_weights": wref,
                       "n_traits": len(names), "min_eigenvalue_S": res["min_eigenvalue_S"],
                       "h2": _jsonable(res["h2"].to_dict(orient="records")),
                       "rg": _jsonable(res["rg"].to_dict(orient="records"))}
        run.path("gsem_ldsc.json").write_text(json.dumps(_jsonable(run.summary), indent=2))
        run.output("summary", run.path("gsem_ldsc.json"))
        run.next_steps = [f"genor gsem model {run.dir} --common-factor",
                          f"genor gsem model {run.dir} --model <lavaan syntax file using {', '.join(names)}>"]
    return run.result()


def gsem_model(ldsc_run: Path, out: Path, *, common_factor: bool = False, model: Path | None = None,
               estimation: str = "DWLS") -> dict[str, Any]:
    from genor.methods import gsem
    from genor.runs import read_manifest

    if common_factor == (model is not None):
        raise GenorError("Give either --common-factor or --model FILE.", code="bad_param")
    if estimation not in ("DWLS", "ML"):
        raise GenorError(f"--estimation must be DWLS or ML, not {estimation}.", code="bad_param")
    with Run("gsem.model", out, {"ldsc_run": ldsc_run, "common_factor": common_factor, "model": model,
                                 "estimation": estimation}) as run:
        rds = Path(ldsc_run) / "ldsc.rds"
        if not rds.exists() or read_manifest(ldsc_run).get("command") != "gsem.ldsc":
            raise GenorError(f"{ldsc_run} is not a finished genor gsem ldsc run.", code="gsem_not_ldsc_run",
                             hint="Run genor gsem ldsc TRAIT TRAIT TRAIT ... first and pass its run directory.")
        names = json.loads((Path(ldsc_run) / "result.json").read_text())["summary"]["traits"]
        run.add_input(rds, "gsem_ldsc")
        text = Path(model).read_text() if model else f"F1 =~ {' + '.join(names)}"
        if model:
            run.add_input(model, "model")
            gsem.check_model(text, names)
        elif len(names) < 3:
            raise GenorError(f"A common factor of {len(names)} traits is not identified.",
                             code="gsem_model_not_identified", hint=gsem.R_ERRORS["only 2 variables"][1])
        _record_r(run)
        run.cite("lavaan")
        work = run.path("work")
        work.mkdir(parents=True, exist_ok=True)
        gsem.run_r("gsem_model", {"ldsc": str(rds.resolve()), "common_factor": common_factor,
                                  "estimation": estimation, "model": text}, work, "model")
        par, fit = gsem.read_model(work, run.warnings)
        par.to_csv(run.output("parameters", run.path("parameters.tsv")), sep="\t", index=False)
        pd.DataFrame([fit]).to_csv(run.output("fit_table", run.path("fit.tsv")), sep="\t", index=False)
        run.path("fit.json").write_text(json.dumps(_jsonable(fit), indent=2))
        run.output("fit", run.path("fit.json"))
        run.path("model.lavaan").write_text(text + "\n")
        run.output("model", run.path("model.lavaan"))
        load = par[par["op"] == "=~"]
        run.summary = {"model": "common factor" if common_factor else "user model", "model_text": text,
                       "estimation": estimation, "traits": names, "fit": fit,
                       "identification": "factor variance fixed to 1 (commonfactor)" if common_factor else
                       "GenomicSEM usermodel default (std.lv = FALSE: first loading of each factor fixed to 1 "
                       "unless the model says otherwise)",
                       "loadings": _jsonable(load[[c for c in ("lhs", "rhs", "est", "se", "std_est", "std_se", "p")
                                                   if c in load]].to_dict(orient="records"))}
    return run.result()


# ============================================================== MR


def mr_run(exposure: Path, outcome: Path, out: Path, *, p_threshold: float = 5e-8,
           clump_mode: str = "plink", panel: str | None = None, clump_r2: float = 0.001,
           clump_kb: int = 10_000, instruments: Path | None = None, exclude_mhc: bool = False,
           overlap: str | None = None, nboot: int = 1000, seed: int = 1) -> dict[str, Any]:
    from genor.methods import mr
    from genor.methods.clump import clump
    from genor.report import plots as P
    from genor.report import strobe_mr
    from genor.sumstats.harmonise import harmonise
    from genor.sumstats.qc import mhc_mask

    params = dict(exposure=exposure, outcome=outcome, p_threshold=p_threshold, clump_mode=clump_mode,
                  panel=panel, clump_r2=clump_r2, clump_kb=clump_kb, instruments=instruments,
                  exclude_mhc=exclude_mhc, overlap=overlap, nboot=nboot, seed=seed)
    with Run("mr", out, params) as run:
        ex, mx = open_trait(exposure)
        oc, mo = open_trait(outcome)
        for side, d, m in (("exposure", ex, mx), ("outcome", oc, mo)):
            if not {"beta", "standard_error"} <= set(d.columns):
                raise GenorError(f"The {side} trait {m.trait} has no beta/standard_error columns.",
                                 code="mr_needs_beta_se",
                                 hint="MR needs per-variant effects with standard errors. Reload the GWAS "
                                      "from a file that has them (a Z/P-only or sample-size meta-analysed "
                                      "trait cannot be used).")
        run.add_input(Path(exposure) / "sumstats.parquet", "exposure", trait=mx.trait)
        run.add_input(Path(outcome) / "sumstats.parquet", "outcome", trait=mo.trait)
        run.cite("mr-ivw", "mr-egger", "mr-median", "mr-mode", "mr-steiger", "twosamplemr", "strobe-mr")
        if mx.ancestry and mo.ancestry and mx.ancestry != mo.ancestry:
            run.warn("mr_ancestry_mismatch", f"Exposure is {mx.ancestry}, outcome {mo.ancestry}: "
                     "variant effects may not transport across ancestries.", "serious")
        summary: dict[str, Any] = {"exposure": mx.trait, "outcome": mo.trait}
        if instruments:
            ids = set(pd.read_csv(instruments, sep=None, engine="python").iloc[:, 0].astype(str))
            cand = ex[ex["variant_id"].astype(str).isin(ids)]
            summary["n_candidates"] = len(cand)
            inst = cand
            summary["clump"] = {"mode": "user-supplied instruments"}
        else:
            cand = ex[ex["p_value"] < p_threshold]
            summary["n_candidates"] = len(cand)
            if len(cand) == 0:
                raise GenorError(f"No exposure variants with p < {p_threshold}.", code="mr_no_instruments",
                                 hint="A relaxed threshold (e.g. 5e-6) weakens instruments; ask the user.")
            inst, cinfo = clump(ex, mx, run.path("clump"), mode=clump_mode, preset="mr", p1=p_threshold,
                                r2=clump_r2, kb=clump_kb, panel=panel, w=run.warnings)
            summary["clump"] = cinfo
            if clump_mode == "plink":
                _record_plink(run)
                run.add_refdata(cinfo["panel"], **refdata.info_for_manifest(cinfo["panel"]))
                run.cite(refdata.entry(cinfo["panel"])["citation"])
        if exclude_mhc:
            mm = mhc_mask(inst, mx.build)
            inst = inst[~mm]
            summary["n_mhc_excluded"] = int(mm.sum())
        summary["n_instruments_clumped"] = len(inst)
        h, hrep = harmonise(inst, oc, suffixes=("_exp", "_out"), w=run.warnings)
        summary["harmonisation"] = hrep
        summary["n_missing_in_outcome"] = int(len(inst) - hrep["n_shared"])
        if summary["n_missing_in_outcome"]:
            run.warn("instruments_missing_in_outcome", f"{summary['n_missing_in_outcome']} instruments "
                     "are absent from the outcome GWAS (GeNor does not substitute LD proxies).", "warning")
        tab = pd.DataFrame({
            "SNP": h["variant_id_exp"] if "variant_id_exp" in h else h["variant_id"],
            "effect_allele": h["effect_allele"], "other_allele": h["other_allele"],
            "beta_exp": h["beta_exp"], "se_exp": h["standard_error_exp"], "p_exp": h["p_value_exp"],
            "beta_out": h["beta_out"], "se_out": h["standard_error_out"], "p_out": h["p_value_out"],
            "n_exp": h["n_exp"] if "n_exp" in h else mx.n,
            "n_out": h["n_out"] if "n_out" in h else mo.n,
        }).reset_index(drop=True)
        tab.to_csv(run.path("harmonised.tsv"), sep="\t", index=False)
        run.output("harmonised", run.path("harmonised.tsv"))
        if len(tab) < 3:
            run.warn("mr_few_instruments", f"Only {len(tab)} instruments: sensitivity estimators "
                     "(Egger, median, mode) need >= 3.", "serious")
        res = mr.run_all(tab, nboot=nboot, seed=seed)
        results = res.pop("results")
        single, loo = res.pop("single"), res.pop("loo")
        results.to_csv(run.path("mr_results.tsv"), sep="\t", index=False)
        single.to_csv(run.path("single_snp.tsv"), sep="\t", index=False)
        run.output("results", run.path("mr_results.tsv"))
        run.output("single_snp", run.path("single_snp.tsv"))
        if len(loo):
            loo.to_csv(run.path("leave_one_out.tsv"), sep="\t", index=False)
            run.output("leave_one_out", run.path("leave_one_out.tsv"))
        summary.update(res)
        recs = results.to_dict("records")
        summary["estimates"] = [{k: r.get(k) for k in ("method", "nsnp", "b", "se", "pval")} for r in recs]
        main = next((r for r in recs if r["method"] in ("IVW", "Wald ratio")), None)
        if main and mo.trait_type == "binary":
            import math
            summary["main_or"] = math.exp(main["b"])
            summary["main_or_95ci"] = [math.exp(main["b"] - 1.96 * main["se"]),
                                       math.exp(main["b"] + 1.96 * main["se"])]
        # diagnostics -> warnings
        F = res.get("F", {})
        if F and F.get("n_weak_F_lt_10"):
            run.warn("weak_instruments", f"{F['n_weak_F_lt_10']} instruments have F < 10.", "warning")
        if res.get("heterogeneity_ivw", {}).get("Q_pval", 1) < 0.05:
            run.warn("mr_heterogeneity", "Cochran's Q p < 0.05: heterogeneous ratio estimates "
                     "(possible pleiotropy). Rely on random-effects IVW and robust methods.", "warning")
        if res.get("pleiotropy_egger", {}).get("pval", 1) < 0.05:
            run.warn("mr_directional_pleiotropy", "MR-Egger intercept p < 0.05: directional "
                     "pleiotropy; IVW may be biased.", "serious")
        if res.get("I2_GX") is not None and res["I2_GX"] < 0.9:
            run.warn("egger_low_i2gx", f"I2_GX = {res['I2_GX']:.2f} < 0.9: MR-Egger is diluted "
                     "towards the null (NOME violation).", "info")
        st = res.get("steiger")
        if st and (mx.trait_type == "binary" or mo.trait_type == "binary"):
            run.warn("steiger_binary_approx", "Steiger r2 uses b/SE/N for binary traits too; "
                     "TwoSampleMR's liability-scale r2 (needs prevalence) can differ. Treat the "
                     "direction test as approximate.", "info")
        if st and not st["correct_causal_direction"]:
            run.warn("steiger_reverse", "Instruments explain more variance in the outcome than the "
                     "exposure: possible reverse causation or weak instruments.", "serious")
        if recs and len(recs) > 2:
            signs = {(r["b"] > 0) for r in recs if r["method"] in ("IVW", "MR-Egger", "Weighted median", "Weighted mode")}
            summary["direction_consistent_across_methods"] = len(signs) == 1
        if mx.trait_type == "binary":
            run.warn("binary_exposure", "Binary exposure: the estimate is per unit log-odds of "
                     "liability to the exposure, not the effect of having it.", "info")
        # decisions for the human
        if overlap is None:
            run.ask("Do the exposure and outcome GWAS share participants (sample overlap)?",
                    ["none", "partial", "substantial", "unknown"],
                    "Overlap biases two-sample MR towards the observational estimate when "
                    "instruments are weak. The cross-trait LDSC intercept is evidence.")
        summary["sample_overlap"] = overlap or "not stated"
        # figures
        if len(tab) >= 2:
            run.output("scatter", P.mr_scatter(tab, results, run.path("scatter.png"), mx.trait, mo.trait))
            run.output("forest", P.forest(single["SNP"].tolist(), single["b"].to_numpy(),
                                          single["se"].to_numpy(), run.path("forest.png"),
                                          f"Wald ratio ({mo.trait} per {mx.trait})"))
            iv = next(r for r in recs if r["method"] == "IVW")
            run.output("funnel", P.funnel(single["b"].to_numpy(), single["se"].to_numpy(), iv["b"],
                                          run.path("funnel.png")))
        if len(loo):
            run.output("leave_one_out_plot", P.forest(loo["SNP_left_out"].tolist(), loo["b"].to_numpy(),
                                                      loo["se"].to_numpy(), run.path("leave_one_out.png"),
                                                      "IVW leaving out SNP"))
        run.meta = {"exposure": asdict(mx), "outcome": asdict(mo)}
        for side in ("exposure", "outcome"):
            run.meta[side].pop("qc", None)
            run.meta[side].pop("columns", None)
        run.summary = summary
        # STROBE-MR after the summary exists
        items = strobe_mr.build(run.manifest(), recs)
        run.path("strobe_mr.md").write_text(strobe_mr.to_markdown(items))
        run.path("strobe_mr.json").write_text(json.dumps(_jsonable(items), indent=2))
        run.output("strobe_mr", run.path("strobe_mr.md"))
        summary["strobe_mr"] = {s: sum(1 for i in items if i["status"] == s) for s in ("filled", "partial", "human")}
        run.next_steps = [f"genor report build {run.dir} --out {run.dir}/report.md"]
    return run.result()


# ============================================================== pleioFDR


def pleio_run(trait1: Path, trait2: Path, out: Path, *, stattype: str = "condfdr",
              fdr: float | None = None, randprune_n: int = 500, exclude_mhc: bool = True,
              seed: int = 1, prepare_only: bool = False, ref_mat: Path | None = None,
              template: Path | None = None) -> dict[str, Any]:
    from genor.methods import pleio

    with Run(f"pleio.{stattype}", out, {"trait1": trait1, "trait2": trait2, "stattype": stattype,
                                        "fdr": fdr, "randprune_n": randprune_n, "seed": seed}) as run:
        d1, m1 = open_trait(trait1)
        d2, m2 = open_trait(trait2)
        run.add_input(Path(trait1) / "sumstats.parquet", "primary", trait=m1.trait)
        run.add_input(Path(trait2) / "sumstats.parquet", "conditional", trait=m2.trait)
        for name, override in (("pleiofdr-template", template), ("pleiofdr-ref-eur", ref_mat)):
            if override:
                run.add_input(override, name)
            else:
                run.add_refdata(name, **refdata.info_for_manifest(name))
        p = backends.find("pleiofdr")
        if p:
            run.add_backend("pleiofdr", path=p, version=backends._version("pleiofdr", p))
        run.cite("pleiofdr", "conjfdr")
        run.summary = pleio.run(d1, m1, d2, m2, run.path("pleiofdr"), run.warnings, stattype=stattype,
                                fdrthresh=fdr, randprune_n=randprune_n, exclude_mhc=exclude_mhc,
                                seed=seed, prepare_only=prepare_only, ref_mat=ref_mat, template=template)
        run.output("pleiofdr_dir", run.path("pleiofdr"))
    return run.result()


# ============================================================== locus level


def _region_from(df: pd.DataFrame, region: str | None, lead: str | None, window_kb: int) -> str:
    if region:
        return region
    if lead:
        if "variant_id" not in df:
            raise GenorError("This trait has no variant_id column to find the lead variant in.",
                             code="bad_param", hint="Give --region chr:start-end instead of --lead.")
        r = df[df["variant_id"].astype(str) == lead]
        if r.empty:
            raise GenorError(f"Lead variant {lead} not in the trait", code="not_found")
        c, pos = r["chromosome"].iloc[0], int(r["base_pair_location"].iloc[0])
        return f"{c}:{max(1, pos - window_kb * 1000)}-{pos + window_kb * 1000}"
    raise GenorError("Give --region chr:start-end or --lead <variant>.", code="bad_param")


def finemap_abf(trait: Path, out: Path, *, region: str | None = None, lead: str | None = None,
                window_kb: int = 500, p1: float = 1e-4, level: float = 0.95) -> dict[str, Any]:
    from genor.methods.coloc import finemap_abf as fm
    from genor.methods.coloc import subset_region

    with Run("finemap.abf", out, {"trait": trait, "region": region, "lead": lead,
                                  "window_kb": window_kb, "p1": p1, "level": level}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        reg = _region_from(df, region, lead, window_kb)
        sub = subset_region(df, reg)
        res, summary = fm(sub, meta, run.warnings, p1=p1, level=level)
        res.to_csv(run.path("finemap.tsv"), sep="\t", index=False)
        run.output("finemap", run.path("finemap.tsv"))
        run.cite("wakefield-abf", "coloc")
        run.warn("single_causal_assumption", "ABF fine-mapping assumes one causal variant in the "
                 "region; multiple independent signals make the credible set misleading.", "info")
        run.summary = {"region": reg, **summary}
    return run.result()


def coloc_run(trait1: Path, trait2: Path, out: Path, *, region: str | None = None,
              lead: str | None = None, window_kb: int = 500, p1: float = 1e-4, p2: float = 1e-4,
              p12: float = 1e-5) -> dict[str, Any]:
    from genor.methods.coloc import coloc_abf, subset_region

    with Run("coloc.abf", out, {"trait1": trait1, "trait2": trait2, "region": region, "lead": lead,
                                "window_kb": window_kb, "p1": p1, "p2": p2, "p12": p12}) as run:
        d1, m1 = open_trait(trait1)
        d2, m2 = open_trait(trait2)
        if m1.build and m2.build and m1.build != m2.build:
            raise GenorError(f"Build mismatch ({m1.build} vs {m2.build}).", code="build_mismatch",
                             hint="Run genor sumstats liftover <trait dir> --to <build> on one trait first (genor qtl fetch data are GRCh38).")
        if not (m1.build and m2.build):
            run.warn("coloc_build_unchecked", "Build unknown for at least one trait; regions are "
                     "matched by position, so make sure both are on the same build.", "serious")
        run.add_input(Path(trait1) / "sumstats.parquet", "trait1", trait=m1.trait)
        run.add_input(Path(trait2) / "sumstats.parquet", "trait2", trait=m2.trait)
        reg = _region_from(d1, region, lead, window_kb)
        from genor.sumstats.harmonise import _with_key, join_key
        # ABF uses beta^2/se^2 only, so no allele alignment: palindromic SNPs stay in.
        s1, s2 = subset_region(d1, reg), subset_region(d2, reg)
        key = join_key(s1, s2)
        k1, k2 = _with_key(s1, key), _with_key(s2, key)
        if "variant_id" not in k1:
            k1["variant_id"] = k1["_key"]
        k1 = k1.drop_duplicates("variant_id")
        cols = [c for c in ("beta", "standard_error", "p_value", "n", "effect_allele_frequency") if c in k2]
        s2a = k2[["_key", *cols]].merge(k1[["_key", "variant_id"]], on="_key").drop(columns="_key")
        res, summary = coloc_abf(k1.drop(columns="_key"), m1, s2a, m2, run.warnings, p1, p2, p12)
        res.to_csv(run.path("coloc_snp_pp.tsv"), sep="\t", index=False)
        run.output("snp_pp", run.path("coloc_snp_pp.tsv"))
        run.cite("coloc")
        run.warn("single_causal_assumption", "coloc ABF assumes at most one causal variant per "
                 "trait; with multiple signals H3 can be favoured wrongly.", "info")
        run.summary = {"region": reg, "trait1": m1.trait, "trait2": m2.trait, **summary}
    return run.result()


# ---------------------------------------------------------------- SuSiE-RSS

N_VARIES = 0.2  # per-variant N more than 20% from the median: likely a meta-analysis
# estimate_s_rss above this: z and LD disagree beyond panel noise. The susieR vignette gives no cut-off
# (in-sample ~0; one flipped allele with a reference panel: 0.005). z simulated from one half of
# 1000G EUR and fitted with LD from the other half (~245 samples each) gave 0.02-0.16 with no error.
LAMBDA_WARN = 0.2


def _susie_z(d: pd.DataFrame) -> pd.Series:
    if "z" in d and d["z"].notna().all():
        return d["z"].astype(float)
    if {"beta", "standard_error"} <= set(d) and d["beta"].notna().all():
        return d["beta"] / d["standard_error"]
    raise GenorError("SuSiE needs a z-score or beta and standard error for every variant.",
                     code="susie_inputs", hint="Reload the summary statistics with BETA/SE (or Z) columns.")


def _susie_n(d: pd.DataFrame, meta: TraitMeta, run: Run) -> tuple[float, str]:
    if "n" in d and d["n"].notna().any():
        nv = d["n"].dropna().astype(float)
        n = float(nv.median())
        if nv.min() < (1 - N_VARIES) * n or nv.max() > (1 + N_VARIES) * n:
            run.warn("n_varies", f"{meta.trait}: per-variant N ranges {nv.min():,.0f}-{nv.max():,.0f} in the "
                     f"region (median {n:,.0f} used). Varying N suggests a meta-analysis with uneven "
                     "coverage; SuSiE-RSS assumes one N and can then give false or overconfident "
                     "credible sets.", "serious")
        return n, "median per-variant N in the region"
    if meta.n:
        return float(meta.n), "trait N recorded at load"
    raise GenorError(f"SuSiE-RSS needs the GWAS sample size for {meta.trait}; none is recorded.",
                     code="n_required", hint="Ask the user for N (do not guess), then reload with "
                     "genor sumstats load ... --n N (or --n-cases/--n-controls).")


def _susie_fit(al: pd.DataFrame, R, n: float, *, L: int, coverage: float, min_abs_corr: float,
               run: Run, label: str, rerun: bool = False) -> tuple[dict[str, Any], pd.DataFrame, pd.DataFrame,
                                                                dict[str, Any]]:
    """Diagnostics, SuSiE-RSS fit, per-variant and credible-set tables for one trait."""
    import numpy as np

    from genor.methods import susie as S

    z = al["z"].to_numpy(float)
    lam = S.estimate_s_rss(z, R, n)
    kr = S.kriging_rss(z, R, n, s=lam)
    diag = al[["variant_id", "base_pair_location"]].assign(
        z=z, z_adjusted=kr["z"], expected_z=kr["condmean"], expected_z_var=kr["condvar"],
        z_std_diff=kr["z_std_diff"], logLR=kr["logLR"], flagged=kr["flagged"])
    diag.to_csv(run.path(f"{label}diagnostics.tsv"), sep="\t", index=False)
    run.output(f"{label}diagnostics", run.path(f"{label}diagnostics.tsv"))
    fit = S.susie_rss(z, R, n, L=L, coverage=coverage, min_abs_corr=min_abs_corr)
    if rerun and not fit["converged"]:  # coloc's runsusie: rerun with 100x the iterations
        fit = S.susie_rss(z, R, n, L=L, coverage=coverage, min_abs_corr=min_abs_corr, max_iter=10_000)
    ids = al["variant_id"].to_numpy()
    sets = fit["sets"]
    cs_of = np.full(len(ids), "", dtype=object)
    rows = []
    for c, k, cov, pur in zip(sets["cs"], sets["cs_index"], sets["coverage"], sets["purity"], strict=True):
        name = f"L{k + 1}"
        cs_of[c] = [f"{x},{name}" if x else name for x in cs_of[c]]
        lead = c[np.argmax(fit["pip"][c])]
        rows.append({"cs": name, "size": len(c), "coverage": cov, "min_abs_corr": pur[0],
                     "mean_abs_corr": pur[1], "median_abs_corr": pur[2], "lead_variant": ids[lead],
                     "lead_position": int(al["base_pair_location"].iloc[lead]),
                     "lead_pip": float(fit["pip"][lead]), "prior_variance": float(fit["V"][k]),
                     "variants": ",".join(ids[c])})
    cols = ["variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "p_value"]
    var = al[[c for c in cols if c in al]].assign(z=z, pip=fit["pip"], cs=cs_of)
    cs_tab = pd.DataFrame(rows, columns=["cs", "size", "coverage", "min_abs_corr", "mean_abs_corr",
                                         "median_abs_corr", "lead_variant", "lead_position", "lead_pip",
                                         "prior_variance", "variants"])
    summ = {"n_used": n, "L": L, "coverage": coverage, "min_abs_corr": min_abs_corr,
            "converged": bool(fit["converged"]), "niter": int(fit["niter"]),
            "elbo": float(fit["elbo"][-1]), "n_credible_sets": len(rows),
            "credible_sets": [{k: r[k] for k in ("cs", "size", "min_abs_corr", "lead_variant", "lead_pip")}
                              for r in rows],
            "lambda": lam, "n_flagged": int(kr["flagged"].sum()),
            "flagged_variants": list(ids[kr["flagged"].to_numpy()][:20])}
    return fit, var, cs_tab, summ


def _susie_warnings(run: Run, info: dict[str, Any], summ: dict[str, Any], who: str) -> None:
    from genor.methods.susie import WARN_OVERLAP

    f = info["fraction_matched"]
    if f < WARN_OVERLAP:
        run.warn("low_panel_overlap", f"{who}: only {info['n_matched']} of {info['n_variants_region']} region "
                 f"variants ({f:.0%}) matched the LD panel with compatible alleles; SuSiE cannot see the rest, "
                 "so a causal variant may be missing from every credible set.", "warning")
    if summ["lambda"] > LAMBDA_WARN or summ["n_flagged"]:
        run.warn("ld_mismatch_suspected", f"{who}: the z-scores and the panel LD disagree (lambda "
                 f"{summ['lambda']:.3g}; {summ['n_flagged']} variants flagged by the kriging test, e.g. "
                 f"{', '.join(summ['flagged_variants'][:5]) or 'none'}). Possible allele flips, a different "
                 "LD population, or a meta-analysis; a few flags alone also occur from panel noise. "
                 "See the diagnostics table.", "serious" if summ["lambda"] > LAMBDA_WARN else "warning",
                 **{"lambda": summ["lambda"], "n_flagged": summ["n_flagged"]})
    if not summ["converged"]:
        run.warn("susie_not_converged", f"{who}: SuSiE did not converge in {summ['niter']} iterations, "
                 "usually a sign of LD mismatch.", "serious")
    if not summ["n_credible_sets"]:
        run.warn("susie_no_credible_set", f"{who}: no credible set at coverage {summ['coverage']} with purity "
                 f">= {summ['min_abs_corr']}. There may be no signal, or it is spread over variants in "
                 "low LD.", "warning")


def _susie_region_data(trait: Path, run: Run, region: str | None, lead: str | None, window_kb: int,
                       role: str) -> tuple[pd.DataFrame, TraitMeta, str]:
    from genor.methods.coloc import subset_region

    df, meta = open_trait(trait)
    run.add_input(Path(trait) / "sumstats.parquet", role, trait=meta.trait)
    reg = _region_from(df, region, lead, window_kb)
    sub = subset_region(df, reg)
    if len(sub) < 2:
        raise GenorError(f"Region {reg} has {len(sub)} variants in {meta.trait}.", code="region_empty")
    return sub.assign(z=_susie_z(sub)), meta, reg


def _susie_record(run: Run, info: dict[str, Any]) -> None:
    from genor.methods.susie import MIN_OVERLAP

    _record_plink(run)
    run.add_refdata(info["panel"], **refdata.info_for_manifest(info["panel"]))
    run.cite(refdata.entry(info["panel"])["citation"], "susie", "susie-rss")
    if info["fraction_matched"] < MIN_OVERLAP:
        raise GenorError(f"Only {info['n_matched']} of {info['n_variants_region']} region variants "
                         f"({info['fraction_matched']:.0%}) matched the {info['panel']} panel.",
                         code="panel_overlap_too_low",
                         hint="Check build (GRCh37), rsIDs and ancestry; fine-mapping half a region is "
                              "not meaningful.")
    run.warn("small_ld_panel", f"LD comes from {info['panel_samples']} {info['panel_population']} panel "
             "samples; r is estimated with error of about 1/sqrt(n) per pair.",
             "warning" if info["panel_samples"] < 1000 else "info", panel_samples=info["panel_samples"])
    run.warn("out_of_sample_ld", "LD is from a reference panel, not the GWAS sample. Out-of-sample LD, "
             "especially from a small panel, makes SuSiE-RSS credible sets less reliable than in-sample "
             "LD (Zou et al. 2022): check the diagnostics before trusting a set.", "info")


def finemap_susie(trait: Path, out: Path, *, region: str | None = None, lead: str | None = None,
                  window_kb: int = 500, L: int = 10, coverage: float = 0.95, min_abs_corr: float = 0.5,
                  panel: str | None = None) -> dict[str, Any]:
    from genor.methods import susie as S
    from genor.report.plots import susie_locus

    with Run("finemap.susie", out, {"trait": trait, "region": region, "lead": lead, "window_kb": window_kb,
                                    "L": L, "coverage": coverage, "min_abs_corr": min_abs_corr,
                                    "panel": panel}) as run:
        sub, meta, reg = _susie_region_data(trait, run, region, lead, window_kb, "sumstats")
        n, n_how = _susie_n(sub, meta, run)
        al, R, info = S.panel_ld(sub, meta, run.path("work"), panel)
        _susie_record(run, info)
        top = sub.loc[sub["p_value"].idxmin(), "variant_id"] if "p_value" in sub else None
        if top is not None and str(top) not in set(al["variant_id"]):
            run.warn("lead_not_in_panel", f"The region's most significant variant ({top}) is not in the LD "
                     "panel (or its alleles do not match), so it cannot be in any credible set.", "serious")
        fit, var, cs_tab, summ = _susie_fit(al, R, n, L=L, coverage=coverage, min_abs_corr=min_abs_corr,
                                            run=run, label="")
        var.to_csv(run.path("susie_variants.tsv"), sep="\t", index=False)
        cs_tab.to_csv(run.path("credible_sets.tsv"), sep="\t", index=False)
        run.output("variants", run.path("susie_variants.tsv"))
        run.output("credible_sets", run.path("credible_sets.tsv"))
        if "p_value" in var:
            run.output("locus_plot", susie_locus(var, run.path("susie_locus.png"), f"{meta.trait} {reg}"))
        _susie_warnings(run, info, summ, meta.trait)
        run.summary = {"region": reg, "trait": meta.trait, "n_source": n_how, **info, **summ}
        run.next_steps = ["genor coloc susie <trait> <other trait> --region " + reg,
                          f"genor lookup genes --region {reg} --build {meta.build or 'GRCh37'}"]
    return run.result()


def coloc_susie(trait1: Path, trait2: Path, out: Path, *, region: str | None = None, lead: str | None = None,
                window_kb: int = 500, L: int = 10, coverage: float = 0.95, min_abs_corr: float = 0.5,
                p1: float = 1e-4, p2: float = 1e-4, p12: float = 5e-6, panel: str | None = None) -> dict[str, Any]:
    import numpy as np

    from genor.methods import susie as S

    with Run("coloc.susie", out, {"trait1": trait1, "trait2": trait2, "region": region, "lead": lead,
                                  "window_kb": window_kb, "L": L, "coverage": coverage,
                                  "min_abs_corr": min_abs_corr, "p1": p1, "p2": p2, "p12": p12,
                                  "panel": panel}) as run:
        s1, m1, reg = _susie_region_data(trait1, run, region, lead, window_kb, "trait1")
        s2, m2, _ = _susie_region_data(trait2, run, reg, None, window_kb, "trait2")
        n1, h1 = _susie_n(s1, m1, run)
        n2, h2 = _susie_n(s2, m2, run)
        shared = set(s1["variant_id"].astype(str)) & set(s2["variant_id"].astype(str))
        s1 = s1[s1["variant_id"].astype(str).isin(shared)]
        s2 = s2[s2["variant_id"].astype(str).isin(shared)]
        if len(shared) < 2:
            raise GenorError(f"The traits share {len(shared)} variants in {reg}.", code="coloc_too_few",
                             hint="Both traits need rsIDs on the same build covering the region.")
        a1, R1, i1 = S.panel_ld(s1, m1, run.path("work1"), panel)
        a2, _, i2 = S.panel_ld(s2, m2, run.path("work2"), i1["panel"])  # same panel; ancestry re-checked
        a2 = a2.set_index("variant_id")
        keep = a1["variant_id"].isin(a2.index).to_numpy()
        a1 = a1[keep].reset_index(drop=True)
        R = R1[np.ix_(keep, keep)]  # pairwise r does not depend on the other extracted variants
        a2 = a2.loc[a1["variant_id"]].reset_index()
        assert (a2["effect_allele"].to_numpy() == a1["effect_allele"].to_numpy()).all()
        info = {**i1, "n_variants_region": int(len(shared)), "n_matched": int(len(a1)),
                "fraction_matched": round(len(a1) / len(shared), 4)}
        _susie_record(run, info)
        f1, v1, c1, sm1 = _susie_fit(a1, R, n1, L=L, coverage=coverage, min_abs_corr=min_abs_corr, run=run,
                                     label="trait1_", rerun=True)
        f2, v2, c2, sm2 = _susie_fit(a2, R, n2, L=L, coverage=coverage, min_abs_corr=min_abs_corr, run=run,
                                     label="trait2_", rerun=True)
        for lab, v, c in (("trait1", v1, c1), ("trait2", v2, c2)):
            v.to_csv(run.path(f"{lab}_susie_variants.tsv"), sep="\t", index=False)
            c.to_csv(run.path(f"{lab}_credible_sets.tsv"), sep="\t", index=False)
            run.output(f"{lab}_variants", run.path(f"{lab}_susie_variants.tsv"))
            run.output(f"{lab}_credible_sets", run.path(f"{lab}_credible_sets.tsv"))
        _susie_warnings(run, info, sm1, m1.trait)
        _susie_warnings(run, info, sm2, m2.trait)
        run.cite("coloc", "coloc-susie")
        res = S.coloc_susie(f1, f2, list(a1["variant_id"]), p1, p2, p12)
        summary: dict[str, Any] = {"region": reg, "trait1": m1.trait, "trait2": m2.trait, **info,
                                   "n_used": {m1.trait: n1, m2.trait: n2}, "n_source": {m1.trait: h1, m2.trait: h2},
                                   "priors": {"p1": p1, "p2": p2, "p12": p12},
                                   "prior_note": "coloc.susie defaults (p12 = 5e-6); genor coloc abf uses "
                                                 "p12 = 1e-5, so the two PP.H4 are not on the same prior.",
                                   "trait1_fit": sm1, "trait2_fit": sm2}
        if res.empty:
            summary["n_pairs"] = 0
            summary["interpretation"] = ("No credible set for " + " or ".join(
                m.trait for m, s in ((m1, sm1), (m2, sm2)) if not s["n_credible_sets"])
                + ": coloc-SuSiE has nothing to test. Use genor coloc abf (single causal variant) instead.")
            run.next_steps = [f"genor coloc abf {trait1} {trait2} --region {reg}"]
        else:
            pip1 = dict(zip(v1["variant_id"], v1["pip"], strict=True))
            pip2 = dict(zip(v2["variant_id"], v2["pip"], strict=True))
            res = res.assign(cs1="L" + res["idx1"].astype(str), cs2="L" + res["idx2"].astype(str),
                             hit1_pip=res["hit1"].map(pip1), hit2_pip=res["hit2"].map(pip2))
            res = res[["cs1", "cs2", "hit1", "hit1_pip", "hit2", "hit2_pip", "nsnps",
                       "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]]
            res.to_csv(run.path("coloc_susie.tsv"), sep="\t", index=False)
            run.output("coloc_pairs", run.path("coloc_susie.tsv"))
            summary["n_pairs"] = len(res)
            summary["pairs"] = res.round(6).to_dict(orient="records")
            best = res.loc[res["PP.H4"].idxmax()]
            summary["interpretation"] = (
                f"Strongest pair {best['cs1']} x {best['cs2']}: PP.H4 = {best['PP.H4']:.3f}"
                + (" (shared causal variant supported, > 0.8)." if best["PP.H4"] > 0.8 else "."))
        run.summary = summary
    return run.result()


# ============================================================== MAGMA


def magma_gene(trait: Path, out: Path, *, gene_loc: Path, ref_bfile: str,
               window_up_kb: int = 35, window_down_kb: int = 10) -> dict[str, Any]:
    from genor.methods import magma

    with Run("magma.gene", out, {"trait": trait, "gene_loc": gene_loc, "ref_bfile": ref_bfile,
                                 "window": [window_up_kb, window_down_kb]}) as run:
        df, meta = open_trait(trait)
        run.add_input(Path(trait) / "sumstats.parquet", "sumstats", trait=meta.trait)
        run.add_input(gene_loc, "gene_loc")
        p = backends.require("magma")
        run.add_backend("magma", path=p, version=backends._version("magma", p))
        run.cite("magma")
        run.summary = magma.gene_analysis(df, meta, run.path("magma"), run.warnings, gene_loc=gene_loc,
                                          ref_bfile=ref_bfile, window_kb=(window_up_kb, window_down_kb))
    return run.result()


def magma_sets(genes_raw: Path, out: Path, *, set_annot: Path | None = None,
               covar: Path | None = None) -> dict[str, Any]:
    from genor.methods import magma

    if not set_annot and not covar:
        raise GenorError("Give --set-annot (gene sets) or --covar (gene properties).", code="bad_param")
    with Run("magma.sets", out, {"genes_raw": genes_raw, "set_annot": set_annot, "covar": covar}) as run:
        run.add_input(genes_raw, "genes_raw")
        p = backends.require("magma")
        run.add_backend("magma", path=p, version=backends._version("magma", p))
        run.cite("magma")
        run.summary = magma.gene_set(genes_raw, set_annot or Path(), run.path("magma"), covar)
    return run.result()


# ============================================================== genes, networks, pathways


def example_sha256() -> set[str]:
    """SHA-256 of the bundled simulated GWAS files, to label results that come from them."""
    from genor.runs import sha256_file

    pkg = resources.files("genor.data").joinpath("example")
    out = set()
    for name in ("bmi_sim.tsv.gz", "mdd_sim.tsv.gz"):
        with resources.as_file(pkg.joinpath(name)) as p:
            out.add(sha256_file(p))
    return out


def _read_loci(run: Run, loci: Path, build: str | None) -> tuple[pd.DataFrame, str, Path | None]:
    """index_variants.tsv of a clump run (smallest p first), its genome build and the clumped trait directory."""
    from genor.guards import norm_build
    from genor.runs import read_manifest

    tsv = Path(loci) / "index_variants.tsv" if Path(loci).is_dir() else Path(loci)
    if not tsv.exists():
        raise GenorError(f"{tsv} not found", code="file_not_found",
                         hint="Pass the run directory written by genor clump run.")
    run.add_input(tsv, "loci")
    trait_dir = None
    if (tsv.parent / "manifest.json").exists():  # build and provenance from the clumped trait
        for i in read_manifest(tsv.parent).get("inputs", []):
            meta_p = Path(i["path"]).parent / "sumstats.json"
            if meta_p.exists():
                trait_dir = meta_p.parent
                tm = json.loads(meta_p.read_text())
                build = build or tm.get("build")
                if tm.get("source_sha256") in example_sha256():
                    run.warn("simulated_data", "These loci come from GeNor's simulated example GWAS. "
                             "The variants sit at real positions, so real genes are returned, but the "
                             "genes, network and enrichments carry no biological meaning.", "serious")
    b = norm_build(build) if build else None
    if b is None:
        raise NeedsUserDecision("Genome build of the loci is unknown.",
                                "Which genome build are the loci on?", ["GRCh37", "GRCh38"])
    idx = pd.read_csv(tsv, sep="\t")
    need = {"chromosome", "base_pair_location"} - set(idx.columns)
    if need:
        raise GenorError(f"{tsv} lacks columns: {', '.join(sorted(need))}", code="bad_param",
                         hint="Pass the index_variants.tsv written by genor clump run.")
    return (idx.sort_values("p_value") if "p_value" in idx else idx), b, trait_dir


def genes_run(out: Path, *, loci: Path | None = None, gene: list[str] | None = None,
              genes_file: Path | None = None, build: str | None = None, top: int = 50,
              window_kb: int = 500, required_score: int = 700, sources: list[str] | None = None,
              background: Path | None = None) -> dict[str, Any]:
    from genor.lookup import services as S
    from genor.methods import genes as G

    symbols = list(gene or []) + (Path(genes_file).read_text().split() if genes_file else [])
    if bool(loci) == bool(symbols):
        raise GenorError("Give either --loci (a genor clump run) or genes (--gene / --genes-file).",
                         code="bad_param")
    if window_kb > 2500:
        raise GenorError("--window-kb is limited to 2500 (Ensembl regions up to 5 Mb).", code="bad_param")
    with Run("genes", out, {"loci": loci, "gene": gene, "genes_file": genes_file, "build": build, "top": top,
                            "window_kb": window_kb, "required_score": required_score, "sources": sources,
                            "background": background}) as run:
        if loci:
            idx, b, _ = _read_loci(run, loci, build)
            build = b
            if len(idx) > top:
                run.warn("genes_loci_truncated", f"Only the {top} loci with the smallest p-values of "
                         f"{len(idx)} were mapped (--top).", "info")
            table = G.nearest_genes(idx.head(top), b, window_kb)
            table["distance_bp"] = table["distance_bp"].astype("Int64")
            run.cite("ensembl")
            run.warn("nearest_gene_mapping", "Genes are the nearest protein-coding gene to each index variant "
                     f"(within {window_kb} kb). The nearest gene is often not the causal one; confirm with "
                     "fine-mapping, colocalisation or Open Targets L2G before naming a gene.", "info")
            n_none = int(table["gene"].isna().sum())
            if n_none:
                run.warn("genes_locus_without_gene", f"{n_none} loci have no protein-coding gene within "
                         f"{window_kb} kb.", "info")
        else:
            table = pd.DataFrame({"gene": list(dict.fromkeys(symbols)), "gene_id": None})
        table.to_csv(run.output("genes", run.path("genes.tsv")), sep="\t", index=False)
        names = list(dict.fromkeys(table["gene"].dropna()))
        summary: dict[str, Any] = {"mapping": "nearest protein-coding gene" if loci else "user-supplied genes",
                                   "build": build if loci else None, "n_loci": len(table) if loci else None,
                                   "n_genes": len(names), "genes": names[:60]}

        def ann_warn(service: str, err: GenorError) -> None:
            run.warn("gene_annotation_unavailable", f"Gene names and function summaries from {service} could not "
                     f"be fetched ({err.code}: {err}); those columns are empty. Rerun later.", "warning")

        ann = G.annotate(table, b if loci else None, ann_warn)
        if len(ann):
            ann.to_csv(run.output("annotations", run.path("gene_annotations.tsv")), sep="\t", index=False)
            summary["annotations"] = {"n_named": int(ann["name"].notna().sum()),
                                      "n_with_function": int(ann["function"].notna().sum())}
            if summary["annotations"]["n_named"]:
                run.cite("ensembl")
            if summary["annotations"]["n_with_function"]:
                run.cite("opentargets", "uniprot")
        if len(names) >= 2:
            try:
                net = S.string_network(names, required_score=required_score)
            except GenorError as err:
                run.warn("network_unavailable", f"The STRING network could not be fetched ({err.code}: {err}). "
                         "Rerun later.", "serious")
            else:
                pd.DataFrame(net["edges"], columns=["a", "b", "score"]).to_csv(
                    run.output("network", run.path("network.tsv")), sep="\t", index=False)
                summary["network"] = {"string_version": net["string_version"], "required_score": required_score,
                                      "n_edges": net["n_edges"], "ppi_enrichment": net["ppi_enrichment"]}
                if net["n_edges"] > len(net["edges"]):
                    run.warn("network_truncated", f"STRING returned {net['n_edges']} edges; the first "
                             f"{len(net['edges'])} are kept.", "info")
                run.cite("string")
            bg = Path(background).read_text().split() if background else None
            try:
                enr = S.gprofiler(names, bg, sources)
            except GenorError as err:
                enr = None
                run.warn("enrichment_unavailable", f"The g:Profiler enrichment could not be fetched ({err.code}: "
                         f"{err}). Rerun later.", "serious")
            if enr:
                pd.DataFrame(enr["terms"], columns=["source", "term_id", "name", "p_value", "term_size",
                                                    "intersection_size", "genes"]).to_csv(
                    run.output("enrichment", run.path("enrichment.tsv")), sep="\t", index=False)
                summary["enrichment"] = {k: enr[k] for k in ("n_terms", "gprofiler_version", "background")}
                summary["enrichment"]["top"] = [{k: t[k] for k in ("source", "name", "p_value")}
                                                for t in enr["terms"][:10]]
                if enr["n_terms"] > len(enr["terms"]):
                    run.warn("enrichment_truncated", f"g:Profiler returned {enr['n_terms']} terms; the "
                             f"{len(enr['terms'])} with the smallest p-values are kept.", "info")
                run.cite("gprofiler")
            if enr and not bg:
                run.warn("enrichment_default_background", "Enrichment used all annotated genes as background, "
                         "which is usually too broad for genes taken from GWAS loci. Ask the user for a "
                         "background (--background).", "warning")
        else:
            run.warn("genes_too_few", "Fewer than 2 genes: no network or enrichment was run.", "warning")
        if refdata.is_installed("gtex-v8-median-tpm") and names:
            expr = G.gtex_expression(refdata.file_in("gtex-v8-median-tpm"), table.dropna(subset=["gene"]))
            expr.to_csv(run.output("expression", run.path("expression.tsv")), sep="\t")
            run.add_refdata("gtex-v8-median-tpm", **refdata.info_for_manifest("gtex-v8-median-tpm"))
            run.cite("gtex")
            summary["expression"] = {"source": "GTEx v8 median TPM", "n_genes_matched": len(expr),
                                     "n_tissues": expr.shape[1]}
        else:
            run.warn("gtex_not_installed", "No tissue expression table: the GTEx v8 dataset (6.6 MB) is not "
                     "installed. Ask the user, then: genor setup genes --yes", "info")
        if refdata.is_installed("hpa-single-cell-type") and names:
            cells = G.hpa_cell_types(refdata.file_in("hpa-single-cell-type"), table.dropna(subset=["gene"]))
            cells.to_csv(run.output("cells", run.path("cells.tsv")), sep="\t")
            run.add_refdata("hpa-single-cell-type", **refdata.info_for_manifest("hpa-single-cell-type"))
            run.cite("hpa-single-cell")
            unit = cells.attrs["unit"]
            summary["cell_types"] = {"source": f"Human Protein Atlas v25 single-cell type {unit}", "unit": unit,
                                     "n_genes_matched": len(cells), "n_cell_types": cells.shape[1]}
        else:
            run.warn("hpa_cells_not_installed", "No cell-type expression table: the Human Protein Atlas "
                     "single-cell type dataset (16.3 MB download, 149 MB on disk) is not installed. Ask the "
                     "user, then: genor setup genes --yes", "info")
        run.summary = summary
        run.next_steps = [f"genor report build {run.dir} <other run dirs> --out report.md"]
    return run.result()


def _region38(run: Run, region: str, build: str | None) -> tuple[str, int, int]:
    """chrom, start, end of a region on the stated build, lifted to GRCh38 (the eQTL Catalogue's) if needed."""
    from genor.lookup import qtl
    from genor.methods.coloc import parse_region

    c, a, z = parse_region(region)
    got = qtl.to_grch38(c, a, z, build)
    if got != (c, a, z):
        run.add_refdata("chain-hg19-to-hg38", **refdata.info_for_manifest("chain-hg19-to-hg38"))
        run.cite("liftover")
        run.warn("qtl_region_lifted", f"The region was lifted from GRCh37 to {got[0]}:{got[1]}-{got[2]} (GRCh38).", "info")
    return got


def qtl_fetch(out: Path, *, dataset: str, gene: str, region: str, build: str | None = None,
              ancestry: str | None = None) -> dict[str, Any]:
    """One gene's cis-eQTL summary statistics in a region as a loaded trait directory, ready for coloc."""
    from genor.lookup import qtl
    from genor.sumstats.qc import run_qc

    with Run("qtl.fetch", out, {"dataset": dataset, "gene": gene, "region": region, "build": build,
                                "ancestry": ancestry}) as run:
        if not ancestry:
            raise NeedsUserDecision("The eQTL Catalogue table does not state the ancestry of a dataset's samples.",
                                    "What is the genetic ancestry of this dataset's samples (see the study's "
                                    "paper)?", ["EUR", "EAS", "AFR", "AMR", "SAS", "multi"])
        ds = qtl.dataset(dataset)
        c, a, z = _region38(run, region, build)
        df = qtl.region(dataset, c, a, z, gene=gene)
        if df.empty:
            raise GenorError(f"No rows for {gene} in {dataset} at {c}:{a}-{z}.", code="qtl_gene_not_in_region",
                             hint="The gene's cis window must overlap the region. Check the gene and the region's "
                                  "build, or try another dataset (genor lookup qtl-datasets).")
        if df["molecular_trait_id"].nunique() > 1:
            raise GenorError(f"{dataset} has {df['molecular_trait_id'].nunique()} molecular traits for {gene} "
                             f"(quantification method {ds['quant_method']}), so it is not one trait.",
                             code="qtl_not_gene_level", hint="Use a gene-level dataset: genor lookup qtl-datasets --method ge")
        run.cite("eqtl-catalogue")
        run.inputs.append({"role": "qtl_dataset", "path": ds["url"], **_jsonable({k: ds[k] for k in (
            "dataset_id", "study", "tissue", "condition", "quant_method", "sample_size")})})
        gene_id = str(df["gene_id"].iloc[0])
        f = run.output("rows", run.path("qtl_rows.tsv"))
        df.to_csv(f, sep="\t", index=False)
        trait = f"{ds['study']}_{ds['sample_group']}_{gene}"
        df, meta, _ = load(f, trait, run.dir, build="GRCh38", ancestry=ancestry, w=run.warnings)
        clean, report, _ = run_qc(df, "GRCh38", w=run.warnings)
        meta.qc = report
        meta.source = ds["url"]
        save_trait(clean, meta, run.dir)
        run.output("sumstats", run.dir / "sumstats.parquet")
        run.output("trait_meta", run.dir / "sumstats.json")
        run.meta = {"trait": asdict(meta)}
        if len(clean) < 100:
            run.warn("qtl_few_variants", f"Only {len(clean)} variants remain in {c}:{a}-{z}; colocalisation needs "
                     "the region to hold the GWAS locus.", "warning")
        run.summary = {"trait": trait, "dataset": dataset, "study": ds["study"], "tissue": ds["tissue"],
                       "condition": ds["condition"], "quant_method": ds["quant_method"],
                       "sample_size": ds["sample_size"], "gene": gene, "gene_id": gene_id,
                       "region_grch38": f"{c}:{a}-{z}", "build": "GRCh38", "ancestry": meta.ancestry,
                       "n_variants": report["n_output"], "n": meta.n, "qc": report}
        run.next_steps = [f"genor coloc abf <GWAS trait dir> {run.dir} --region {c}:{a}-{z}  (same build: "
                          "genor sumstats liftover one trait first)"]
    return run.result()


def _l2g(prefix: str, a1: str, a2: str) -> dict[str, tuple[float, str, str, str]]:
    """Best Open Targets L2G score per gene (Ensembl ID -> score, symbol, study, trait) over the credible sets of
    a variant. The Open Targets ID needs REF_ALT, which the GWAS file does not say, so both orders are tried."""
    from genor.lookup import services as S

    for ref, alt in ((a1, a2), (a2, a1)):
        try:
            v = S.ot_variant_credible_sets(f"{prefix}_{ref}_{alt}", n=25)
        except GenorError as e:
            if e.code != "not_found":
                raise
            continue
        best: dict[str, tuple[float, str, str, str]] = {}
        for cs in v["credibleSets"]["rows"]:
            for p in cs["l2GPredictions"]["rows"]:
                if p["target"]["id"] not in best or p["score"] > best[p["target"]["id"]][0]:
                    best[p["target"]["id"]] = (p["score"], p["target"]["approvedSymbol"], cs["study"]["id"],
                                               cs["study"]["traitFromSource"])
        return best
    return {}


def genes_map(out: Path, *, loci: Path, finemap: list[Path] | None = None, qtl_dataset: list[str] | None = None,
              build: str | None = None, top: int = 50, window_kb: int = 500, qtl_p: float = 1e-5) -> dict[str, Any]:
    """Per locus and gene: which evidence types support it (nearest gene, coding consequence, Open Targets L2G,
    eQTL), for the candidate variants of the locus."""
    from genor.lookup import qtl
    from genor.lookup import services as S
    from genor.methods import genes as G
    from genor.runs import read_manifest
    from genor.sumstats.harmonise import harmonise

    if window_kb > 2500:
        raise GenorError("--window-kb is limited to 2500 (Ensembl regions up to 5 Mb).", code="bad_param")
    finemap, qtl_dataset = list(finemap or []), list(qtl_dataset or [])
    with Run("genes.map", out, {"loci": loci, "finemap": finemap, "qtl_dataset": qtl_dataset, "build": build,
                                "top": top, "window_kb": window_kb, "qtl_p": qtl_p}) as run:
        idx, b, trait_dir = _read_loci(run, loci, build)
        if "variant_id" not in idx or trait_dir is None:
            raise GenorError("The loci need a variant_id column and the clump run's manifest (to find its trait).",
                             code="bad_param", hint="Pass the run directory written by genor clump run on a loaded trait.")
        fms = []
        for d in finemap:
            m = read_manifest(d)
            if m["command"] not in ("finemap.susie", "finemap.abf"):
                raise GenorError(f"{d} is a {m['command']} run, not a fine-mapping run.", code="bad_param",
                                 hint="Pass directories written by genor finemap susie or genor finemap abf.")
            if {Path(i["path"]).parent for i in m["inputs"]} != {trait_dir.resolve()}:
                raise GenorError(f"{d} was fine-mapped on a different trait than the loci.", code="finemap_trait_mismatch",
                                 hint="Fine-map the clumped trait, so the variant IDs match.")
            run.add_input(Path(d) / "manifest.json", "finemap")
            fms.append((Path(d), m))
        if len(idx) > top:
            run.warn("genes_loci_truncated", f"Only the {top} loci with the smallest p-values of {len(idx)} were "
                     "mapped (--top).", "info")
        idx = idx.head(top)
        cap = 10  # variants per locus sent to Open Targets and the eQTL files
        cands, sources = {}, {}
        for k, r in idx.iterrows():
            cands[k], sources[k] = G.candidates(r, fms)
        if any(len(c) > cap for c in cands.values()):
            run.warn("genes_map_variants_capped", f"Open Targets and eQTL lookups used the {cap} candidate variants "
                     "with the highest posterior of each locus; consequences use the same variants.", "info")
        cands = {k: c.head(cap) for k, c in cands.items()}
        allc = pd.concat(cands.values(), keys=cands.keys(), names=["locus_row"]).reset_index(level=0)
        gw = pd.read_parquet(Path(trait_dir) / "sumstats.parquet", filters=[("variant_id", "in", list(allc["variant_id"]))])
        gw = gw.drop_duplicates("variant_id").set_index("variant_id")
        allc = allc.join(gw[[c for c in ("effect_allele", "other_allele", "beta", "effect_allele_frequency") if c in gw]],
                         on="variant_id")
        if b == "GRCh37":
            run.add_refdata("chain-hg19-to-hg38", **refdata.info_for_manifest("chain-hg19-to-hg38"))
            run.cite("liftover")
            allc["chr38"], allc["pos38"] = qtl.lift38(allc["chromosome"], allc["base_pair_location"])
            n_un = int(allc["pos38"].isna().sum())
            run.warn("genes_map_lifted", "Candidate positions were lifted from GRCh37 to GRCh38 for Open Targets and the "
                     "eQTL files.", "info")
            if n_un:
                run.warn("genes_map_unliftable", f"{n_un} candidate variants do not lift to GRCh38 and were left out of the "
                         "Open Targets and eQTL lookups.", "warning")
        else:
            allc["chr38"], allc["pos38"] = allc["chromosome"].astype(str), allc["base_pair_location"]
        fails: dict[str, list[str]] = {}

        def fail(service: str, locus: str, err: GenorError) -> None:
            fails.setdefault(service, []).append(f"{locus}: {err.code}")

        rows: list[dict[str, Any]] = []
        n_unaligned = 0
        for k, r in idx.iterrows():
            locus = str(r["variant_id"])
            cand = allc[allc["locus_row"] == k]
            ev: dict[str, dict[str, Any]] = {}  # Ensembl gene ID -> columns

            def gene(gid: str, symbol: str | None, ev: dict[str, dict[str, Any]] = ev) -> dict[str, Any]:
                g = ev.setdefault(gid, {"gene_id": gid, "gene": None})
                g["gene"] = g["gene"] or symbol
                return g

            try:
                near = G.nearest_genes(idx.loc[[k]], b, window_kb).iloc[0]
                if near["gene_id"]:
                    gene(near["gene_id"], near["gene"]).update(nearest=True, distance_bp=int(near["distance_bp"]))
            except GenorError as e:
                fail("Ensembl (genes in window)", locus, e)
            rsids = [v for v in cand["variant_id"] if str(v).startswith("rs")]
            if rsids:
                try:
                    vep = S.vep(rsids, b)
                    syms = {g["gene_id"]: g["symbol"] for v in vep for g in v["gene_consequences"]}
                    for gid, (term, rs) in G.coding_consequence(vep).items():
                        gene(gid, syms.get(gid)).update(coding_consequence=term, coding_variant=rs)
                except GenorError as e:
                    fail("Ensembl VEP", locus, e)
            for _, v in cand.dropna(subset=["pos38", "effect_allele", "other_allele"]).iterrows():
                try:
                    best = _l2g(f"{'X' if v['chr38'] == '23' else v['chr38']}_{int(v['pos38'])}", v["other_allele"],
                                v["effect_allele"])
                except GenorError as e:
                    fail("Open Targets", locus, e)
                    break  # the service is down or rejecting: do not repeat for every variant
                for gid, (score, symbol, study, trait) in best.items():
                    g = gene(gid, symbol)
                    if score > g.get("l2g_score", -1):
                        g.update(l2g_score=score, l2g_study=study, l2g_trait=trait)
            for ds in qtl_dataset:
                hits = []
                for _, v in cand.dropna(subset=["pos38"]).iterrows():
                    try:
                        q = qtl.region(ds, v["chr38"], int(v["pos38"]), int(v["pos38"]))
                    except GenorError as e:
                        fail(f"eQTL Catalogue {ds}", locus, e)
                        break
                    hits.append((v, q[q["p_value"] < qtl_p]))
                for gid in {x for _, q in hits for x in q["gene_id"]}:
                    best = None
                    for v, q in hits:
                        qg = q[q["gene_id"] == gid].sort_values("p_value")  # harmonise keeps one row per variant
                        if len(qg):
                            gv = v.to_frame().T.infer_objects().assign(base_pair_location=v["pos38"])
                            h, rep = harmonise(gv, qg)
                            n_unaligned += rep["n_shared"] - rep["n_kept"]
                            if len(h) and (best is None or h["p_value"].iloc[0] < best[0]):
                                x = h.iloc[0]
                                best = (float(x["p_value"]), x["variant_id_x"],
                                        "same" if (x["beta_x"] > 0) == (x["beta_y"] > 0) else "opposite")
                    if best:
                        g = gene(gid, None)
                        g.setdefault("eqtl", []).append((ds, *best))
            for g in ev.values():
                e = sorted(g.pop("eqtl", []), key=lambda t: t[1])
                if e:
                    g.update(eqtl_best_p=e[0][1], eqtl_best_dataset=e[0][0], eqtl_best_variant=e[0][2],
                             eqtl_direction=e[0][3],
                             eqtl_datasets="; ".join(f"{d} p={p:.2g} {dr}" for d, p, _, dr in e))
                g["n_evidence"] = sum(bool(x) for x in (g.get("nearest"), g.get("coding_consequence"),
                                                        g.get("l2g_score") is not None, e))
                rows.append({"locus": locus, "chromosome": r["chromosome"], "base_pair_location": r["base_pair_location"],
                             "candidate_source": sources[k], "n_candidates": len(cands[k]), **g})
        tab = pd.DataFrame(rows, columns=["locus", "chromosome", "base_pair_location", "candidate_source", "n_candidates",
                                          "gene", "gene_id", "n_evidence", "nearest", "distance_bp", "coding_consequence",
                                          "coding_variant", "l2g_score", "l2g_study", "l2g_trait", "eqtl_best_p",
                                          "eqtl_best_dataset", "eqtl_best_variant", "eqtl_direction", "eqtl_datasets"])
        order = {str(v): i for i, v in enumerate(idx["variant_id"])}
        tab = tab.sort_values(["locus", "n_evidence"], key=lambda c: c.map(order) if c.name == "locus" else -c, kind="stable")
        if tab["gene"].isna().any():  # eQTL- and L2G-only genes: names from Ensembl
            try:
                names = {g["gene_id"]: g["symbol"] for g in S.gene_lookup(ids=list(tab.loc[tab["gene"].isna(), "gene_id"].unique()))}
                tab["gene"] = tab["gene"].fillna(tab["gene_id"].map(names))
            except GenorError as e:
                fail("Ensembl (gene names)", "all loci", e)
        tab["nearest"] = tab["nearest"].fillna(False).astype(bool)
        tab["distance_bp"] = tab["distance_bp"].astype("Int64")
        tab.to_csv(run.output("gene_map", run.path("gene_map.tsv")), sep="\t", index=False)
        run.cite("ensembl", "ensembl-vep", "opentargets")
        if qtl_dataset:
            run.cite("eqtl-catalogue")
        for service, errs in fails.items():
            run.warn("genes_map_lookup_failed", f"{service} could not be queried ({len(errs)} failure"
                     f"{'' if len(errs) == 1 else 's'}, first: {errs[0]}). Evidence from it is missing or partial for "
                     "those loci; rerun later.", "warning", service=service)
        if n_unaligned:
            run.warn("genes_map_eqtl_unaligned", f"{n_unaligned} eQTL rows could not be aligned to the GWAS effect "
                     "allele (palindromic with an ambiguous frequency, or incompatible alleles) and were left out.",
                     "warning")
        run.warn("nearest_gene_mapping", "The nearest protein-coding gene to the index variant is a hypothesis, "
                 "not the causal gene.", "info")
        run.warn("genes_map_l2g_any_trait", "Open Targets L2G scores come from credible sets of any study at these "
                 "variants (l2g_study, l2g_trait), not necessarily your trait; each is a model score, not a "
                 "probability that the gene is causal.", "info")
        if qtl_dataset:
            run.warn("genes_map_eqtl_not_colocalisation", "An eQTL at a candidate variant shows that the variant "
                     "regulates the gene, not that the GWAS and eQTL signals share a causal variant. Test that with "
                     "genor qtl fetch, then genor coloc.", "info")
        genes_of = {str(v): g for v, g in tab.groupby("locus", sort=False)}
        run.summary = {
            "build": b, "n_loci": len(idx), "window_kb": window_kb, "qtl_p": qtl_p if qtl_dataset else None,
            "qtl_datasets": qtl_dataset, "n_gene_rows": len(tab), "candidate_sources": dict(pd.Series(sources).value_counts()),
            "lookup_failures": {s: len(e) for s, e in fails.items()},
            "loci": [{"locus": str(r["variant_id"]), "candidate_source": sources[k], "n_candidates": len(cands[k]),
                      "n_genes": len(genes_of.get(str(r["variant_id"]), [])),
                      "top": [{"gene": g["gene"], "n_evidence": int(g["n_evidence"])} for _, g in
                              genes_of.get(str(r["variant_id"]), tab.iloc[:0]).head(3).iterrows()]}
                     for k, r in idx.iterrows()]}
        run.next_steps = ["genor qtl fetch --dataset <id> --gene <gene> --region <chr:start-end> --build <b> --ancestry <a>, "
                          "then genor coloc abf <GWAS trait> <that trait>"]
    return run.result()


# ============================================================== reports & misc


def report_build(run_dirs: list[Path], out: Path, title: str = "GeNor analysis report") -> dict[str, Any]:
    from genor.report.builder import build

    return {"status": "ok", **build(run_dirs, out, title)}


def list_runs(root: Path = Path(".")) -> dict[str, Any]:
    runs = []
    root = Path(root)
    for m in sorted(root.rglob("manifest.json")):
        if any(part.startswith(".") for part in m.relative_to(root).parts):
            continue
        try:
            d = json.loads(m.read_text())
        except json.JSONDecodeError:
            continue
        runs.append({"run_dir": str(m.parent), "command": d.get("command"), "status": d.get("status"),
                     "finished": d.get("finished")})
    return {"status": "ok", "runs": runs[-100:]}


def guidance(topic: str | None = None) -> dict[str, Any]:
    from genor import skills

    return skills.guidance(topic)


def plan(paths: list[Path], mode: str | None = None, want: list[str] | None = None,
         skip: list[str] | None = None) -> dict[str, Any]:
    """What can be run on these loaded traits, what is blocked and why, and what to ask the user.
    Runs no analysis and downloads nothing (see genor.planning)."""
    from genor.planning import plan as p

    return p(paths, mode, want, skip)
