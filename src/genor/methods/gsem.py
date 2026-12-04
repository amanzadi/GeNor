# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Genomic SEM (Grotzinger et al. 2019): multivariable LDSC and structural equation models, run by GenomicSEM in
GeNor's private R (``genor setup r``).

GeNor writes each trait as an LDSC ``.sumstats.gz`` with the filters of ``genor ldsc`` (``ldsc.munge``) and the LD
scores in the per-chromosome layout ``GenomicSEM::ldsc`` reads, then parses what the R scripts in
``genor.rscripts`` write. Every estimate comes from GenomicSEM; none is computed here.
"""

from __future__ import annotations

import json
import re
from importlib import resources
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from genor import backends, refdata
from genor.errors import GenorError, NeedsUserDecision, Warnings
from genor.methods import cojo, ldsc
from genor.sumstats.load import TraitMeta

H2_Z_MIN = 4  # Bulik-Sullivan et al. 2015 (rg atlas) kept traits with h2 z > 4; genor ldsc warns at the same value
OVERLAP_INTERCEPT = 0.1  # |cross-trait intercept| above this: sample overlap, which GenomicSEM's V accounts for
# text in GenomicSEM's or lavaan's output -> (code, hint) for the failures a user can act on
R_ERRORS = {
    "negative heritability": ("gsem_negative_h2", "A trait's SNP heritability was estimated at or below 0, so "
                              "GenomicSEM cannot standardise S. Leave that trait out (genomicsem_ldsc.log in the "
                              "work directory names it) or use a better-powered GWAS of it."),
    "only 2 variables": ("gsem_model_not_identified", "A common factor needs at least 3 traits (with 2 it has df = -1). "
                         "Run gsem ldsc on more traits, or write a constrained model and pass it with --model."),
    "not identified": ("gsem_model_not_identified", "lavaan reports the model is not identified: fix a loading or the "
                       "factor variance (e.g. F1 ~~ 1*F1 with NA*first loading), or use fewer free parameters."),
}
FIT = ["chisq", "df", "p_chisq", "AIC", "CFI", "SRMR"]
PARAM_COLUMNS = {"Unstandardized_Estimate": "est", "Unstandardized_SE": "se", "Standardized_Est": "std_est",
                 "Standardized_SE": "std_se", "Unstand_Est": "est", "Unstand_SE": "se", "STD_Genotype": "std_est",
                 "STD_Genotype_SE": "std_se", "STD_All": "std_all", "p_value": "p"}


def check_names(metas: list[TraitMeta]) -> list[str]:
    names = [m.trait for m in metas]
    if bad := [n for n in names if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", n)]:
        raise GenorError(f"Trait names {', '.join(bad)} cannot be lavaan variable names.", code="gsem_bad_trait_name",
                         hint="Genomic SEM refers to traits by name in model syntax: letters, digits and _ only, "
                              "starting with a letter. Reload with another --trait name.")
    if len(set(names)) < len(names):
        raise GenorError(f"Two traits share a name: {', '.join(names)}.", code="gsem_bad_trait_name",
                         hint="Reload one of them with another --trait name.")
    return names


def prevalence(meta: TraitMeta, w: Warnings) -> tuple[float | None, float | None, str | None]:
    """GenomicSEM's sample.prev and population.prev (NA for a quantitative trait) and how sample.prev was chosen.
    GenomicSEM wiki (3. Genome-wide Models): cases / (cases + controls), but 0.5 when N is the sum of effective
    sample sizes."""
    if meta.trait_type != "binary":
        return None, None, None
    if meta.population_prevalence is None or not (meta.n_cases and meta.n_controls):
        raise NeedsUserDecision(
            f"Genomic SEM needs the sample and population prevalence of the binary trait {meta.trait}.",
            question=f"What are the case and control counts and the population prevalence of {meta.trait}? Reload it "
                     "with genor sumstats load ... --n-cases N --n-controls N --population-prevalence P.")
    k, cases, controls = meta.population_prevalence, meta.n_cases, meta.n_controls
    neff = 4 / (1 / cases + 1 / controls)
    if meta.n and abs(meta.n - neff) <= 0.01 * neff:
        return 0.5, k, "N is the effective sample size 4/(1/cases + 1/controls): sample prevalence 0.5"
    if meta.n and abs(meta.n - (cases + controls)) <= 0.01 * (cases + controls):
        return meta.sample_prevalence, k, "N is cases + controls: sample prevalence cases / (cases + controls)"
    w.add("gsem_n_definition_ambiguous", f"{meta.trait}: N ({meta.n:,.0f}) is neither cases + controls "
          f"({cases + controls:,.0f}) nor their effective sample size ({neff:,.0f}). The sample prevalence "
          f"cases / (cases + controls) = {meta.sample_prevalence:.4f} was used. If N is a sum of effective sample "
          "sizes over cohorts, GenomicSEM's guidance is 0.5 instead, and the liability-scale h2 and covariances "
          "here are then off: reload with --n-cases and --n-controls each N/2 (GeNor then records 0.5).",
          "serious", trait=meta.trait)
    return meta.sample_prevalence, k, "ambiguous N: sample prevalence cases / (cases + controls)"


def write_inputs(traits: list[tuple[pd.DataFrame, TraitMeta]], ld: ldsc.LDRef, ref: str, wref: str, work: Path,
                 w: Warnings) -> dict[str, Any]:
    """The job of gsem_ldsc.R: aligned sumstats, LD score directories, prevalences."""
    prev = [prevalence(m, w) for _, m in traits]  # asks before the slow part
    work.mkdir(parents=True, exist_ok=True)
    work = work.resolve()  # the R script reads these paths from its own directory
    munged = [ldsc.munge(d, m, ld, w, m.trait) for d, m in traits]
    # GenomicSEM::ldsc flips a trait's Z only when its A1 differs from the other's, so every file must code the
    # same allele: align each to the first trait that has the SNP (as genor ldsc rg aligns its pair)
    ref_alleles = pd.concat(munged)[["SNP", "A1", "A2"]].drop_duplicates("SNP")
    files = []
    for (_, m), s in zip(traits, munged, strict=True):
        a = ldsc._align(ref_alleles.merge(s.rename(columns={"A1": "A1x", "A2": "A2x", "Z": "Z2"}), on="SNP"))
        files.append(str(work / f"{m.trait}.sumstats.gz"))
        a[["SNP", "A1", "A2", "Z2", "N"]].rename(columns={"Z2": "Z"}).to_csv(files[-1], sep="\t", index=False)
    cojo._ld_dir(ref, work / "ld", refdata.entry(ref).get("column", "L2"), "L2", ".l2.ldscore.gz")
    cojo._ld_dir(wref, work / "wld", "L2", "L2", ".l2.ldscore.gz")
    return {"traits": files, "names": [m.trait for _, m in traits], "ld": str(work / "ld"), "wld": str(work / "wld"),
            "sample_prev": [p[0] for p in prev], "population_prev": [p[1] for p in prev],
            "sample_prev_basis": [p[2] for p in prev]}


def run_r(script: str, job: dict[str, Any], work: Path, what: str) -> None:
    """Write the job file and run the script; R failures become actionable errors built from the log."""
    work = work.resolve()  # R runs in work
    (work / f"{script}.json").write_text(json.dumps(job, indent=1))
    log = work / f"{script}.log"
    with resources.as_file(resources.files("genor.rscripts").joinpath(f"{script}.R")) as r:
        try:
            backends.rscript(r, [str(work / f"{script}.json")], cwd=work, log=log)
        except GenorError as e:
            if e.code != "backend_failed":
                raise
            text = "".join(f.read_text() for f in (log, work / "genomicsem_ldsc.log") if f.exists())
            for k, (code, hint) in R_ERRORS.items():
                if k in text:
                    raise GenorError(f"GenomicSEM {what} stopped: {k}.", code=code, hint=f"{hint} Log: {log}") from e
            raise GenorError(f"GenomicSEM {what} failed in R.", code="gsem_failed",
                             hint=f"{e.hint}\nLog: {log}") from e


def _pairs(names: list[str]) -> list[tuple[int, int]]:
    """GenomicSEM's order of the lower triangle (V's rows): (j, k) for j in traits, k from j on."""
    return [(j, k) for j in range(len(names)) for k in range(j, len(names))]


def read_ldsc(work: Path, names: list[str], job: dict[str, Any], w: Warnings) -> dict[str, Any]:
    """Labelled S, V, I, the h2 and rg tables and the summary, from ldsc.json."""
    j = json.loads((work / "ldsc.json").read_text())
    lab = [f"{names[a]}~~{names[b]}" for a, b in _pairs(names)]
    mat = lambda x, rows=names: pd.DataFrame(np.array(x, dtype=float).reshape(len(rows), -1),  # noqa: E731
                                             index=rows, columns=rows)
    S, icpt, V = mat(j["S"]), mat(j["I"]), mat(j["V"], lab)
    se = dict(zip(lab, np.sqrt(np.diag(V)), strict=True))
    h2 = pd.DataFrame([{
        "trait": n, "h2": S.iloc[i, i], "h2_se": se[f"{n}~~{n}"], "h2_z": S.iloc[i, i] / se[f"{n}~~{n}"],
        "intercept": icpt.iloc[i, i], "scale": "liability" if job["population_prev"][i] is not None else "observed",
        "sample_prevalence": job["sample_prev"][i], "population_prevalence": job["population_prev"][i],
        "sample_prevalence_basis": job["sample_prev_basis"][i]} for i, n in enumerate(names)])
    rows = []
    # GenomicSEM standardises only when every h2 is positive (a failure is caught in run_r)
    std, vstd = (mat(j["S_Stand"]), mat(j["V_Stand"], lab)) if j.get("S_Stand") is not None else (None, None)
    for a, b in (p for p in _pairs(names) if p[0] != p[1]):
        x, y, key = names[a], names[b], f"{names[a]}~~{names[b]}"
        r = {"trait1": x, "trait2": y, "gencov": S.iloc[b, a], "gencov_se": se[key], "cross_trait_intercept": icpt.iloc[b, a]}
        if std is not None:
            rg, rse = float(std.iloc[b, a]), float(np.sqrt(vstd.loc[key, key]))
            r.update(rg=rg, rg_se=rse, rg_z=rg / rse, rg_p=float(2 * stats.norm.sf(abs(rg / rse))))
        rows.append(r)
    rg = pd.DataFrame(rows)
    for _, r in h2.iterrows():
        if r["h2_z"] < H2_Z_MIN:
            w.add("gsem_h2_weak", f"{r['trait']}: h2 z = {r['h2_z']:.1f} < {H2_Z_MIN}. Its genetic covariances, and any "
                  "factor loading on it, will be imprecise; consider leaving it out.", "warning", trait=r["trait"])
    eig = float(np.linalg.eigvalsh(S.to_numpy()).min())
    if eig <= 0:
        w.add("gsem_s_not_positive_definite", f"S is not positive definite (smallest eigenvalue {eig:.3g}). GenomicSEM "
              "smooths it (nearPD) before fitting a model; genor gsem model reports how much that changed it.",
              "warning", min_eigenvalue=eig)
    if len(rg) and (big := rg.loc[rg["cross_trait_intercept"].abs() > OVERLAP_INTERCEPT]).shape[0]:
        w.add("gsem_sample_overlap", "Cross-trait intercepts above 0.1 (" + ", ".join(
              f"{r.trait1}-{r.trait2} {r.cross_trait_intercept:.2f}" for r in big.itertuples()) + ") suggest sample "
              "overlap. Genomic SEM accounts for it through the sampling covariance matrix V; nothing to correct.",
              "info")
    return {"S": S, "V": V, "I": icpt, "h2": h2, "rg": rg, "m": j.get("m"), "min_eigenvalue_S": eig}


# ------------------------------------------------------------------ models


def check_model(model: str, names: list[str]) -> None:
    """Every variable in lavaan syntax is a trait of the ldsc run or a latent factor defined with =~."""
    latent, used = set(), set()
    for line in re.split(r"[\n;]", model):
        line = line.split("#")[0].split("!")[0]
        m = re.match(r"\s*(.+?)\s*(=~|~~|~)\s*(.+)$", line)
        if not m or re.search(r":=|==|<|>", line):  # definitions and constraints name parameters, not variables
            continue
        lhs, op, rhs = m.groups()
        if op == "=~":
            latent.add(lhs.strip())
        for term in [lhs, *rhs.split("+")]:
            v = term.split("*")[-1].strip()  # NA*x, 1*x, label*x
            if v and not re.fullmatch(r"[\d.]+", v):
                used.add(v)
    unknown = sorted(used - latent - set(names))
    if unknown or not used & set(names):
        raise GenorError(f"The model refers to {', '.join(unknown) or 'none of the traits'}: "
                         + ("not a trait of the gsem ldsc run nor a factor defined with =~." if unknown else "."),
                         code="gsem_unknown_names",
                         hint=f"Traits in this ldsc run: {', '.join(names)}. Name latent factors on the left of =~.")


def read_model(work: Path, w: Warnings) -> tuple[pd.DataFrame, dict[str, Any]]:
    """parameters (lhs, op, rhs, est, se, std_est, std_se, [std_all], p), fit and GenomicSEM's messages as warnings."""
    out = json.loads((work / "model.json").read_text())
    par = pd.read_csv(work / "parameters.raw.tsv", sep="\t").rename(columns=PARAM_COLUMNS)
    par["p"] = pd.to_numeric(par["p"].replace("< 5e-300", "0"), errors="coerce")
    for c in ("est", "se", "std_est", "std_se", "std_all"):
        if c in par:
            par[c] = pd.to_numeric(par[c], errors="coerce")
    mf = out["modelfit"][0] if isinstance(out["modelfit"], list) else out["modelfit"]  # a one-row data frame
    fit = {k: mf.get(k) for k in FIT}
    msgs = [*out.get("printed", []), *out.get("warnings", [])]
    text = "\n".join(msgs)
    if any(k in text for k in ("failed to converge", "did not converge", "has NOT converged")):
        w.add("gsem_not_converged", "The model did not converge; estimates are not trustworthy. GenomicSEM said: "
              + _first(msgs, "converge"), "serious")
    if "lower bound of 0 on residual variances" in text:
        w.add("gsem_residual_bound", "The model first failed to converge; GenomicSEM refitted it with residual "
              "variances bounded at 0. Check for a residual variance at 0 (a Heywood case).", "warning")
    if "S matrix was smoothed" in text:
        big = "greater than .025" in text
        w.add("gsem_s_smoothed", "GenomicSEM smoothed S to the nearest positive definite matrix before fitting: "
              + _first(msgs, "S matrix was smoothed"), "serious" if big else "warning")
    if "V matrix was smoothed" in text:
        w.add("gsem_v_smoothed", "GenomicSEM smoothed V before fitting: " + _first(msgs, "V matrix was smoothed"),
              "warning")
    obs = par[(par["op"] == "~~") & (par["lhs"] == par["rhs"])]
    heywood = sorted(set(obs.loc[obs["est"] < 0, "lhs"]) | set(par.loc[(par["op"] == "=~")
                                                                      & (par["std_est"].abs() > 1), "rhs"]))
    if heywood or "negative residual variances" in text:
        w.add("gsem_heywood", f"Heywood case: negative residual variance or standardised loading above 1 for "
              f"{', '.join(heywood) or 'a trait'}. The solution is improper; the model is probably misspecified "
              "or a trait is weakly powered.", "serious", traits=heywood)
    other = [x for x in out.get("warnings", []) if not any(k in x for k in (
        "converge", "smooth", "greater than .025", "CFI estimates below 0", "negative residual"))]
    if other:
        w.add("gsem_lavaan_warning", "GenomicSEM/lavaan warned: " + " | ".join(dict.fromkeys(other)), "warning")
    if fit["df"] == 0:
        w.add("gsem_saturated", "The model is saturated (df = 0): it fits perfectly by construction, so chi-square, "
              "CFI and SRMR say nothing about fit.", "info")
    return par, fit


def _first(msgs: list[str], key: str) -> str:
    return next((x.strip().strip('"').removeprefix('[1] "') for x in msgs if key in x), "")
