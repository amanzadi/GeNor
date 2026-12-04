# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""GCTA-COJO stepwise selection (Yang et al. 2012) and mtCOJO (Zhu et al. 2018).

GeNor writes the trait as a GCTA ``.ma`` file, runs the pinned ``gcta64`` against the 1000 Genomes panel and parses
the result. COJO runs once per chromosome with a genome-wide significant variant (``--bfile`` of that chromosome, or
``--chr`` on a whole-genome fileset); mtCOJO needs every autosome, so it gets ``--mbfile`` (or ``--bfile``).
Effects are passed as they are stored: log odds ratios for binary traits, no transformation.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from genor import backends, refdata
from genor.errors import GenorError, NeedsUserDecision, Warnings
from genor.guards import check_ancestry, check_build
from genor.methods import ldsc
from genor.methods.clump import AUTOSOMES, panel_ancestry, panel_for
from genor.methods.coloc import parse_region
from genor.sumstats.load import TraitMeta

JMA = {"Chr": "chromosome", "SNP": "variant_id", "bp": "base_pair_location", "refA": "effect_allele",
       "freq": "effect_allele_frequency", "b": "beta", "se": "standard_error", "p": "p_value", "n": "n"}
CMA = {"SNP": "variant_id", "A1": "effect_allele", "A2": "other_allele", "freq": "effect_allele_frequency",
       "b": "beta", "se": "standard_error", "p": "p_value", "N": "n"}
# GCTA log text -> (code, hint) for the failures a user can act on
MT_ERRORS = {
    "too many SNPs that have large difference in allele frequency": (
        "mtcojo_freq_mismatch", "GCTA stopped: over 5% of SNPs differ in allele frequency between the GWAS and the "
        "LD panel. Check that frequencies are those of the effect allele and that the GWAS and panel share an ancestry."),
    "no SNP is retained": ("mtcojo_no_shared_snps", "No SNP survived GCTA's filters; check that variant IDs are rsIDs "
                           "present in the panel and that the traits share variants."),
    "no SNP in common between the summary data and the LD score": (
        "mtcojo_no_shared_snps", "No SNP is shared between the traits and the LD scores (HapMap3 rsIDs)."),
    "not enough SNPs to perform": ("mtcojo_ldsc_failed", "GCTA could not run LD score regression on these traits "
                                   "(mean chi-square above 10, or too few SNPs). It needs polygenic, genome-wide data."),
    "negative SNP heritability": ("mtcojo_negative_h2", "LD score regression gave a negative SNP heritability for a "
                                  "trait; mtCOJO cannot run. The trait is probably too weakly powered."),
}


# ------------------------------------------------------------------ .ma


def write_ma(df: pd.DataFrame, meta: TraitMeta, path: Path, w: Warnings) -> dict[str, Any]:
    """Write ``SNP A1 A2 freq b se p n``. A1 is the effect allele, b is beta (log odds for binary traits)."""
    if not {"beta", "standard_error"} <= set(df.columns):
        raise GenorError(f"{meta.trait} has no beta/standard_error columns.", code="cojo_needs_beta_se",
                         hint="COJO needs effect sizes with standard errors. Reload the GWAS from a file that has "
                              "them (a Z/P-only trait cannot be used).")
    if "effect_allele_frequency" not in df or not df["effect_allele_frequency"].notna().any():
        raise GenorError(f"{meta.trait} has no effect allele frequencies.", code="cojo_needs_frequency",
                         hint="GCTA needs the frequency of the effect allele for every variant and GeNor does not "
                              "invent it. Reload the GWAS from a file with a frequency column.")
    if "n" in df and df["n"].notna().any():
        n = df["n"]
    elif meta.n:
        n = pd.Series(meta.n, index=df.index)
    else:
        raise GenorError(f"GCTA needs the GWAS sample size for {meta.trait}; none is recorded.", code="n_required",
                         hint="Ask the user for N (do not guess), then reload with "
                              "genor sumstats load ... --n N (or --n-cases/--n-controls).")
    ma = pd.DataFrame({"SNP": df["variant_id"].astype(str), "A1": df["effect_allele"].astype(str).str.upper(),
                       "A2": df["other_allele"].astype(str).str.upper(), "freq": df["effect_allele_frequency"],
                       "b": df["beta"], "se": df["standard_error"], "p": df["p_value"], "n": n})
    ma = ma.dropna(subset=["SNP", "A1", "A2", "b", "se", "p"])
    ma = ma[ma["se"] > 0].drop_duplicates("SNP")
    bad = int(ma[["freq", "n"]].isna().any(axis=1).sum())
    if bad:
        w.add("cojo_variants_without_frequency_or_n", f"{meta.trait}: {bad} variants lack an allele frequency or "
              "sample size and were left out of the GCTA input.", "warning", n_variants=bad)
        ma = ma.dropna(subset=["freq", "n"])
    if ma.empty:
        raise GenorError(f"No usable variants for GCTA in {meta.trait}.", code="cojo_no_variants")
    ma.to_csv(path, sep="\t", index=False, float_format="%.8g")
    return {"n_variants": int(len(ma))}


def _need_rsid(df: pd.DataFrame, meta: TraitMeta) -> None:
    if "variant_id" not in df or not df["variant_id"].astype(str).str.startswith("rs").any():
        raise GenorError(f"GCTA matches variants to the 1000G panel by rsID; {meta.trait} has none.",
                         code="cojo_needs_rsid", hint="Add rsIDs to the trait (reload with an rsID column).")


def _panel(meta: TraitMeta, panel: str | None) -> tuple[str, str, bool, str]:
    """Panel name, population, whole-genome fileset?, and the fileset prefix, after the ancestry and build checks."""
    panel = panel_for(meta, panel)
    e = refdata.entry(panel)
    anc = panel_ancestry(e, meta.ancestry)
    check_ancestry(meta.ancestry, anc, f"the LD panel '{panel}'")
    check_build(meta.build, e["build"], f"the LD panel '{panel}'")
    single = bool(e.get("panels"))
    return panel, anc, single, refdata.plink_prefix(panel, anc if single else None)


def _n_bad(out: Path) -> int:
    """Number of SNPs GCTA listed in ``<out>.freq.badsnps`` (allele frequency differs from the panel)."""
    f = Path(f"{out}.freq.badsnps")
    return len(f.read_text().split()) if f.exists() else 0


# ------------------------------------------------------------------ COJO


def run_cojo(df: pd.DataFrame, meta: TraitMeta, work: Path, w: Warnings, *, p: float, wind_kb: int,
             collinear: float, panel: str | None, region: str | None) -> tuple[pd.DataFrame, dict[str, Any]]:
    pname, anc, single, prefix = _panel(meta, panel)
    _need_rsid(df, meta)
    exe = backends.require("gcta")
    if region:
        c, a, b = parse_region(region)
        df = df[(df["chromosome"].astype(str) == c) & df["base_pair_location"].between(a, b)]
    work.mkdir(parents=True, exist_ok=True)
    ma = work / "gwas.ma"
    ma_info = write_ma(df, meta, ma, w)
    w.add("cojo_small_reference", f"COJO estimates joint effects from the LD of the reference panel ('{pname}', a few "
          "hundred samples per population). The COJO authors recommend a reference of several thousand samples, so "
          "the joint effects and p-values here are approximate, and weak secondary signals may be missed or spurious.",
          "serious")
    sig = df[df["p_value"] < p]
    frames, bad, skipped, no_snps = [], 0, 0, []
    for c, g in sig.groupby(sig["chromosome"].astype(str)):
        bfile = prefix if single else f"{prefix}{c}"
        if not Path(f"{bfile}.bed").exists() or (single and c not in AUTOSOMES):
            skipped += len(g)
            continue
        out = work / f"cojo.{c}"
        log = work / f"gcta.{c}.log"
        try:
            backends.run("gcta", ["--bfile", bfile, *(["--chr", c] if single else []), "--cojo-file", str(ma),
                                  "--cojo-slct", "--cojo-p", str(p), "--cojo-wind", str(wind_kb),
                                  "--cojo-collinear", str(collinear), "--out", str(out)], log=log)
        except GenorError:
            if "no snp" not in (log.read_text().lower() if log.exists() else ""):
                raise
            no_snps.append(c)
            continue
        bad += _n_bad(out)
        if Path(f"{out}.jma.cojo").exists():  # absent when no variant is selected
            j = pd.read_csv(f"{out}.jma.cojo", sep="\t", index_col=False)
            if len(j):
                frames.append(j)
    if skipped:
        w.add("chromosome_not_in_panel", f"{skipped} genome-wide significant variants on chromosomes without panel "
              "files (e.g. X) were skipped.", "info")
    if no_snps:
        w.add("cojo_chromosome_no_shared_snps", f"GCTA found no SNP shared by the GWAS and the panel on "
              f"chromosome(s) {', '.join(no_snps)}.", "warning")
    if bad:
        w.add("cojo_freq_mismatch", f"GCTA excluded {bad} SNPs whose allele frequency differs from the panel "
              "(listed in the *.freq.badsnps files in the work directory).", "warning", n_snps=bad)
    cols = [*JMA.values(), "freq_geno", "bJ", "bJ_se", "pJ", "LD_r"]
    res = pd.concat(frames, ignore_index=True).rename(columns=JMA) if frames else pd.DataFrame(columns=cols)
    if len(res) and "other_allele" in df:
        res.insert(4, "other_allele", res["variant_id"].map(df.drop_duplicates("variant_id").set_index("variant_id")["other_allele"]))
    info = {"panel": pname, "panel_population": anc, "gcta": str(exe), "p": p, "window_kb": wind_kb,
            "collinear": collinear, "region": region, "ma": ma_info, "n_candidates": int(len(sig)),
            "n_signals": int(len(res)), "n_chromosomes_with_signals": int(res["chromosome"].nunique())}
    if not len(sig):
        w.add("cojo_no_significant_variants", f"No variant has p < {p:g}; nothing to select from.", "warning")
    return res, info


# ------------------------------------------------------------------ mtCOJO


def _ld_dir(name: str, dest: Path, column: str, col: str, suffix: str = ".l2.ldscore") -> None:
    """``<dir>/<chr><suffix>`` (CHR, SNP, BP, ``col``) with the matching ``<chr>.l2.M_5_50``, the layout GCTA and
    GenomicSEM read: the all-SNP ``column`` of the refdata set, and its M alone when the set has several."""
    pre = refdata.ldscore_prefix(name)
    d = ldsc._read_prefix(pre, {column: "L2"})
    annot = [c for c in pd.read_csv(f"{pre}1.l2.ldscore.gz", sep="\t", nrows=0).columns
             if c not in ("CHR", "SNP", "BP", "CM", "MAF")]
    dest.mkdir(parents=True, exist_ok=True)
    for c, g in d.groupby("CHR"):
        g.rename(columns={"L2": col}).to_csv(dest / f"{c}{suffix}", sep="\t", index=False)
        m = Path(f"{pre}{c}.l2.M_5_50")
        if m.exists():
            (dest / f"{c}.l2.M_5_50").write_text(m.read_text().split()[annot.index(column)] + "\n")


def mtcojo_refs(ancestry: str | None, what: str = "mtCOJO") -> tuple[str, str]:
    """The LD scores for mtCOJO and Genomic SEM: EUR and EAS only. GCTA and GenomicSEM read per-chromosome files,
    and the Pan-UKB scores for AFR, AMR and SAS are one genome-wide file without per-chromosome M_5_50."""
    ref, wref = ldsc.refs_for(ancestry)
    if refdata.entry(ref).get("panels"):
        raise GenorError(f"{what} has no LD scores for {ancestry}-ancestry GWAS in GeNor (EUR and EAS only).",
                         code="no_ldscores_for_ancestry",
                         hint=f"{what} needs per-chromosome LD scores; GeNor's AFR, AMR and SAS scores (Pan-UKB) are "
                              "genome-wide files. Do not substitute another ancestry.")
    return ref, wref


def _prevalence(meta: TraitMeta) -> list[str]:
    if meta.trait_type != "binary":
        return []
    if meta.sample_prevalence is None or meta.population_prevalence is None:
        raise NeedsUserDecision(
            f"mtCOJO needs the sample and population prevalence of the binary trait {meta.trait}.",
            question=f"What are the case and control counts and the population prevalence of {meta.trait}? Reload it "
                     "with genor sumstats load ... --n-cases N --n-controls N --population-prevalence P.")
    return [f"{meta.sample_prevalence:.8g}", f"{meta.population_prevalence:.8g}"]


def run_mtcojo(target: tuple[pd.DataFrame, TraitMeta], covars: list[tuple[pd.DataFrame, TraitMeta]], work: Path,
               w: Warnings, *, gwas_thresh: float, clump_r2: float,
               panel: str | None) -> tuple[pd.DataFrame, dict[str, Any]]:
    (tdf, tm) = target
    ref, wref = mtcojo_refs(tm.ancestry)
    pname, anc, single, prefix = _panel(tm, panel)  # also settles the target's build and ancestry
    for _, m in covars:
        check_build(m.build, tm.build, f"the target trait {tm.trait}")
        check_ancestry(m.ancestry, tm.ancestry, f"the target trait {tm.trait}")
    for r in (ref, wref):
        check_build(tm.build, refdata.entry(r)["build"], f"the LD scores '{r}'")
    lines = [[tm.trait, *_prevalence(tm)], *([m.trait, *_prevalence(m)] for _, m in covars)]
    for d, m in [target, *covars]:
        _need_rsid(d, m)
    exe = backends.require("gcta")
    work.mkdir(parents=True, exist_ok=True)
    infos = {}
    for (d, m), line in zip([target, *covars], lines, strict=True):
        f = work / f"{m.trait}.ma"
        infos[m.trait] = write_ma(d, m, f, w)
        line.insert(1, str(f))
    (work / "mtcojo.list").write_text("\n".join(" ".join(x) for x in lines) + "\n")
    _ld_dir(ref, work / "ref_ld", refdata.entry(ref).get("column", "L2"), "L2")
    _ld_dir(wref, work / "w_ld", "L2", "L2")
    if single:
        ld = ["--bfile", prefix]
    else:
        (work / "mbfile.txt").write_text("".join(f"{prefix}{c}\n" for c in range(1, 23) if Path(f"{prefix}{c}.bed").exists()))
        ld = ["--mbfile", str(work / "mbfile.txt")]
    w.add("cojo_small_reference", f"mtCOJO checks allele frequencies and clumps the instruments against the panel "
          f"('{pname}', a few hundred samples per population), far fewer than the several thousand the GCTA authors "
          "recommend; the instrument selection and the adjusted effects are approximate.", "serious")
    out, log = work / "mtcojo", work / "gcta.log"
    try:
        backends.run("gcta", [*ld, "--mtcojo-file", str(work / "mtcojo.list"), "--ref-ld-chr", str(work / "ref_ld"),
                              "--w-ld-chr", str(work / "w_ld"), "--gwas-thresh", str(gwas_thresh),
                              "--clump-r2", str(clump_r2), "--out", str(out)], log=log)
    except GenorError as e:
        text = log.read_text() if log.exists() else ""
        for k, (code, hint) in MT_ERRORS.items():
            if k in text:
                raise GenorError(f"GCTA mtCOJO stopped: {k}.", code=code, hint=f"{hint} Log: {log}") from e
        raise
    text = log.read_text()
    bad = _n_bad(out)
    if bad:
        w.add("cojo_freq_mismatch", f"GCTA excluded {bad} SNPs whose allele frequency differs from the panel "
              f"(listed in {out}.freq.badsnps).", "warning", n_snps=bad)
    cma = Path(f"{out}.mtcojo.cma")
    if not cma.exists():
        raise GenorError("GCTA wrote no mtCOJO result.", code="mtcojo_no_output", hint=f"See {log}")
    res = pd.read_csv(cma, sep="\t", index_col=False).rename(columns=CMA)  # rows end in a tab
    pos = tdf.drop_duplicates("variant_id").set_index("variant_id")[["chromosome", "base_pair_location"]]
    res = res.join(pos, on="variant_id")
    res = res[["variant_id", "chromosome", "base_pair_location", *[c for c in res if c not in
                                                                  ("variant_id", "chromosome", "base_pair_location")]]]
    num = r"(-?(?:[\d.]+(?:e[-+]?\d+)?|nan))"
    gsmr = []
    for i, (_, m) in enumerate(covars, 1):
        if hit := re.search(rf"GSMR analysis for covariate #{i} \(.*\) \.\.\.\n(?:.*\n)*?bxy {num} {num}\n", text):
            gsmr.append({"covariate": m.trait, "bxy": float(hit[1]), "bxy_se": float(hit[2])})
    if np.isnan([g["bxy"] for g in gsmr]).any() or res["bC"].isna().all():
        raise GenorError("mtCOJO could not estimate the effect of a covariate on the target: GSMR needs at least 10 "
                         f"instruments (SNPs with p < {gwas_thresh:g} in both traits after clumping) and GCTA then "
                         "returns no adjusted effects.", code="mtcojo_few_instruments",
                         hint="Check that the traits are well-powered and share variants. --gwas-thresh weakens the "
                              f"instruments if raised (now {gwas_thresh:g}): only with the user's agreement. "
                              f"Log: {log}")
    if "We will use LD score regression to estimate bxy" in text:
        w.add("mtcojo_ldsc_bxy", "GSMR had too few instruments for a covariate; GCTA estimated its effect on the "
              "target from the LD score regression genetic correlation instead.", "serious")
    info = {"panel": pname, "panel_population": anc, "ld_scores": ref, "ld_weights": wref, "gcta": str(exe),
            "gwas_thresh": gwas_thresh, "clump_r2": clump_r2, "n_snps": int(len(res)), "gsmr": gsmr,
            "n_covariates": len(covars), "inputs": infos,
            "n_significant_bC": int((res["bC_pval"] < 5e-8).sum())}
    return res, info
