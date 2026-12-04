# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""LD score regression: SNP heritability, genetic correlation, partitioned h2 and cell types.

Data handling mirrors ``munge_sumstats.py`` + ``ldsc.py --h2/--rg/--h2-cts`` (with
``--overlap-annot --frqfile-chr`` for partitioned h2) from the reference implementation; the
regression itself is the vendored LDSC code in ``genor.methods._ldsc``. Defaults: 200 jackknife
blocks, two-step estimator with cutoff 30 for single-annotation models; with several annotations
no two-step, the original's ``old_weights`` and chi2 < max(0.001 * max N, 80); HapMap3 SNPs, MHC
excluded via the weights.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from genor import refdata
from genor.errors import GenorError, Warnings
from genor.guards import check_ancestry
from genor.methods._ldsc import regressions as reg
from genor.sumstats.load import TraitMeta
from genor.sumstats.qc import is_palindromic, is_snv

DEFAULT_REF = "ldsc-ldscores-eur"
DEFAULT_W = "ldsc-weights-eur"
# GWAS ancestry -> (LD scores, regression weights) and the `genor setup` component that installs them.
# An ancestry missing here has no LD scores in GeNor: refuse, never fall back to EUR.
# AFR, AMR, SAS: Pan-UKB in-sample UK Biobank LD scores, one file per population serving as scores and weights.
REFS = {"EUR": (DEFAULT_REF, DEFAULT_W, "ldsc"), "EAS": ("ldsc-ldscores-eas", "ldsc-weights-eas", "ldsc-eas"),
        **{a: ("ldsc-panukb", "ldsc-panukb", f"ldsc-{a.lower()}") for a in ("AFR", "AMR", "SAS")}}
PANUKB = {"SAS": "CSA"}  # Pan-UKB population used for a GWAS ancestry when the names differ (a proxy)
# S-LDSC (partitioned h2, LDSC-SEG): EUR only, the only panel with 1000G frequency files on Zenodo
BASELINE_LD, FRQ, BASELINE = "ldsc-baselineld-eur", "ldsc-frq-eur", "ldsc-baseline-eur"


@dataclass
class LDRef:
    ref_ld: pd.DataFrame  # SNP, CHR, BP, L2 (or one LD score column per annotation)
    w_ld: pd.DataFrame  # SNP, w
    M: Any  # float, or the (1, n_annot) M_5_50 row for an annotated set
    ancestry: str
    build: str


def _files(prefix: str, suffix: str) -> list[Path]:
    """``<prefix><chr><suffix>`` for chromosomes 1-22, or one genome-wide ``<prefix><suffix>`` (Pan-UKB)."""
    one = Path(f"{prefix}{suffix}")
    return [one] if one.exists() else [Path(f"{prefix}{c}{suffix}") for c in range(1, 23)]


def _read_prefix(prefix: str, cols: dict[str, str] | None = None) -> pd.DataFrame:
    """LD scores: SNP, CHR, BP and the columns in ``cols`` ({file column: name}),
    or every LD score column (one per annotation) when ``cols`` is None."""
    parts = []
    for f in _files(prefix, ".l2.ldscore.gz"):
        if not f.exists():
            raise GenorError(f"Missing LD score file {f}", code="refdata_corrupt")
        d = pd.read_csv(f, sep="\t", usecols=None if cols is None else ["CHR", "SNP", "BP", *cols])
        parts.append(d.rename(columns=cols or {}))
    return pd.concat(parts, ignore_index=True).drop_duplicates("SNP")  # as ldsc.py's parse.ldscore


def _read_m(prefix: str) -> np.ndarray:
    """M_5_50 per LD score column, summed over chromosomes, as a (1, n_annot) row."""
    total = 0.0
    for f in _files(prefix, ".l2.M_5_50"):
        if not f.exists():
            raise GenorError(f"Missing {f} (M_5_50).", code="refdata_no_m",
                             hint="Use an LD score set that ships M_5_50 files.")
        total = total + np.array(f.read_text().split(), dtype=float)
    return np.atleast_1d(total).reshape(1, -1)


def refs_for(ancestry: str | None) -> tuple[str, str]:
    """The LD scores and weights matching the GWAS ancestry, or an actionable refusal."""
    if ancestry in REFS:
        return REFS[ancestry][:2]
    if ancestry in (None, "UNKNOWN", "multi"):
        check_ancestry(ancestry, "EUR", "the default LD score reference (1000G EUR)")  # asks the user
    have = ", ".join(f"{a} (genor setup {c})" for a, (_, _, c) in REFS.items())
    raise GenorError(f"GeNor has no LD scores for {ancestry}-ancestry GWAS.", code="no_ldscores_for_ancestry",
                     hint=f"LD scores must come from the GWAS population. Available: {have}. Do not substitute "
                          "another ancestry; pass --ref/--w only with LD scores the user supplies for this population.")


def _prefix(name: str, ancestry: str | None) -> str:
    # a multi-population set (Pan-UKB) is read for the GWAS ancestry
    return refdata.ldscore_prefix(name, PANUKB.get(ancestry, ancestry) if refdata.entry(name).get("panels") else None)


def load_reference(ref: str = DEFAULT_REF, w: str = DEFAULT_W, ancestry: str | None = None) -> LDRef:
    """``ancestry`` picks the population of a multi-population set (Pan-UKB); the LDRef then carries it."""
    e, rp = refdata.entry(ref), _prefix(ref, ancestry)
    # baseline-model archives carry the all-SNP LD score as their `baseL2` column
    ref_ld = _read_prefix(rp, {e.get("column", "L2"): "L2"})
    return LDRef(ref_ld, _read_w(w, ancestry), float(_read_m(rp)[0, 0]),
                 ancestry if e.get("panels") else e["ancestry"], e["build"])


def _read_w(w: str, ancestry: str | None = None) -> pd.DataFrame:
    return _read_prefix(_prefix(w, ancestry), {"L2": "w"})[["SNP", "w"]]


def load_annotated(ref: str, w: str = DEFAULT_W) -> LDRef:
    """An S-LDSC LD score set: every annotation column and its M_5_50."""
    rp, e = refdata.ldscore_prefix(ref), refdata.entry(ref)
    return LDRef(_read_prefix(rp), _read_w(w), _read_m(rp), e["ancestry"], e["build"])


def overlap_matrix(annot_prefix: str, frq_prefix: str) -> tuple[np.ndarray, int]:
    """X'X of the annotation matrix over the SNPs with 0.05 < MAF < 0.95, and their number (M_tot), as
    ``--overlap-annot --frqfile-chr`` computes them. .annot and .frq rows match by position, as there.
    Read in chunks: the .annot files hold ~10M SNPs x 97 annotations."""
    xtx, m_tot = 0.0, 0
    for c in range(1, 23):
        err = GenorError(f"Chromosome {c}: the .annot and .frq files list different numbers of SNPs.",
                         code="refdata_corrupt",
                         hint=f"Remove and fetch again: genor refdata remove {BASELINE_LD}; genor refdata remove {FRQ}.")
        frq = pd.read_csv(f"{frq_prefix}{c}.frq", sep=r"\s+", usecols=["MAF"])["MAF"].to_numpy()
        keep, i = (frq > 0.05) & (frq < 0.95), 0
        for a in pd.read_csv(f"{annot_prefix}{c}.annot.gz", sep="\t", chunksize=250_000):
            k = keep[i:i + len(a)]
            if len(k) < len(a):
                raise err
            x = a.drop(columns=["CHR", "BP", "SNP", "CM"], errors="ignore").to_numpy(float)[k]
            xtx, i, m_tot = xtx + x.T @ x, i + len(a), m_tot + len(x)
        if i != len(keep):
            raise err
    return np.asarray(xtx), m_tot


def require_eur(ancestry: str | None, what: str) -> None:
    if ancestry in (None, "UNKNOWN", "multi"):
        check_ancestry(ancestry, "EUR", f"the {what} LD scores (1000G EUR)")  # asks the user
    if ancestry != "EUR":
        raise GenorError(f"{what} runs only for European-ancestry GWAS in GeNor; this trait is {ancestry}.",
                         code="sldsc_eur_only",
                         hint="S-LDSC needs annotation LD scores from the GWAS population. GeNor installs them "
                              "for EUR only: the public 1000G set it uses (Zenodo 10515792) has the allele-frequency "
                              "files partitioned h2 needs only for EUR. Do not substitute EUR LD scores; report that "
                              "this analysis cannot run for this trait.")


def munge(df: pd.DataFrame, meta: TraitMeta, ld: LDRef, w: Warnings, label: str) -> pd.DataFrame:
    """Reduce a GeNor table to LDSC's SNP/A1/A2/Z/N with munge_sumstats.py's filters."""
    d = df.copy()
    if "n" not in d or d["n"].isna().all():
        raise GenorError(f"{label}: no sample size; LDSC needs N.", code="n_missing",
                         hint="Reload with --n (or --n-cases/--n-controls).")
    if "variant_id" in d and d["variant_id"].astype(str).str.startswith("rs").mean() > 0.5:
        d["SNP"] = d["variant_id"].astype(str)
    elif meta.build == ld.build and "chromosome" in d:
        key = ld.ref_ld.assign(k=ld.ref_ld["CHR"].astype(str) + ":" + ld.ref_ld["BP"].astype(str))
        k = d["chromosome"].astype(str) + ":" + d["base_pair_location"].astype("Int64").astype(str)
        d["SNP"] = k.map(dict(zip(key["k"], key["SNP"], strict=True)))
        w.add("rsid_from_position", f"{label}: rsIDs assigned from {ld.build} positions.", "info")
    else:
        raise GenorError(f"{label}: no rsIDs and positions are not {ld.build}.",
                         code="cannot_match_ldscores",
                         hint=f"Lift over to {ld.build} (genor sumstats liftover) or provide rsIDs.")
    a1, a2 = d["effect_allele"], d["other_allele"]
    keep = is_snv(a1, a2) & ~is_palindromic(a1, a2) & d["z"].notna() & d["SNP"].notna() & d["n"].notna()
    if "info" in d and d["info"].notna().any():
        keep &= ~(d["info"] < 0.9)
    if "effect_allele_frequency" in d and d["effect_allele_frequency"].notna().any():
        f = d["effect_allele_frequency"]
        keep &= ~(np.minimum(f, 1 - f) <= 0.01)
    d = d[keep]
    # munge_sumstats: drop SNPs with N < 90th percentile / 1.5
    n90 = d["n"].quantile(0.9)
    low_n = d["n"] < n90 / 1.5
    if low_n.any():
        w.add("ldsc_low_n_removed", f"{label}: {int(low_n.sum())} SNPs with N < N90/1.5 removed "
              "(munge_sumstats default).", "info")
    d = d[~low_n].drop_duplicates("SNP")
    out = pd.DataFrame({"SNP": d["SNP"], "A1": a1.loc[d.index], "A2": a2.loc[d.index],
                        "Z": d["z"], "N": d["n"]})
    return out


def _merge(ss: pd.DataFrame, ld: LDRef) -> pd.DataFrame:
    # reference-panel order, as ldsc.py does: jackknife blocks are contiguous in this order
    m = ld.ref_ld.drop(columns=["CHR", "BP"]).merge(ss, on="SNP").merge(ld.w_ld, on="SNP")
    return m.reset_index(drop=True)


def _hsq_dict(h: reg.Hsq, n_snp: int, P: float | None, K: float | None) -> dict[str, Any]:
    tot, se = float(np.ravel(h.tot)[0]), float(np.ravel(h.tot_se)[0])
    out: dict[str, Any] = {
        "h2_observed": tot, "h2_observed_se": se,
        "h2_z": tot / se if se > 0 else None,
        "intercept": float(np.ravel(h.intercept)[0]),
        "intercept_se": float(np.ravel(h.intercept_se)[0]) if h.intercept_se != "NA" else None,
        "lambda_gc": float(h.lambda_gc), "mean_chi2": float(h.mean_chisq),
        "n_snps": int(n_snp),
    }
    if h.mean_chisq > 1:
        out["ratio"] = float(np.ravel(h.ratio)[0])
        out["ratio_se"] = float(np.ravel(h.ratio_se)[0])
    if P is not None and K is not None:
        c = reg.h2_obs_to_liab(1, P, K)
        out["h2_liability"] = tot * c
        out["h2_liability_se"] = se * c
        out["sample_prevalence"] = P
        out["population_prevalence"] = K
    return out


def _interpret_h2(res: dict[str, Any], label: str, w: Warnings) -> None:
    if res["mean_chi2"] < 1.02:
        w.add("ldsc_low_chi2", f"{label}: mean chi2 = {res['mean_chi2']:.3f} < 1.02. LDSC is "
              "unreliable at this signal level (too little polygenic signal or N too small).", "serious")
    if res.get("h2_z") is not None and res["h2_z"] < 4:
        w.add("ldsc_h2_weak", f"{label}: h2 z-score {res['h2_z']:.1f} < 4. Genetic correlations "
              "with this trait will be imprecise and hard to interpret.", "warning")
    if res["intercept"] > 1.1:
        w.add("ldsc_intercept_high", f"{label}: LDSC intercept {res['intercept']:.3f}. Suggests "
              "confounding (stratification, cryptic relatedness) or misspecified N.", "serious")
    if res["intercept"] < 0.95:
        w.add("ldsc_intercept_low", f"{label}: intercept {res['intercept']:.3f} < 1: sumstats may "
              "be GC-corrected already.", "warning")


def _two_step(n_annot: int, intercept: float | None) -> int | None:
    return 30 if n_annot == 1 and intercept is None else None


def h2(df: pd.DataFrame, meta: TraitMeta, ld: LDRef, w: Warnings, *, n_blocks: int = 200,
       intercept: float | None = None, pop_prev: float | None = None) -> dict[str, Any]:
    check_ancestry(meta.ancestry, ld.ancestry, "the LD score reference")
    ss = _merge(munge(df, meta, ld, w, meta.trait), ld)
    if len(ss) < 200_000:
        w.add("ldsc_few_snps", f"{meta.trait}: only {len(ss)} SNPs overlap the LD scores (LDSC "
              "expects ~1M HapMap3 SNPs); standard errors will be larger.", "warning")
    n = len(ss)
    s = lambda x: np.asarray(x, dtype=float).reshape((n, 1))  # noqa: E731
    h = reg.Hsq(s(ss["Z"] ** 2), s(ss["L2"]), s(ss["w"]), s(ss["N"]), np.array([[ld.M]]),
                n_blocks=min(n, n_blocks), intercept=intercept, twostep=_two_step(1, intercept))
    P = meta.sample_prevalence
    K = pop_prev if pop_prev is not None else meta.population_prevalence
    res = _hsq_dict(h, n, P, K)
    _interpret_h2(res, meta.trait, w)
    return res


def _annotated(df: pd.DataFrame, meta: TraitMeta, ld: LDRef, w: Warnings, n_blocks: int):
    """Merged sumstats with ldsc.py's multi-annotation chi2 cap applied, the annotation names, jackknife blocks."""
    ss = _merge(munge(df, meta, ld, w, meta.trait), ld)
    if len(ss) < 200_000:
        w.add("ldsc_few_snps", f"{meta.trait}: only {len(ss)} SNPs overlap the LD scores (LDSC "
              "expects ~1M HapMap3 SNPs); standard errors will be larger.", "warning")
    names = [c for c in ld.ref_ld.columns if c not in ("SNP", "CHR", "BP")]
    return ss[ss["Z"] ** 2 < max(0.001 * ss["N"].max(), 80)], names, min(len(ss), n_blocks)


def _hsq_multi(ss: pd.DataFrame, x: np.ndarray, M: np.ndarray, n_blocks: int) -> reg.Hsq:
    s = lambda c: ss[c].to_numpy(float).reshape(-1, 1)  # noqa: E731
    return reg.Hsq(s("Z") ** 2, x, s("w"), s("N"), M, n_blocks=n_blocks, twostep=None, old_weights=True)


def partitioned(df: pd.DataFrame, meta: TraitMeta, ld: LDRef, overlap: np.ndarray, m_tot: int, w: Warnings,
                *, n_blocks: int = 200, pop_prev: float | None = None) -> tuple[pd.DataFrame, dict[str, Any]]:
    """ldsc.py --h2 --overlap-annot --frqfile-chr --print-coefficients: the per-category table and total h2."""
    check_ancestry(meta.ancestry, ld.ancestry, "the baselineLD LD scores")
    ss, names, n_blocks = _annotated(df, meta, ld, w, n_blocks)
    h = _hsq_multi(ss, ss[names].to_numpy(float), ld.M, n_blocks)
    tab = h._overlap_output(names, overlap, ld.M, m_tot, True)
    tab["Category"] = [c.removesuffix("L2") for c in names]
    tab["Enrichment_p"] = pd.to_numeric(tab["Enrichment_p"], errors="coerce")  # 'NA' for `base`
    K = pop_prev if pop_prev is not None else meta.population_prevalence
    res = _hsq_dict(h, len(ss), meta.sample_prevalence, K)
    _interpret_h2(res, meta.trait, w)
    if res["h2_observed"] <= 0:
        w.add("ldsc_partitioned_h2_nonpositive", f"{meta.trait}: total h2 = {res['h2_observed']:.4f} <= 0. "
              "Proportions of h2 and enrichments are not meaningful; only the coefficient z-scores can be read.",
              "serious")
    neg = int((tab["Enrichment"] < 0).sum())
    if neg:
        w.add("ldsc_negative_enrichment", f"{meta.trait}: {neg} categories have a negative enrichment estimate. "
              "This is sampling noise (h2 cannot be negative); read those as no evidence of enrichment.", "info")
    return tab, res


def cts(df: pd.DataFrame, meta: TraitMeta, ld: LDRef, ldcts: Path, w: Warnings,
        *, n_blocks: int = 200) -> pd.DataFrame:
    """ldsc.py --h2-cts: per line of ``ldcts`` ("name  cell_type_prefix,control_prefix"), regress on the
    cell-type LD scores plus the baseline and report the first coefficient with a one-sided p."""
    check_ancestry(meta.ancestry, ld.ancestry, "the baseline LD scores")
    ss, names, n_blocks = _annotated(df, meta, ld, w, n_blocks)
    base = ss[names].to_numpy(float)
    rows = []
    for line in ldcts.read_text().splitlines():
        if not line.strip():
            continue
        name, paths = line.split()
        pres = [str(ldcts.parent / p) for p in paths.split(",")]  # relative to the .ldcts file
        if missing := [p for p in pres if not Path(f"{p}1.l2.ldscore.gz").exists()]:
            raise GenorError(f"{name}: no LD score files at {missing[0]}1.l2.ldscore.gz", code="cts_ref_missing",
                             hint="Paths in the .ldcts file are prefixes of per-chromosome <prefix><chr>.l2.ldscore.gz "
                                  "files, relative to the .ldcts file's folder.")
        ct = ss[["SNP"]]
        for p in pres:
            ct = ct.merge(_read_prefix(p).drop(columns=["CHR", "BP"]), on="SNP", how="left")
        x = ct.drop(columns="SNP").to_numpy(float)
        if np.isnan(x).any():
            raise GenorError(f"{name}: the cell-type LD scores miss SNPs of the baseline.", code="cts_ldscores_missing_snps",
                             hint="Cell-type LD scores must be computed for the same HapMap3 SNPs as the baseline "
                                  "v1.2 LD scores (1000G Phase 3 EUR).")
        h = _hsq_multi(ss, np.hstack([x, base]), np.hstack([_read_m(p) for p in pres] + [ld.M]), n_blocks)
        coef, se = float(h.coef[0]), float(h.coef_se[0])
        rows.append((name, coef, se, float(stats.norm.sf(coef / se))))
    if not rows:
        raise GenorError(f"{ldcts} lists no cell types.", code="cts_ref_empty",
                         hint="Each line: <name> <cell-type LD prefix>,<control LD prefix>")
    cols = ["Name", "Coefficient", "Coefficient_std_error", "Coefficient_P_value"]
    return pd.DataFrame(rows, columns=cols).sort_values("Coefficient_P_value", ignore_index=True)


def _align(m: pd.DataFrame) -> pd.DataFrame:
    """Align trait 2 Z to trait 1 alleles (LDSC FLIP_ALLELES logic), drop incompatible."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    a1, a2, b1, b2 = m["A1"], m["A2"], m["A1x"], m["A2x"]
    same = (a1 == b1) & (a2 == b2)
    flip = (a1 == b2) & (a2 == b1)
    cs = (a1 == b1.map(comp)) & (a2 == b2.map(comp))
    cf = (a1 == b2.map(comp)) & (a2 == b1.map(comp))
    ok = same | flip | cs | cf
    m = m[ok].copy()
    sign = np.where((flip | cf)[ok], -1.0, 1.0)
    m["Z2"] = m["Z2"] * sign
    return m


def rg(d1: pd.DataFrame, m1: TraitMeta, d2: pd.DataFrame, m2: TraitMeta, ld: LDRef, w: Warnings,
       *, n_blocks: int = 200, intercept_gencov: float | None = None,
       pop_prev: tuple[float | None, float | None] = (None, None)) -> dict[str, Any]:
    for m in (m1, m2):
        check_ancestry(m.ancestry, ld.ancestry, "the LD score reference")
    if m1.ancestry != m2.ancestry:
        w.add("rg_cross_ancestry", "The two GWAS have different ancestries; standard LDSC rg "
              "assumes shared LD. Use a cross-ancestry method (e.g. Popcorn) instead.", "serious")
    s1 = _merge(munge(d1, m1, ld, w, m1.trait), ld)
    s2 = munge(d2, m2, ld, w, m2.trait).rename(columns={"A1": "A1x", "A2": "A2x", "Z": "Z2", "N": "N2"})
    m = s1.rename(columns={"Z": "Z1", "N": "N1"}).merge(s2, on="SNP")
    m = _align(m).reset_index(drop=True)
    n = len(m)
    if n < 1000:
        raise GenorError(f"Only {n} SNPs shared between the traits after alignment.",
                         code="ldsc_too_few_shared")
    s = lambda x: np.asarray(x, dtype=float).reshape((n, 1))  # noqa: E731
    r = reg.RG(s(m["Z1"]), s(m["Z2"]), s(m["L2"]), s(m["w"]), s(m["N1"]), s(m["N2"]),
               np.array([[ld.M]]), intercept_gencov=intercept_gencov,
               n_blocks=min(n, n_blocks), twostep=None)  # ldsc.py --rg never enables two-step (intercept_h2 is a list there)
    P = (m1.sample_prevalence, m2.sample_prevalence)
    h1 = _hsq_dict(r.hsq1, n, P[0], pop_prev[0] or m1.population_prevalence)
    h2_ = _hsq_dict(r.hsq2, n, P[1], pop_prev[1] or m2.population_prevalence)
    _interpret_h2(h1, m1.trait, w)
    _interpret_h2(h2_, m2.trait, w)
    gc = r.gencov
    out: dict[str, Any] = {
        "trait1": m1.trait, "trait2": m2.trait, "n_snps": n,
        "gencov": float(np.ravel(gc.tot)[0]), "gencov_se": float(np.ravel(gc.tot_se)[0]),
        "gencov_intercept": float(np.ravel(gc.intercept)[0]),
        "gencov_intercept_se": (float(np.ravel(gc.intercept_se)[0])
                                if not isinstance(gc.intercept_se, str) else None),
        "h2_trait1": h1, "h2_trait2": h2_,
    }
    if r._negative_hsq:
        out.update(rg=None, rg_se=None, p=None)
        w.add("rg_negative_h2", "One trait has h2 <= 0; rg is undefined.", "serious")
    else:
        out.update(rg=r.rg_ratio, rg_se=r.rg_se, z=float(r.z), p=float(r.p))
        if abs(r.rg_ratio) > 1.2:
            w.add("rg_out_of_bounds", f"rg = {r.rg_ratio:.2f} is outside [-1, 1]; usually low "
                  "h2 in one trait. Do not interpret.", "serious")
    gi, gse = out["gencov_intercept"], out["gencov_intercept_se"]
    if gse and abs(gi / gse) > 3:
        w.add("sample_overlap_signal", f"Cross-trait intercept {gi:.3f} (SE {gse:.3f}) differs "
              "from 0: evidence of sample overlap or shared confounding. Relevant for MR.",
              "warning", gencov_intercept=gi)
    out["gencov_intercept_p"] = float(2 * stats.norm.sf(abs(gi / gse))) if gse else None
    return out
