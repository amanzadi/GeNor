# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""finemap susie / coloc susie plumbing (LD from the golden fixture instead of PLINK) and
allele alignment to the panel."""

import gzip
import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from genor.errors import GenorError
from genor.mcp_server import to_args
from genor.methods import susie as S

from .conftest import GOLDEN


def test_align_to_panel():
    ids = ["rs1", "rs2", "rs3", "rs4", "rs5", "rs6", "rs7", "rs8"]
    bim = pd.DataFrame({"id": ids, "a1": ["A", "A", "A", "A", "A", "A", "C", "A"],
                        "a2": ["G", "G", "G", "G", "T", "T", "G", "T"]})
    d = pd.DataFrame({"variant_id": ids, "effect_allele": ["A", "G", "T", "C", "T", "A", "C", "A"],
                      "other_allele": ["G", "A", "C", "T", "A", "T", "A", "T"], "z": 2.0,
                      "effect_allele_frequency": [0.3, 0.7, 0.3, 0.7, 0.8, 0.45, 0.3, 0.8]})
    freq = pd.Series({"rs5": 0.2, "rs6": 0.45, "rs8": 0.2})  # panel frequency of a1
    out, c = S.align_to_panel(d, bim, freq)
    z = out.set_index("variant_id")["z"]
    assert z["rs1"] == 2 and z["rs2"] == -2          # same, swapped
    assert z["rs3"] == 2 and z["rs4"] == -2          # strand, strand + swap
    assert z["rs5"] == -2                            # palindromic: label swap, frequencies agree (A 0.2)
    assert z["rs8"] == -2                            # palindromic: labels match but A is 0.8 vs 0.2: strand
    assert c["palindromic_flipped_by_frequency"] == 1
    assert "rs6" not in z and "rs7" not in z         # palindromic MAF > 0.42; allele mismatch
    assert c["allele_mismatch_dropped"] == 1 and c["palindromic_dropped"] == 1
    assert (out["effect_allele"] == bim.set_index("id").loc[out["variant_id"], "a1"].to_numpy()).all()


@pytest.fixture
def golden_trait(tmp_path, monkeypatch):
    """A loaded trait over the golden region, and panel_ld patched to serve the golden R."""
    from genor.commands import sumstats_load

    e = json.loads(gzip.open(GOLDEN / "susie_expected.json.gz").read())
    p, n = e["p"], e["n"]
    v = np.frombuffer(gzip.open(GOLDEN / "susie_ld.bin.gz").read(), dtype="<f8")
    R = np.zeros((p, p))
    R[np.tril_indices(p)] = v
    R = R + R.T - np.diag(np.diag(R))
    ids = [f"rs{1000 + i}" for i in range(p)]

    def write(name, z, nn):
        f = tmp_path / f"{name}.tsv"
        se = 1 / np.sqrt(n)
        pd.DataFrame({"SNP": ids, "CHR": 1, "BP": 1_000_000 + 1000 * np.arange(p), "A1": "A", "A2": "G",
                      "FRQ": 0.3, "BETA": np.array(z) * se, "SE": se,
                      "P": 2 * stats.norm.sf(np.abs(z)), "N": nn}).to_csv(f, sep="\t", index=False)
        sumstats_load(f, name, tmp_path / name, build="GRCh37", ancestry="EUR", plots=False)
        return tmp_path / name

    def fake_panel_ld(d, meta, work, panel):
        d = d.assign(variant_id=d["variant_id"].astype(str))
        idx = d["variant_id"].map({x: i for i, x in enumerate(ids)}).to_numpy()
        info = {"panel": "g1000-eur", "panel_population": "EUR", "plink2": "fake", "panel_samples": 489,
                "n_variants_region": len(d), "n_matched": len(d), "fraction_matched": 1.0}
        return d.reset_index(drop=True), R[np.ix_(idx, idx)], info

    monkeypatch.setattr(S, "panel_ld", fake_panel_ld)
    from genor import refdata
    monkeypatch.setattr(refdata, "info_for_manifest", lambda name: {"build": "GRCh37"})
    return e, write


def test_finemap_susie_matches_golden(golden_trait, tmp_path):
    from genor.commands import finemap_susie

    e, write = golden_trait
    t = write("T1", e["z1"], e["n"])
    r = finemap_susie(t, tmp_path / "fm", region="1:1-2000000")
    assert r["status"] == "ok"
    s = r["summary"]
    assert s["n_used"] == e["n"] and s["converged"] and s["n_credible_sets"] == 3
    var = pd.read_csv(r["files"]["variants"], sep="\t")
    # the loader rounds nothing that matters: PIPs equal susieR's to the golden tolerance
    np.testing.assert_allclose(var["pip"], e["default"]["pip"], atol=1e-6)
    cs = pd.read_csv(r["files"]["credible_sets"], sep="\t")
    assert set(cs["size"]) == {1, 2} and (cs["min_abs_corr"] >= 0.5).all()
    codes = {w["code"] for w in r["warnings"]}
    assert {"small_ld_panel", "out_of_sample_ld"} <= codes
    assert "susie_not_converged" not in codes and "ld_mismatch_suspected" not in codes
    assert (tmp_path / "fm" / "susie_locus.png").exists()
    cites = {c["key"] for c in json.loads((tmp_path / "fm" / "manifest.json").read_text())["citations"]}
    assert {"susie", "susie-rss", "plink2"} <= cites


def test_finemap_susie_flip_and_null(golden_trait, tmp_path):
    from genor.commands import finemap_susie

    e, write = golden_trait
    r = finemap_susie(write("TF", e["zflip"], e["n"]), tmp_path / "f", region="1:1-2000000")
    codes = {w["code"]: w for w in r["warnings"]}
    assert codes["ld_mismatch_suspected"]["severity"] == "serious" and "susie_not_converged" in codes
    assert r["summary"]["flagged_variants"] == [f"rs{1000 + e['flip_id'] - 1}"]
    r = finemap_susie(write("T0", e["z0"], e["n"]), tmp_path / "n", region="1:1-2000000")
    assert r["summary"]["n_credible_sets"] == 0
    assert "susie_no_credible_set" in {w["code"] for w in r["warnings"]}


def test_finemap_susie_n_varies_and_missing(golden_trait, tmp_path):
    from genor.commands import finemap_susie

    e, write = golden_trait
    nn = np.where(np.arange(e["p"]) < 100, e["n"] // 2, e["n"])
    r = finemap_susie(write("TV", e["z1"], nn), tmp_path / "v", region="1:1-2000000")
    assert "n_varies" in {w["code"] for w in r["warnings"]}
    t = write("TN", e["z1"], e["n"])
    df = pd.read_parquet(t / "sumstats.parquet").drop(columns="n")
    df.to_parquet(t / "sumstats.parquet")
    m = json.loads((t / "sumstats.json").read_text())
    m["n"] = None
    (t / "sumstats.json").write_text(json.dumps(m))
    with pytest.raises(GenorError) as ex:
        finemap_susie(t, tmp_path / "m", region="1:1-2000000")
    assert ex.value.code == "n_required"


def test_coloc_susie_matches_golden(golden_trait, tmp_path):
    from genor.commands import coloc_susie

    e, write = golden_trait
    r = coloc_susie(write("A", e["z1"], e["n"]), write("B", e["z2"], e["n"]), tmp_path / "c", region="1:1-2000000")
    s = r["summary"]
    assert s["priors"]["p12"] == 5e-6 and s["n_pairs"] == 6
    res = pd.read_csv(r["files"]["coloc_pairs"], sep="\t")
    np.testing.assert_allclose(res["PP.H4"], e["coloc_susie"]["PP.H4.abf"], atol=1e-6)
    r = coloc_susie(write("C", e["z1"], e["n"]), write("D", e["z0"], e["n"]), tmp_path / "c0", region="1:1-2000000")
    assert r["summary"]["n_pairs"] == 0 and "coloc abf" in r["summary"]["interpretation"]


def test_mcp_mapping():
    assert to_args("finemap.susie", {"trait": "t", "lead": "rs1", "L": 5, "out": "o"}) == \
        ["finemap", "susie", "t", "--lead", "rs1", "--L", "5", "--out", "o"]
    assert to_args("coloc.susie", {"trait1": "a", "trait2": "b", "region": "1:1-2"})[:4] == ["coloc", "susie", "a", "b"]
