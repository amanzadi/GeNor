# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Partitioned h2 and LDSC-SEG on a tiny synthetic reference (tests/conftest.py: sldsc_ref). Numbers
against the original ldsc.py are in tests/test_ldsc_partitioned_golden.py (slow)."""

import gzip
import json

import numpy as np
import pandas as pd
import pytest

from genor.commands import ldsc_cts, ldsc_partitioned
from genor.errors import GenorError, NeedsUserDecision
from genor.methods import ldsc


def test_readers_take_every_annotation_and_its_m(sldsc_ref):
    ld = ldsc.load_annotated(ldsc.BASELINE_LD)
    assert list(ld.ref_ld.columns) == ["CHR", "SNP", "BP", "baseL2", "AL2", "BL2"] and len(ld.ref_ld) == 22 * 12
    m = sum(np.array(open(f"{sldsc_ref['baselineld']}{c}.l2.M_5_50").read().split(), float) for c in range(1, 23))
    np.testing.assert_array_equal(ld.M, m.reshape(1, 3))


def test_overlap_matrix_is_xtx_over_common_snps(sldsc_ref):
    x, keep = [], []
    for c in range(1, 23):
        x.append(pd.read_csv(f"{sldsc_ref['baselineld']}{c}.annot.gz", sep="\t")[["base", "A", "B"]].to_numpy(float))
        keep.append(pd.read_csv(f"{sldsc_ref['frq']}{c}.frq", sep=r"\s+")["MAF"].to_numpy() > 0.05)
    a = np.vstack(x)[np.concatenate(keep)]
    ov, m_tot = ldsc.overlap_matrix(sldsc_ref["baselineld"], sldsc_ref["frq"])
    np.testing.assert_array_equal(ov, a.T @ a)
    assert m_tot == len(a) and ov[0, 0] == m_tot  # `base` covers every SNP


def test_overlap_matrix_refuses_misaligned_frq(sldsc_ref):
    f = f"{sldsc_ref['frq']}3.frq"
    open(f, "a").write("3 extra A G 0.2 978\n")
    with pytest.raises(GenorError) as e:
        ldsc.overlap_matrix(sldsc_ref["baselineld"], sldsc_ref["frq"])
    assert e.value.code == "refdata_corrupt"


def test_partitioned_end_to_end(sldsc_trait, tmp_path):
    r = ldsc_partitioned(sldsc_trait("T"), tmp_path / "out")
    assert r["status"] == "ok"
    tab = pd.read_csv(tmp_path / "out" / "partitioned.tsv", sep="\t")
    assert list(tab["Category"]) == ["base", "A", "B"]
    assert list(tab.columns) == ["Category", "Prop._SNPs", "Prop._h2", "Prop._h2_std_error", "Enrichment",
                                 "Enrichment_std_error", "Enrichment_p", "Coefficient", "Coefficient_std_error",
                                 "Coefficient_z-score"]
    assert tab.loc[0, "Prop._SNPs"] == 1 and np.isnan(tab.loc[0, "Enrichment_p"])
    man = json.loads((tmp_path / "out" / "manifest.json").read_text())
    assert {x["name"] for x in man["refdata"]} == {"ldsc-baselineld-eur", "ldsc-frq-eur", "ldsc-weights-eur"}
    assert {"ldsc", "s-ldsc", "baselineld"} <= {c["key"] for c in man["citations"]}
    assert "ldsc_few_snps" in {w["code"] for w in man["warnings"]}
    s = json.loads((tmp_path / "out" / "partitioned.json").read_text())
    assert s["n_categories"] == 3 and s["top"][0]["Category"] in ("A", "B")


def test_partitioned_refuses_other_ancestries(sldsc_trait, tmp_path):
    with pytest.raises(GenorError) as e:
        ldsc_partitioned(sldsc_trait("T", ancestry="AFR"), tmp_path / "out")
    assert e.value.code == "sldsc_eur_only" and "Do not substitute" in e.value.hint
    with pytest.raises(NeedsUserDecision):
        ldsc_partitioned(sldsc_trait("U", ancestry=None), tmp_path / "out2")


def test_partitioned_asks_for_prevalence(sldsc_trait, tmp_path):
    t = sldsc_trait("D", trait_type="binary", n_cases=20_000, n_controls=30_000, sample_prevalence=0.4)
    r = ldsc_partitioned(t, tmp_path / "out")
    assert any("population prevalence" in a["question"] for a in r["ask_user"])
    r = ldsc_partitioned(t, tmp_path / "out2", pop_prev=0.1)
    assert r["summary"]["h2_liability"] is not None and not r.get("ask_user")
    assert "liability-scale" in {c["key"] for c in json.loads((tmp_path / "out2" / "manifest.json").read_text())["citations"]}


def test_cts_end_to_end(sldsc_trait, sldsc_ref, tmp_path):
    r = ldsc_cts(sldsc_trait("T"), tmp_path / "out", cts_ref=sldsc_ref["ldcts"])
    assert r["status"] == "ok"
    tab = pd.read_csv(tmp_path / "out" / "cell_types.tsv", sep="\t")
    assert sorted(tab["Name"]) == ["ctA", "ctB"] and tab["Coefficient_P_value"].is_monotonic_increasing
    assert tab.loc[0, "Name"] == "ctA"  # the simulated signal sits in annotation A
    man = json.loads((tmp_path / "out" / "manifest.json").read_text())
    assert {"ldsc-seg", "s-ldsc"} <= {c["key"] for c in man["citations"]}
    assert {x["name"] for x in man["refdata"]} == {"ldsc-baseline-eur", "ldsc-weights-eur"}


def test_cts_refuses_bad_ldcts(sldsc_trait, sldsc_ref, tmp_path):
    t = sldsc_trait("T")
    with pytest.raises(GenorError) as e:
        ldsc_cts(t, tmp_path / "o1", cts_ref=tmp_path / "none.ldcts")
    assert e.value.code == "cts_ref_missing"
    bad = sldsc_ref["ldcts"].parent / "bad.ldcts"
    bad.write_text("ctX\tnowhere.,control.\n")
    with pytest.raises(GenorError) as e:
        ldsc_cts(t, tmp_path / "o2", cts_ref=bad)
    assert e.value.code == "cts_ref_missing"
    pre = sldsc_ref["ldcts"].parent / "short."
    for c in range(1, 23):
        with gzip.open(f"{pre}{c}.l2.ldscore.gz", "wt") as f:
            f.write(f"CHR\tSNP\tBP\tL2\n{c}\trs{c}_0\t0\t1.0\n")
        open(f"{pre}{c}.l2.M_5_50", "w").write("1\n")
    bad.write_text("ctS\tshort.,control.\n")
    with pytest.raises(GenorError) as e:
        ldsc_cts(t, tmp_path / "o3", cts_ref=bad)
    assert e.value.code == "cts_ldscores_missing_snps"


def test_report_sections(sldsc_trait, sldsc_ref, tmp_path):
    from genor.commands import report_build

    t = sldsc_trait("T")
    ldsc_partitioned(t, tmp_path / "part")
    ldsc_cts(t, tmp_path / "cts", cts_ref=sldsc_ref["ldcts"])
    report_build([tmp_path / "part", tmp_path / "cts"], tmp_path / "report.md")
    h = (tmp_path / "report.html").read_text()
    for s in ("Partitioned heritability of T over 3 baselineLD v2.2 categories", "Categories by enrichment p",
              "Cell-type enrichment of T (LDSC-SEG): 2 tested", "Cell types by p", "Gazal S", "Finucane HK"):
        assert s in h, s


def test_plan_offers_them_on_request_only(sldsc_trait, tmp_path):
    from genor import refdata
    from genor.planning import QUESTION_SETS, STANDARD, plan

    t = sldsc_trait("T")
    p = plan([t], mode="automatic")
    e = {x["analysis"]: x for x in p["analyses"]}
    assert e["ldsc.partitioned"]["available"] and not e["ldsc.partitioned"]["selected"]
    assert "ldsc.cts" not in STANDARD and "--cts-ref" in e["ldsc.cts"]["command"]
    assert QUESTION_SETS["which functional annotations or cell types are enriched"]
    refdata.remove("ldsc-frq-eur")
    p = plan([t], mode="automatic")
    req = [x for x in p["available_on_request"] if x["analysis"] == "ldsc.partitioned"]
    assert req and "genor setup ldsc-partitioned --yes" in req[0]["needs"] and "MB download" in req[0]["needs"]
    afr = plan([sldsc_trait("A", ancestry="AFR")])
    assert "European-ancestry" in next(x for x in afr["analyses"] if x["analysis"] == "ldsc.partitioned")["why_not"]
