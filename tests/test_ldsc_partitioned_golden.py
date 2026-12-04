# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""S-LDSC partitioned h2 (baselineLD v2.2) and LDSC-SEG --h2-cts vs the original ldsc.py (CBIIT/ldsc
ldsc313 @ 128f996; see scripts/golden/ldsc_reference.py) on tests/golden/ldsc_bmi.sumstats.gz.

Needs ldsc-baselineld-eur, ldsc-frq-eur, ldsc-baseline-eur and ldsc-weights-eur (about 1.4 GB). They are
not downloaded here: the test uses an existing GeNor data dir, GENOR_TEST_HOME (as the COJO slow test)
or else the default one, and skips when the data are not installed.
    uv run pytest -m slow tests/test_ldsc_partitioned_golden.py
"""

import json
import os

import numpy as np
import pandas as pd
import pytest

from genor import refdata
from genor.errors import Warnings
from genor.methods import ldsc

from .conftest import GOLDEN
from .test_ldsc_golden import _trait

pytestmark = pytest.mark.slow
NEED = (ldsc.BASELINE_LD, ldsc.FRQ, ldsc.BASELINE, ldsc.DEFAULT_W)
# the .ldcts stand-in of scripts/golden/ldsc_reference.py: baselineLD annotations not in baseline v1.2
FAKE_CTS = {"Villar_enhancer": "Human_Enhancer_Villar", "Villar_promoter": "Human_Promoter_Villar",
            "control": "GERP.RSsup4"}


@pytest.fixture
def home(monkeypatch):
    if os.environ.get("GENOR_TEST_HOME"):
        monkeypatch.setenv("GENOR_HOME", os.environ["GENOR_TEST_HOME"])
    else:
        monkeypatch.delenv("GENOR_HOME")
    if missing := [n for n in NEED if not refdata.is_installed(n)]:
        pytest.skip(f"not installed: {', '.join(missing)} (genor setup ldsc-partitioned ldsc-cts --yes)")


def _expected(key):
    return json.loads((GOLDEN / "ldsc_expected.json").read_text())[key]


def test_partitioned_matches_ldsc(home):
    e = _expected("partitioned")
    ld = ldsc.load_annotated(ldsc.BASELINE_LD)
    ov, m_tot = ldsc.overlap_matrix(refdata.ldscore_prefix(ldsc.BASELINE_LD), refdata.ldscore_prefix(ldsc.FRQ))
    df, m = _trait("bmi")
    tab, r = ldsc.partitioned(df, m, ld, ov, m_tot, Warnings())
    assert r["h2_observed"] == pytest.approx(e["h2"], rel=1e-6)
    assert r["h2_observed_se"] == pytest.approx(e["se"], rel=1e-6)
    assert r["intercept"] == pytest.approx(e["intercept"], rel=1e-6)
    assert r["intercept_se"] == pytest.approx(e["intercept_se"], rel=1e-6)
    t = pd.DataFrame(e["table"])
    assert list(tab["Category"]) == [c.removesuffix("_0").removesuffix("L2") for c in t["Category"]]
    for col in t.columns[1:]:
        a, b = tab[col].to_numpy(float), t[col].to_numpy(float)
        if col in ("Prop._h2_std_error", "Enrichment_std_error"):
            # `base` holds every SNP: its Prop._h2 is 1 and these SEs are 0 analytically; both
            # implementations give sqrt(rounding error), about 1e-8 (measured 1.4e-8 vs 8.2e-9)
            np.testing.assert_allclose(a[0], b[0], atol=1e-7)
            a, b = a[1:], b[1:]
        np.testing.assert_allclose(a, b, rtol=1e-6, equal_nan=True)


def test_cts_matches_ldsc(home, tmp_path):
    pre = refdata.ldscore_prefix(ldsc.BASELINE_LD)
    names = list(pd.read_csv(f"{pre}1.l2.ldscore.gz", sep="\t", nrows=0).columns[3:])
    for c in range(1, 23):
        d = pd.read_csv(f"{pre}{c}.l2.ldscore.gz", sep="\t")
        m = open(f"{pre}{c}.l2.M_5_50").read().split()
        for name, col in FAKE_CTS.items():
            d[["CHR", "SNP", "BP", col + "L2"]].rename(columns={col + "L2": "L2"}).to_csv(
                tmp_path / f"{name}.{c}.l2.ldscore.gz", sep="\t", index=False)
            (tmp_path / f"{name}.{c}.l2.M_5_50").write_text(m[names.index(col + "L2")] + "\n")
    (tmp_path / "fake.ldcts").write_text("".join(f"{n}\t{n}.,control.\n" for n in ("Villar_enhancer", "Villar_promoter")))
    df, m = _trait("bmi")
    got = ldsc.cts(df, m, ldsc.load_annotated(ldsc.BASELINE), tmp_path / "fake.ldcts", Warnings())
    e = pd.DataFrame(_expected("cts"))
    assert list(got["Name"]) == list(e["Name"])
    for col in e.columns[1:]:
        np.testing.assert_allclose(got[col].to_numpy(float), e[col].to_numpy(float), rtol=1e-6)
