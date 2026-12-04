# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""genor gsem ldsc and gsem model --common-factor in the real private R, checked against genor ldsc.

Needs GeNor's private R (genor setup r, ~280 MB download) and the EUR LD scores (genor setup ldsc), so it runs only
with ``-m slow`` and GENOR_TEST_HOME pointing at a GeNor home that has both. Three traits: the simulated example
pair and a third trait built from both (z = 0.5 z_BMI + 0.4 z_MDD + noise).

GenomicSEM's ldsc() is the LDSC estimator without the two-step intercept step and with SNPs over
chi2 > max(0.001 max N, 80) dropped, so it is compared with genor ldsc rg (also no two-step), not with
genor ldsc h2. Measured on these data (docs/validation.md): rg within 0.013, h2 within 4%.
"""

import os

import numpy as np
import pandas as pd
import pytest
from scipy import stats

pytestmark = pytest.mark.slow


@pytest.fixture
def home(monkeypatch):
    h = os.environ.get("GENOR_TEST_HOME")
    if not h:
        pytest.skip("set GENOR_TEST_HOME to a GeNor home with the r component and the EUR LD scores")
    monkeypatch.setenv("GENOR_HOME", h)
    from genor import backends, refdata

    if not (backends.find("r") and refdata.is_installed("ldsc-ldscores-eur") and refdata.is_installed("ldsc-weights-eur")):
        pytest.skip("genor setup r ldsc --yes first")


def test_gsem_matches_genor_ldsc(home, example_dir, tmp_path):
    from genor.commands import gsem_ldsc, gsem_model, ldsc_rg, sumstats_load

    b = pd.read_csv(example_dir / "bmi_sim.tsv.gz", sep="\t")
    m = pd.read_csv(example_dir / "mdd_sim.tsv.gz", sep="\t")
    z = 0.5 * b.BETA / b.SE + 0.4 * m.Effect / m.StdErr + np.sqrt(0.59) * np.random.default_rng(1).standard_normal(len(b))
    b.assign(BETA=z * b.SE, P=2 * stats.norm.sf(z.abs()), N=250_000).to_csv(tmp_path / "whr.tsv.gz", sep="\t", index=False)
    d = {}
    for f, name, kw in (("bmi_sim.tsv.gz", "BMI_sim", {}), ("mdd_sim.tsv.gz", "MDD_sim", {"population_prevalence": 0.15}),
                        (tmp_path / "whr.tsv.gz", "WHR_sim", {})):
        d[name] = tmp_path / name
        sumstats_load(example_dir / f, name, d[name], ancestry="EUR", plots=False, **kw)
    r = gsem_ldsc(list(d.values()), tmp_path / "g")
    assert r["status"] == "ok"
    h2 = {x["trait"]: x["h2"] for x in r["summary"]["h2"]}
    rg = {(x["trait1"], x["trait2"]): x["rg"] for x in r["summary"]["rg"]}
    for a, c in rg:
        s = ldsc_rg(d[a], d[c], tmp_path / f"rg_{a}_{c}")["summary"]
        assert rg[a, c] == pytest.approx(s["rg"], abs=0.03)
        for t, h in ((a, s["h2_trait1"]), (c, s["h2_trait2"])):
            assert h2[t] == pytest.approx(h.get("h2_liability") or h["h2_observed"], rel=0.06)
    f = gsem_model(tmp_path / "g", tmp_path / "cf", common_factor=True)
    assert f["status"] == "ok" and f["summary"]["fit"]["df"] == 0 and len(f["summary"]["loadings"]) == 3
