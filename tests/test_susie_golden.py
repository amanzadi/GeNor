# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""SuSiE-RSS and coloc-SuSiE vs susieR 0.14.2 / coloc 5.2.3.

Fixtures: tests/golden/susie_ld.bin.gz and susie_expected.json.gz from
scripts/golden/make_susie_golden.R (simulated 300-variant region, n = 1000).

Tolerances (absolute unless stated), chosen about 10x above the agreement measured
on this platform:

- EM prior (no optimiser): every quantity to 1e-12 (closed-form updates; differences
  are rounding only).
- optim prior (default): R's optim(method = "Brent") is ported exactly (bit-identical
  on deterministic functions, see test_brent_port), but near the optimum the log-likelihood
  differs from R's in the last bits (R's sum() accumulates in long double), which can
  change Brent's comparisons; V then agrees to ~1e-7 relative (measured max 1.5e-7) and
  everything downstream inherits it: alpha, PIP, mu, mu2 1e-8 (measured max 4e-9);
  lbf_variable 1e-6 (7e-8); lbf, KL, ELBO 1e-7 (2e-8); V 1e-6 relative.
- the deliberately mismatched run (flipped allele) does not converge in 100 iterations
  in either implementation; the 100-iteration trajectories still agree to 1e-7 (alpha,
  PIP, mu, mu2; measured 9e-9), 1e-4 (lbf_variable, lbf; 4e-6), 1e-5 (ELBO; 7e-7) and
  1e-5 relative (V; 4e-7).
- credible-set membership, order and size: exact; purity: 1e-12.
- estimate_s_rss (lambda): 1e-7 relative; kriging z, expected z, conditional variance:
  1e-7 (they inherit lambda's Brent tolerance; 8e-9 measured on Linux); logLR: 1e-5 (mixture weights by a port of mix-SQP's outline, objective equal to
  mixsqp's to 1e-14); flagged variants: exact.
- coloc-SuSiE PP.H0-H4: 1e-8 (measured 2e-12); SNP.PP.H4: 1e-7 (8e-9, from lbf_variable);
  lead variants exact.
"""

import gzip
import json
import math
import sys

import numpy as np
import pytest

from genor.methods import susie as S

from .conftest import GOLDEN


@pytest.fixture(scope="module")
def gold():
    e = json.loads(gzip.open(GOLDEN / "susie_expected.json.gz").read())
    p = e["p"]
    v = np.frombuffer(gzip.open(GOLDEN / "susie_ld.bin.gz").read(), dtype="<f8")
    R = np.zeros((p, p))
    R[np.tril_indices(p)] = v
    R = R + R.T - np.diag(np.diag(R))
    return e, R


def _cs(sets):
    return [list(np.atleast_1d(c)) for c in sets]


CASES = {  # name: (z key, kwargs, tolerance profile)
    "default": ("z1", {}, "optim"),
    "em": ("z1", {"estimate_prior_method": "EM"}, "em"),
    "L3": ("z1", {"L": 3}, "optim"),
    "null": ("z0", {}, "optim"),
    "nullweight": ("z1", {"null_weight": 0.1}, "optim"),
    "trait2": ("z2", {}, "optim"),
    "flip": ("zflip", {}, "unconverged"),
}
TOL = {  # quantity: (atol, rtol)
    "em": {q: (1e-12, 1e-12) for q in ("alpha", "pip", "mu", "mu2", "lbf_variable", "V", "lbf", "KL", "elbo")},
    "optim": {"alpha": (1e-8, 0), "pip": (1e-8, 0), "mu": (1e-8, 0), "mu2": (1e-8, 0),
              "lbf_variable": (1e-6, 0), "V": (1e-12, 1e-6), "lbf": (1e-7, 0), "KL": (1e-7, 0),
              "elbo": (1e-7, 0)},
    "unconverged": {"alpha": (1e-7, 0), "pip": (1e-7, 0), "mu": (1e-7, 0), "mu2": (1e-7, 0),
                    "lbf_variable": (1e-4, 0), "V": (1e-12, 1e-5), "lbf": (1e-4, 0), "KL": (1e-6, 0),
                    "elbo": (1e-5, 0)},
}


@pytest.mark.parametrize("case", list(CASES))
def test_susie_rss(gold, case):
    e, R = gold
    zkey, kw, prof = CASES[case]
    ref = e[case]
    s = S.susie_rss(np.array(e[zkey]), R, e["n"], **kw)
    assert s["niter"] == ref["niter"]
    assert s["converged"] == ref["converged"]
    for q, (atol, rtol) in TOL[prof].items():
        np.testing.assert_allclose(s[q], np.array(ref[q], float), atol=atol, rtol=rtol, err_msg=q)
    sets = s["sets"]
    assert [list(c + 1) for c in sets["cs"]] == _cs(ref["cs"])
    assert [i + 1 for i in sets["cs_index"]] == list(np.atleast_1d(ref["cs_index"]))
    if ref["purity"]:
        np.testing.assert_allclose(sets["purity"], ref["purity"], atol=1e-12)
    # coverage = summed alpha of the set (see module docstring of genor.methods.susie)
    alpha = np.array(ref["alpha"])
    for c, i, cov in zip(_cs(ref["cs"]), np.atleast_1d(ref["cs_index"]), sets["coverage"], strict=True):
        assert cov == pytest.approx(alpha[i - 1, np.array(c) - 1].sum(), abs=1e-7)


def test_fixture_shape(gold):
    e, _ = gold
    assert e["versions"]["susieR"] == "0.14.2" and e["versions"]["coloc"] == "5.2.3"
    assert len(_cs(e["default"]["cs"])) == 3 and max(len(c) for c in _cs(e["default"]["cs"])) > 1
    assert _cs(e["null"]["cs"]) == []
    assert e["flip"]["converged"] is False


def test_brent_port():
    # values printed by R 4.6.2: optimize(f, c(lo, hi), tol = sqrt(.Machine$double.eps))$minimum
    # Bit-identical where the reference was produced (macOS); libm's sin/exp differ in the last
    # bit on Linux, which moves the minimum within Brent's own tolerance (1.5e-8).
    tol = 0 if sys.platform == "darwin" else 1e-8
    for f, lo, hi, ref in [
        (lambda x: math.sin(3 * x) + (x - 0.2) ** 2, -30, 15, -0.38907167077228189),
        (lambda x: abs(x - 1 / 3) + 0.1 * x * x, 0, 1, 0.33333333135388532),
        (lambda x: math.exp(x) - 5 * x, -30, 15, 1.6094378917174863),
    ]:
        assert S.brent_fmin(f, lo, hi) == pytest.approx(ref, abs=tol)


@pytest.mark.parametrize("zkey,lam,kr", [("z1", "lambda_default", "kriging_default"),
                                         ("zflip", "lambda_flip", "kriging_flip")])
def test_diagnostics(gold, zkey, lam, kr):
    e, R = gold
    z = np.array(e[zkey])
    s = S.estimate_s_rss(z, R, e["n"])
    assert s == pytest.approx(e[lam], rel=1e-7, abs=1e-15)
    k = S.kriging_rss(z, R, e["n"])
    ref = e[kr]
    for q in ("z", "condmean", "condvar", "z_std_diff"):
        np.testing.assert_allclose(k[q], ref[q], atol=1e-7, err_msg=q)
    np.testing.assert_allclose(k["logLR"], ref["logLR"], atol=1e-5)
    rflag = (np.array(ref["logLR"]) > 2) & (np.abs(ref["z"]) > 2)
    assert (k["flagged"].to_numpy() == rflag).all()
    if zkey == "zflip":
        assert list(np.flatnonzero(rflag) + 1) == [e["flip_id"]]


def test_coloc_susie(gold):
    e, R = gold
    snps = [f"v{i:03d}" for i in range(1, e["p"] + 1)]
    s1 = S.susie_rss(np.array(e["z1"]), R, e["n"])
    s2 = S.susie_rss(np.array(e["z2"]), R, e["n"])
    res = S.coloc_susie(s1, s2, snps)
    ref = e["coloc_susie"]
    assert list(res["hit1"]) == ref["hit1"] and list(res["hit2"]) == ref["hit2"]
    assert list(res["idx1"]) == ref["idx1"] and list(res["idx2"]) == ref["idx2"]
    for h in range(5):
        np.testing.assert_allclose(res[f"PP.H{h}"], ref[f"PP.H{h}.abf"], atol=1e-8, err_msg=f"H{h}")
    _, pp4 = S.coloc_bf_bf(s1["lbf_variable"][s1["sets"]["cs_index"]],
                           s2["lbf_variable"][s2["sets"]["cs_index"]], snps)
    refpp = np.array([e["coloc_susie_snp_pp_h4"][f"SNP.PP.H4.row{k + 1}"] for k in range(len(pp4))])
    np.testing.assert_allclose(pp4, refpp, atol=1e-7)
