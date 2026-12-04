# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""SuSiE fine-mapping from summary statistics (SuSiE-RSS) and coloc-SuSiE.

A port of the ``susie_rss`` path of susieR 0.14.2 (CRAN): ``susie_rss`` ->
``susie_suff_stat`` -> ``update_each_effect_ss`` -> ``single_effect_regression_ss``,
with ``optimize_prior_variance``, ``get_objective_ss``, ``susie_get_cs``,
``susie_get_pip``, ``get_purity``, ``estimate_s_rss`` and ``kriging_rss``
(``R/susie_rss.R``, ``R/susie_ss.R``, ``R/single_effect_regression*.R``,
``R/update_each_effect_ss.R``, ``R/elbo_ss.R``, ``R/initialize.R``,
``R/susie_utils.R``). R's ``optim(method = "Brent")`` is R's ``optimize``, whose C
routine ``Brent_fmin`` is ported below line by line, so prior variances agree with
susieR to rounding. Validated in ``tests/test_susie_golden.py``.

Differences from susieR (deliberate, documented in docs/validation.md):

- purity of a credible set with more than ``n_purity`` (100) variants is computed on
  all its variants; susieR uses a random subsample of 100;
- ``kriging_rss`` mixture weights are fitted by EM to convergence instead of mixsqp
  (same convex problem; agreement is tested, not exact);
- the per-set ``coverage`` is the summed alpha of that set; susieR 0.14.2 reorders
  coverages without dropping impure sets, so its ``sets$coverage`` can be misaligned;
- ``estimate_residual_variance`` and ``refine`` are not ported (susie_rss defaults:
  FALSE).

coloc-SuSiE is a port of ``coloc::coloc.susie`` / ``coloc.bf_bf`` (coloc 5.2.3,
``R/susie.R``, ``combine.abf`` in ``R/claudia.R``) for two SuSiE fits over the same
variants.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from genor.errors import GenorError

EPS = np.finfo(float).eps
SQRT_EPS = math.sqrt(EPS)
LN_SQRT_2PI = 0.918938533204672741780329736406  # R's M_LN_SQRT_2PI
DBL_MAX = np.finfo(float).max


# ------------------------------------------------------------------ R numerics


def brent_fmin(f, ax: float, bx: float, tol: float = SQRT_EPS) -> float:
    """R's ``Brent_fmin`` (src/library/stats/src/optimize.c), used by ``optimize`` and
    ``optim(method = "Brent")`` (which passes ``tol = reltol = sqrt(eps)``)."""
    def fn(x: float) -> float:
        v = float(f(x))
        return v if math.isfinite(v) else DBL_MAX  # R: "NA/Inf replaced by maximum positive value"

    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(EPS)
    a, b = ax, bx
    v = a + c * (b - a)
    w = x = v
    d = e = 0.0
    fx = fn(x)
    fv = fw = fx
    tol3 = tol / 3.0
    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol3
        t2 = tol1 * 2.0
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            break
        p = q = r = 0.0
        if abs(e) > tol1:  # fit parabola
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            else:
                q = -q
            r = e
            e = d
        if abs(p) >= abs(q * 0.5 * r) or p <= q * (a - x) or p >= q * (b - x):  # golden section
            e = (b - x) if x < xm else (a - x)
            d = c * e
        else:  # parabolic interpolation
            d = p / q
            u = x + d
            if u - a < t2 or b - u < t2:
                d = tol1 if x < xm else -tol1
        if abs(d) >= tol1:
            u = x + d
        elif d > 0.0:
            u = x + tol1
        else:
            u = x - tol1
        fu = fn(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x


def _sum(x: Any) -> float:
    """R's sum() accumulates in long double; an exactly rounded sum is the closest match."""
    return math.fsum(np.ravel(x))


def _dnorm_log(x: np.ndarray, sd: np.ndarray | float) -> np.ndarray:
    """R's dnorm(x, 0, sd, log = TRUE), same operation order."""
    with np.errstate(divide="ignore", invalid="ignore"):
        y = x / sd
        return -(LN_SQRT_2PI + 0.5 * y * y + np.log(sd))


# ------------------------------------------------------------------ single effect regression


def _lbf(V: float, betahat: np.ndarray, shat2: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        lbf = _dnorm_log(betahat, np.sqrt(V + shat2)) - _dnorm_log(betahat, np.sqrt(shat2))
    lbf[np.isinf(shat2)] = 0.0
    return lbf


def _loglik(V: float, betahat: np.ndarray, shat2: np.ndarray, pw: np.ndarray) -> float:
    lpo = _lbf(V, betahat, shat2) + np.log(pw + SQRT_EPS)
    lpo[np.isinf(shat2)] = 0.0
    m = lpo.max()
    return math.log(_sum(np.exp(lpo - m))) + m


def _neg_loglik_logscale(lV: float, betahat, shat2, pw) -> float:
    return -_loglik(math.exp(lV), betahat, shat2, pw)


def _optimize_prior_variance(method: str, betahat, shat2, pw, alpha=None, post_mean2=None,
                             V_init: float | None = None, check_null_threshold: float = 0.0) -> float:
    V = V_init
    if method == "optim":
        # optim(par = log(max(betahat^2 - shat2, 1)), method = "Brent"): Brent ignores par
        lV = brent_fmin(lambda t: _neg_loglik_logscale(t, betahat, shat2, pw), -30.0, 15.0)
        with np.errstate(divide="ignore"):
            lV0 = math.log(V) if V > 0 else -math.inf
        if _neg_loglik_logscale(lV, betahat, shat2, pw) > _neg_loglik_logscale(lV0, betahat, shat2, pw):
            lV = lV0
        V = math.exp(lV)
    elif method == "EM":
        V = _sum(alpha * post_mean2)
    else:
        raise ValueError(method)
    if _loglik(0.0, betahat, shat2, pw) + check_null_threshold >= _loglik(V, betahat, shat2, pw):
        V = 0.0
    return V


def _ser_ss(Xty: np.ndarray, dXtX: np.ndarray, V: float, s2: float, pw: np.ndarray, method: str,
            check_null_threshold: float) -> dict[str, Any]:
    with np.errstate(divide="ignore", invalid="ignore"):
        betahat = (1 / dXtX) * Xty
        shat2 = s2 / dXtX
    if method not in ("EM", "none"):
        V = _optimize_prior_variance(method, betahat, shat2, pw, V_init=V,
                                     check_null_threshold=check_null_threshold)
    lbf = _lbf(V, betahat, shat2)
    lpo = lbf + np.log(pw + SQRT_EPS)
    lpo[np.isinf(shat2)] = 0.0
    maxlpo = lpo.max()
    ww = np.exp(lpo - maxlpo)
    sw = _sum(ww)
    alpha = ww / sw
    with np.errstate(divide="ignore"):
        post_var = (1 / np.float64(V) + dXtX / s2) ** -1
    post_mean = (1 / s2) * post_var * Xty
    post_mean2 = post_var + post_mean**2
    lbf_model = maxlpo + math.log(sw)
    if method == "EM":
        V = _optimize_prior_variance("EM", betahat, shat2, pw, alpha, post_mean2,
                                     check_null_threshold=check_null_threshold)
    return {"alpha": alpha, "mu": post_mean, "mu2": post_mean2, "lbf": lbf, "V": V, "lbf_model": lbf_model}


# ------------------------------------------------------------------ IBSS on sufficient statistics


def _er2(XtX, d, Xty, s, yty) -> float:
    B = s["alpha"] * s["mu"]
    XB2 = _sum((B @ XtX) * B)
    betabar = B.sum(axis=0)
    postb2 = s["alpha"] * s["mu2"]
    return (yty - 2 * _sum(betabar * Xty) + _sum(betabar * (XtX @ betabar)) - XB2
            + _sum(d * postb2.sum(axis=0)))


def _elbo(XtX, d, Xty, s, yty, n) -> float:
    s2 = s["sigma2"]
    return -n / 2 * math.log(2 * math.pi * s2) - 1 / (2 * s2) * _er2(XtX, d, Xty, s, yty) - _sum(s["KL"])


def susie_suff_stat(XtX: np.ndarray, Xty: np.ndarray, yty: float, n: float, *, L: int = 10,
                    scaled_prior_variance: float = 0.2, estimate_prior_variance: bool = True,
                    estimate_prior_method: str = "optim", check_null_threshold: float = 0.0,
                    prior_tol: float = 1e-9, prior_weights: np.ndarray | None = None,
                    null_weight: float = 0.0, standardize: bool = True, max_iter: int = 100,
                    coverage: float = 0.95, min_abs_corr: float = 0.5, tol: float = 1e-3,
                    check_prior: bool = False, n_purity: int = 100) -> dict[str, Any]:
    """``susieR::susie_suff_stat`` with ``estimate_residual_variance = FALSE`` (the
    ``susie_rss`` default; the residual variance stays at ``yty / (n - 1)``)."""
    if estimate_prior_method not in ("optim", "EM"):
        raise ValueError("estimate_prior_method must be 'optim' or 'EM'")
    if n <= 1:
        raise GenorError("n must be greater than 1", code="bad_param")
    XtX = np.array(XtX, dtype=float)
    Xty = np.array(Xty, dtype=float).ravel()
    if XtX.shape != (len(Xty), len(Xty)):
        raise GenorError("XtX and Xty dimensions disagree", code="bad_param")
    if not np.allclose(XtX, XtX.T, rtol=0, atol=100 * EPS * np.abs(XtX).max()):
        XtX = (XtX + XtX.T) / 2
    if np.isinf(Xty).any() or np.isnan(XtX).any():
        raise GenorError("Non-finite values in the summary statistics or LD matrix.", code="susie_bad_input")
    Xty = np.nan_to_num(Xty, nan=0.0)
    if null_weight == 0:
        null_weight = None  # type: ignore[assignment]
    if null_weight is not None:
        if not 0 <= null_weight < 1:
            raise GenorError("Null weight must be between 0 and 1", code="bad_param")
        p0 = XtX.shape[1]
        prior_weights = (np.append(np.full(p0, 1 / p0 * (1 - null_weight)), null_weight)
                         if prior_weights is None else np.append(prior_weights * (1 - null_weight), null_weight))
        XtX = np.pad(XtX, ((0, 1), (0, 1)))
        Xty = np.append(Xty, 0.0)
    p = XtX.shape[1]
    if standardize:
        csd = np.sqrt(np.diag(XtX) / (n - 1))
        csd[csd == 0] = 1
        XtX = ((1 / csd)[:, None] * XtX) / csd[None, :]
        Xty = Xty / csd
    else:
        csd = np.ones(p)
    d = np.diag(XtX).copy()

    # init_setup / init_finalize
    varY = yty / (n - 1)
    if scaled_prior_variance < 0 or (scaled_prior_variance > 1 and standardize):
        raise GenorError("Scaled prior variance should be in [0, 1]", code="bad_param")
    if prior_weights is None:
        pw = np.full(p, 1 / p)
    else:
        pw = np.asarray(prior_weights, float)
        pw = pw / pw.sum()
    L = min(L, p)
    s: dict[str, Any] = {
        "alpha": np.full((L, p), 1 / p), "mu": np.zeros((L, p)), "mu2": np.zeros((L, p)),
        "KL": np.full(L, np.nan), "lbf": np.full(L, np.nan), "lbf_variable": np.full((L, p), np.nan),
        "sigma2": float(varY), "V": np.full(L, scaled_prior_variance * varY), "pi": pw,
        "null_index": p - 1 if null_weight is not None else -1,
    }
    if s["sigma2"] <= 0:
        raise GenorError("Residual variance must be positive", code="bad_param")
    XtXr = np.zeros(p)
    elbo = [-math.inf]

    with np.errstate(divide="ignore", invalid="ignore"):
        zz = ((1 / d) * Xty) / np.sqrt(s["sigma2"] / d)
    zm = float(np.max(np.abs(zz[~np.isnan(zz)])))

    method = estimate_prior_method if estimate_prior_variance else "none"
    converged = False
    for _ in range(max_iter):
        for l in range(L):  # noqa: E741 (susieR's name)
            XtXr = XtXr - XtX @ (s["alpha"][l] * s["mu"][l])
            XtR = Xty - XtXr
            r = _ser_ss(XtR, d, float(s["V"][l]), s["sigma2"], s["pi"], method, check_null_threshold)
            s["mu"][l], s["alpha"][l], s["mu2"][l] = r["mu"], r["alpha"], r["mu2"]
            s["V"][l], s["lbf"][l], s["lbf_variable"][l] = r["V"], r["lbf_model"], r["lbf"]
            Eb, Eb2 = r["alpha"] * r["mu"], r["alpha"] * r["mu2"]
            s["KL"][l] = -r["lbf_model"] + (-0.5 / s["sigma2"] * (-2 * _sum(Eb * XtR) + _sum(d * Eb2)))
            XtXr = XtXr + XtX @ (s["alpha"][l] * s["mu"][l])
        if check_prior and np.any(s["V"] > 100 * zm**2):
            raise GenorError("The estimated prior variance is unreasonably large. This is usually caused "
                             "by a mismatch between the summary statistics and the LD matrix.",
                             code="susie_prior_variance_unreasonable",
                             hint="Check allele alignment and the LD panel's ancestry; look at the "
                                  "kriging diagnostic (z vs expected z) for flipped alleles.")
        e = _elbo(XtX, d, Xty, s, yty, n)
        if math.isinf(e):
            raise GenorError("The SuSiE objective became infinite.", code="susie_bad_input")
        elbo.append(e)
        if elbo[-1] - elbo[-2] < tol:
            converged = True
            break
    s["elbo"] = np.array(elbo[1:])
    s["niter"] = len(elbo) - 1
    s["converged"] = converged
    s["X_column_scale_factors"] = csd
    s["XtXr"] = XtXr

    Xcorr = _cov2cor(XtX) if not np.all(np.isin(np.diag(XtX), (0.0, 1.0))) else XtX
    s["sets"] = susie_get_cs(s, Xcorr, coverage=coverage, min_abs_corr=min_abs_corr, n_purity=n_purity)
    s["pip"] = susie_get_pip(s, prior_tol=prior_tol)
    return s


def _cov2cor(V: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        Is = 1 / np.sqrt(np.diag(V))
        r = Is[:, None] * V * Is[None, :]
    np.fill_diagonal(r, 1.0)
    return r


def susie_rss(z: np.ndarray, R: np.ndarray, n: float, **kw: Any) -> dict[str, Any]:
    """``susieR::susie_rss(z, R, n, ...)``: PVE-adjusted z, then the sufficient-statistics
    IBSS with XtX = (n-1)R, Xty = sqrt(n-1) z, yty = n-1. ``check_prior`` defaults to
    TRUE as in susie_rss."""
    z = np.array(z, dtype=float)
    R = np.asarray(R, dtype=float)
    if R.shape != (len(z), len(z)):
        raise GenorError(f"The dimension of R {R.shape} does not agree with z ({len(z)})", code="bad_param")
    if n <= 1:
        raise GenorError("n must be greater than 1", code="bad_param")
    z[np.isnan(z)] = 0
    adj = (n - 1) / (z**2 + n - 2)
    z = np.sqrt(adj) * z
    kw.setdefault("check_prior", True)
    return susie_suff_stat((n - 1) * R, math.sqrt(n - 1) * z, n - 1, n, **kw)


# ------------------------------------------------------------------ credible sets, PIP


def _in_cs_x(x: np.ndarray, coverage: float) -> np.ndarray:
    k = int(np.sum(np.cumsum(np.sort(x)[::-1]) < coverage)) + 1
    o = np.argsort(-x, kind="stable")  # R: order(x, decreasing = TRUE), ties in index order
    out = np.zeros(len(x), dtype=bool)
    out[o[:k]] = True
    return out


def get_purity(pos: np.ndarray, Xcorr: np.ndarray) -> tuple[float, float, float]:
    if len(pos) == 1:
        return 1.0, 1.0, 1.0
    sub = Xcorr[np.ix_(pos, pos)]
    v = np.abs(sub[np.triu_indices(len(pos), 1)])
    return float(v.min()), _sum(v) / len(v), float(np.median(v))


def susie_get_cs(s: dict[str, Any], Xcorr: np.ndarray, coverage: float = 0.95, min_abs_corr: float = 0.5,
                 n_purity: int = 100) -> dict[str, Any]:
    """``susie_get_cs`` with ``dedup = TRUE``, ``squared = FALSE``. Purity uses all pairs
    in the set (susieR subsamples ``n_purity`` variants at random when the set is larger)."""
    alpha = s["alpha"]
    include = s["V"] > 1e-9
    cs = [np.flatnonzero(_in_cs_x(a, coverage)) for a in alpha]
    claimed = np.array([alpha[i, c].sum() for i, c in enumerate(cs)])
    seen: list[tuple[int, ...]] = []
    for i, c in enumerate(cs):
        key = tuple(c)
        if key in seen:  # duplicated(cs): later copies dropped
            include[i] = False
        seen.append(key)
    idx = np.flatnonzero(include & np.array([len(c) > 0 for c in cs]))
    empty = {"cs": [], "cs_index": [], "coverage": [], "purity": [], "requested_coverage": coverage}
    if len(idx) == 0:
        return empty
    null_index = s.get("null_index", -1)
    pur = [(-9.0, -9.0, -9.0) if null_index >= 0 and null_index in cs[i] else get_purity(cs[i], Xcorr)
           for i in idx]
    pure = [k for k, p in enumerate(pur) if p[0] >= min_abs_corr]
    if not pure:
        return empty
    order = sorted(pure, key=lambda k: -pur[k][0])  # stable, like R's order(decreasing = TRUE)
    return {"cs": [cs[idx[k]] for k in order], "cs_index": [int(idx[k]) for k in order],
            "coverage": [float(claimed[idx[k]]) for k in order], "purity": [pur[k] for k in order],
            "requested_coverage": coverage}


def susie_get_pip(s: dict[str, Any], prior_tol: float = 1e-9) -> np.ndarray:
    alpha = s["alpha"]
    if s.get("null_index", -1) >= 0:
        alpha = np.delete(alpha, s["null_index"], axis=1)
    keep = np.flatnonzero(s["V"] > prior_tol)
    if len(keep) == 0:
        return np.zeros(alpha.shape[1])
    return 1 - np.prod(1 - alpha[keep], axis=0)


# ------------------------------------------------------------------ diagnostics


def _eigen(R: np.ndarray, r_tol: float) -> tuple[np.ndarray, np.ndarray]:
    vals, vecs = np.linalg.eigh(R)
    vals = vals.copy()
    vals[vals < r_tol] = 0
    return vals, vecs


def estimate_s_rss(z: np.ndarray, R: np.ndarray, n: float, r_tol: float = 1e-8) -> float:
    """``estimate_s_rss`` (method "null-mle"): MLE of lambda in z ~ N(0, (1-lambda)R + lambda I)."""
    z = np.nan_to_num(np.array(z, float))
    d, U = _eigen(R, r_tol)
    z = np.sqrt((n - 1) / (z**2 + n - 2)) * z
    ztv2 = (z @ U) ** 2

    def nll(s: float) -> float:
        with np.errstate(divide="ignore", invalid="ignore"):
            q = (1 - s) * d + s
            return 0.5 * _sum(np.log(q)) + 0.5 * _sum(ztv2 / q)

    return brent_fmin(nll, 0.0, 1.0)


def _mix_weights(llik: np.ndarray) -> np.ndarray:
    """Maximum-likelihood mixture weights for a (rows x components) log-likelihood matrix.
    susieR uses mixsqp; this is the same algorithm in outline (Kim et al. 2020): minimise
    f(x) = -mean(log(L x)) + sum(x) over x >= 0 by sequential quadratic programming, each
    QP solved as a non-negative least-squares problem, with a backtracking line search."""
    from scipy.linalg import cholesky, solve_triangular
    from scipy.optimize import nnls

    Lm = np.exp(llik)
    k = Lm.shape[1]
    x = np.full(k, 1 / k)

    def f(x: np.ndarray) -> float:
        return float(-np.mean(np.log(Lm @ x)) + x.sum())

    fx = f(x)
    for _ in range(1000):
        u = 1 / (Lm @ x)
        g = -(Lm.T @ u) / len(u) + 1
        A = Lm * u[:, None]
        H = A.T @ A / len(u)
        H[np.diag_indices(k)] += 1e-10 * max(np.trace(H) / k, 1e-300)  # near-collinear grid columns
        c = g - H @ x  # QP: min 1/2 y'Hy + c'y, y >= 0
        C = cholesky(H, lower=False)  # not cho_factor: it leaves garbage below the diagonal
        b = -solve_triangular(C, c, trans="T", lower=False)
        y, _ = nnls(C, b, maxiter=50 * k)
        dvec = y - x
        t, gd = 1.0, float(g @ dvec)
        while t > 1e-12:
            xn = x + t * dvec
            fn_ = f(xn)
            if fn_ <= fx + 0.01 * t * gd:
                break
            t /= 2
        else:
            break
        done = fx - fn_ < 1e-15 * max(1.0, abs(fx))
        x, fx = xn, fn_
        if done:
            break
    return x / x.sum()


def kriging_rss(z: np.ndarray, R: np.ndarray, n: float, s: float | None = None,
                r_tol: float = 1e-8) -> pd.DataFrame:
    """``kriging_rss``: expected z of each variant given the others, and a likelihood-ratio
    test for an allele flip. ``flagged`` is susieR's plot rule: logLR > 2 and |z| > 2."""
    z0 = np.nan_to_num(np.array(z, float))
    if s is None:
        s = estimate_s_rss(z0, R, n, r_tol)
    if s > 1:
        s = 0.8
    elif s < 0:
        raise GenorError("s must be non-negative", code="bad_param")
    d, U = _eigen(R, r_tol)
    zz = np.sqrt((n - 1) / (z0**2 + n - 2)) * z0
    with np.errstate(divide="ignore"):
        dinv = 1 / ((1 - s) * d + s)
    dinv[np.isinf(dinv)] = 0
    P = (U * dinv) @ U.T
    pd_ = np.diag(P)
    condmean = -(1 / pd_) * (P @ zz - pd_ * zz)
    condvar = 1 / pd_
    zsd = (zz - condmean) / np.sqrt(condvar)
    a_min = 0.8
    a_max = 2.0 if np.max(zsd**2) < 1 else 2 * math.sqrt(np.max(zsd**2))
    npoint = math.ceil(math.log2(a_max / a_min) / math.log2(1.05))
    grid = 1.05 ** np.arange(-npoint, 1) * a_max
    sdm = np.sqrt(condvar)[:, None] * grid[None, :]
    ll = _dnorm_log((zz - condmean)[:, None], sdm)
    lf = ll.max(axis=1)
    w = _mix_weights(ll - lf[:, None])
    l0 = np.log(np.exp(ll - lf[:, None]) @ (w + 1e-15)) + lf
    ll1 = _dnorm_log((zz + condmean)[:, None], sdm)
    lf1 = ll1.max(axis=1)
    l1 = np.log(np.exp(ll1 - lf1[:, None]) @ (w + 1e-15)) + lf1
    lr = l1 - l0
    return pd.DataFrame({"z": zz, "condmean": condmean, "condvar": condvar, "z_std_diff": zsd,
                         "logLR": lr, "flagged": (lr > 2) & (np.abs(zz) > 2)})


# ------------------------------------------------------------------ coloc-SuSiE


def _logsum(x: np.ndarray) -> float:
    m = float(np.max(x))
    return m + math.log(_sum(np.exp(x - m)))


def combine_abf(l1: np.ndarray, l2: np.ndarray, p1: float, p2: float, p12: float) -> np.ndarray:
    """coloc's ``combine.abf``: posteriors of H0..H4 from two vectors of log BFs."""
    lsum = l1 + l2
    a, b = _logsum(l1) + _logsum(l2), _logsum(lsum)
    mx = max(a, b)
    with np.errstate(invalid="ignore", divide="ignore"):
        ldiff = mx + math.log(math.exp(a - mx) - math.exp(b - mx)) if a > b else (-math.inf if a == b else math.nan)
    labf = np.array([0.0, math.log(p1) + _logsum(l1), math.log(p2) + _logsum(l2),
                     math.log(p1) + math.log(p2) + ldiff, math.log(p12) + b])
    return np.exp(labf - _logsum(labf))


def coloc_bf_bf(bf1: np.ndarray, bf2: np.ndarray, snps: list[str], p1: float = 1e-4, p2: float = 1e-4,
                p12: float = 5e-6) -> tuple[pd.DataFrame, np.ndarray]:
    """``coloc.bf_bf`` for two sets of per-effect log BFs over the same variants (no null
    column, so posterior trimming never drops a pair). Rows in coloc's order:
    i (trait-1 effect) varies fastest."""
    rows, pp4 = [], []
    for j in range(bf2.shape[0]):
        for i in range(bf1.shape[0]):
            lsum = bf1[i] + bf2[j]
            pp4.append(np.exp(lsum - _logsum(lsum)))
            pp = combine_abf(bf1[i], bf2[j], p1, p2, p12)
            rows.append({"nsnps": len(snps), "hit1": snps[int(np.argmax(bf1[i]))],
                         "hit2": snps[int(np.argmax(bf2[j]))],
                         **{f"PP.H{h}": float(pp[h]) for h in range(5)}, "i": i, "j": j})
    return pd.DataFrame(rows), np.array(pp4)


def coloc_susie(s1: dict[str, Any], s2: dict[str, Any], snps: list[str], p1: float = 1e-4,
                p2: float = 1e-4, p12: float = 5e-6) -> pd.DataFrame:
    """``coloc.susie`` on two fits over the same variants: every pair of credible sets."""
    c1, c2 = s1["sets"]["cs_index"], s2["sets"]["cs_index"]
    if not c1 or not c2:
        return pd.DataFrame()
    res, _ = coloc_bf_bf(s1["lbf_variable"][c1], s2["lbf_variable"][c2], snps, p1, p2, p12)
    res["idx1"] = [c1[i] + 1 for i in res["i"]]  # 1-based effect index, as susieR's L<k> names
    res["idx2"] = [c2[j] + 1 for j in res["j"]]
    return res.drop(columns=["i", "j"])


# ------------------------------------------------------------------ LD from a PLINK panel

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROME_MAF = 0.42  # as genor.sumstats.harmonise


def read_vcor_bin(prefix: Path) -> tuple[list[str], np.ndarray]:
    """Read PLINK 2's ``--r-unphased square ref-based bin`` output (float64, row-major)."""
    ids = Path(f"{prefix}.unphased.vcor1.bin.vars").read_text().split()
    R = np.fromfile(f"{prefix}.unphased.vcor1.bin", dtype="<f8").reshape(len(ids), len(ids))
    return ids, R


def plink_r(bfile: str, ids_file: Path, out: Path, chrom: str | None = None) -> tuple[list[str], np.ndarray, pd.Series]:
    """Signed r (REF-allele based) between the listed variants, and the panel frequency of A1."""
    from genor import backends

    backends.run("plink2", ["--bfile", bfile, *(["--chr", chrom] if chrom else []), "--extract", str(ids_file),
                            "--freq", "--r-unphased", "square", "ref-based", "bin", "--out", str(out)],
                 log=out.parent / "plink_ld.log")
    ids, R = read_vcor_bin(out)
    fr = pd.read_csv(f"{out}.afreq", sep="\t").set_index("ID")["ALT_FREQS"]  # PLINK 2 ALT = .bim A1
    return ids, R, fr


def align_to_panel(d: pd.DataFrame, bim: pd.DataFrame, freq: pd.Series | None) -> tuple[pd.DataFrame, dict[str, int]]:
    """Align trait z-scores to the panel's A1 allele (``.bim`` column 5, PLINK 2's ALT).

    ``d`` has variant_id, effect_allele, other_allele, z, optional effect_allele_frequency.
    ``bim`` has id, a1, a2. ``freq`` is the panel frequency of a1 indexed by id.
    PLINK 2 ``ref-based`` r is the correlation of REF (a2) dosages, which equals the
    correlation of a1 dosages, so z for a1 matches the matrix sign.
    """
    m = d.merge(bim, left_on="variant_id", right_on="id", how="inner")
    ea, oa = m["effect_allele"].str.upper(), m["other_allele"].str.upper()
    a1, a2 = m["a1"].str.upper(), m["a2"].str.upper()
    comp = lambda s: s.map(COMPLEMENT)  # noqa: E731
    same = (ea == a1) & (oa == a2)
    swap = (ea == a2) & (oa == a1)
    strand = (ea == comp(a1)) & (oa == comp(a2)) & ~same & ~swap
    strand_swap = (ea == comp(a2)) & (oa == comp(a1)) & ~same & ~swap & ~strand
    ok = same | swap | strand | strand_swap
    sign = np.where(swap | strand_swap, -1.0, 1.0)
    pal = comp(a1).eq(a2)
    drop_pal = pd.Series(False, index=m.index)
    flipped_pal = pd.Series(False, index=m.index)
    if pal.any():
        fa = m["effect_allele_frequency"] if "effect_allele_frequency" in m else pd.Series(np.nan, index=m.index)
        fa = pd.Series(np.where(sign < 0, 1 - fa, fa), index=m.index)  # trait freq of a1 after label alignment
        fb = m["id"].map(freq) if freq is not None else pd.Series(np.nan, index=m.index)
        maf = np.minimum(fa, 1 - fa)
        drop_pal = pal & ((maf > PALINDROME_MAF) | fa.isna() | fb.isna())
        flipped_pal = pal & ~drop_pal & ((fa < 0.5) != (fb < 0.5))
        sign = np.where(flipped_pal, -sign, sign)
    keep = ok & ~drop_pal
    out = m[keep].copy()
    out["z"] = out["z"].to_numpy() * sign[keep.to_numpy()]
    out["effect_allele"], out["other_allele"] = out["a1"], out["a2"]
    counts = {"n_by_id": int(len(m)), "allele_mismatch_dropped": int((~ok).sum()),
              "palindromic": int(pal.sum()), "palindromic_dropped": int((drop_pal & ok).sum()),
              "palindromic_flipped_by_frequency": int((flipped_pal & ok).sum()),
              "flipped_to_panel_allele": int((keep & (sign < 0)).sum())}
    return out.drop(columns=["id", "a1", "a2"]), counts


MIN_OVERLAP = 0.5  # below: error (half the region's variants would be invisible to SuSiE)
WARN_OVERLAP = 0.9  # below: warning
MAX_VARIANTS = 10_000  # an R matrix of 10k x 10k doubles is 800 MB


def _read_bim(path: Path, chrom: str | None) -> pd.DataFrame:
    bim = pd.read_csv(path, sep="\t", header=None, dtype={0: str, 1: str},
                      names=["chr", "id", "cm", "pos", "a1", "a2"]).drop(columns="cm")
    if chrom is not None:
        bim = bim[bim["chr"] == chrom]
    return bim[~bim["id"].duplicated(keep=False)]  # ambiguous IDs (multi-allelic splits) dropped


def panel_ld(d: pd.DataFrame, meta: Any, work: Path, panel: str | None) -> tuple[pd.DataFrame, np.ndarray, dict[str, Any]]:
    """Signed LD matrix for the region's variants from the 1000 Genomes panel matching the
    trait's ancestry, with the trait's z-scores aligned to the panel's A1 allele.

    PLINK 2 ``--r-unphased square ref-based bin``: r between REF-allele (``.bim`` A2)
    dosages; since flipping both variants of a pair leaves r unchanged this is also the
    correlation of A1 dosages, so z for A1 matches the sign of R. Proven against
    dosages exported from the panel in ``tests/test_susie_ld.py``.
    """
    from genor import backends, refdata
    from genor.guards import check_ancestry, check_build
    from genor.methods.clump import AUTOSOMES, COMPONENTS, panel_ancestry, panel_for

    panel = panel_for(meta, panel)
    e = refdata.entry(panel)
    anc = panel_ancestry(e, meta.ancestry)
    check_ancestry(meta.ancestry, anc, f"the LD panel '{panel}'")
    check_build(meta.build, e["build"], f"the LD panel '{panel}'")
    single = bool(e.get("panels"))
    try:
        prefix = refdata.plink_prefix(panel, anc if single else None)
        exe = backends.require("plink2")
    except GenorError as err:
        if err.code in ("refdata_missing", "backend_missing") and anc in COMPONENTS:
            raise GenorError(err.message, code=err.code,
                             hint=f"SuSiE needs PLINK 2 and the {panel} LD panel. Ask the user, then run: "
                                  f"genor setup {COMPONENTS[anc]} --yes  ({err.hint})") from err
        raise
    chrom = str(d["chromosome"].iloc[0])
    if single and chrom not in AUTOSOMES:
        raise GenorError(f"The {panel} panel holds autosomes only (region is on {chrom}).",
                         code="chromosome_not_in_panel")
    bfile = prefix if single else f"{prefix}{chrom}"
    if not Path(f"{bfile}.bed").exists():
        raise GenorError(f"No panel genotypes for chromosome {chrom} in {panel}.", code="chromosome_not_in_panel")
    if "variant_id" not in d or not d["variant_id"].astype(str).str.startswith("rs").any():
        raise GenorError("Matching to the 1000 Genomes panel uses rsIDs; this trait has none.",
                         code="ld_needs_rsid", hint="Reload the summary statistics with an rsID column.")
    bim = _read_bim(Path(f"{bfile}.bim"), chrom if single else None)
    bim = bim[bim["id"].isin(set(d["variant_id"].astype(str)))]
    work.mkdir(parents=True, exist_ok=True)
    ids_file = work / "panel_ids.txt"
    ids_file.write_text("\n".join(bim["id"]) + "\n")
    info: dict[str, Any] = {"panel": panel, "panel_population": anc, "plink2": str(exe),
                            "panel_samples": sum(1 for _ in open(f"{bfile}.fam")),
                            "n_variants_region": int(len(d))}
    if len(bim) < 2:
        raise GenorError(f"Only {len(bim)} of {len(d)} region variants are in the {panel} panel.",
                         code="panel_overlap_too_low", hint="Check that the trait uses rsIDs on GRCh37.")
    if len(bim) > MAX_VARIANTS:
        raise GenorError(f"{len(bim)} variants in the region: the LD matrix would be too large.",
                         code="region_too_large", hint="Use a smaller --window-kb or --region.")
    ids, R, fr = plink_r(bfile, ids_file, work / "ld", chrom if single else None)
    ok = ~np.isnan(R).all(axis=1) & ~np.isnan(np.diag(R))  # monomorphic in the panel
    al, counts = align_to_panel(d.assign(variant_id=d["variant_id"].astype(str)),
                                bim.set_index("id").loc[ids][ok].reset_index()[["id", "a1", "a2"]], fr)
    pos = {v: i for i, v in enumerate(ids)}
    al = al.assign(_i=al["variant_id"].map(pos)).sort_values("_i")
    idx = al.pop("_i").to_numpy()
    R = R[np.ix_(idx, idx)]
    if np.isnan(R).any():
        raise GenorError("PLINK 2 returned missing LD values.", code="ld_failed", hint=str(work / "plink_ld.log"))
    info.update(counts, n_in_panel=int(len(bim)), n_monomorphic_in_panel=int((~ok).sum()),
                n_matched=int(len(al)), fraction_matched=round(len(al) / max(len(d), 1), 4))
    return al.reset_index(drop=True), R, info
