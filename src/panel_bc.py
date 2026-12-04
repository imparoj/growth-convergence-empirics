"""Dynamic-panel estimators that stay reliable when rho is near 1, on a country x period array layout.

Model (5-year periods t, levels Y_s observed at period starts s = 0..T):
    y1_it = rho * y0_it + x_it' beta + eta_i + e_it,   y0_it = Y_{i,t}, y1_it = Y_{i,t+1}

Estimators
    fe       within (LSDV): Nickell-biased down by O(1/T)
    hk       analytic correction rho + (1 + rho)/T (Hahn & Kuersteiner 2002; exact only for pure AR(1))
    hpj      half-panel jackknife (Dhaene & Jochmans 2015): 2*FE - mean(FE on half panels)
    iibc     iterative simulation bias-corrected FE / indirect inference (Everaert & Pozzi 2007;
             Gourieroux, Phillips & Yu 2010): find theta such that FE on data simulated under theta
             reproduces the FE estimate on the real data. Handles regressors and unbalanced panels.
             The serial variant also matches the residual autocorrelation, allowing AR(1) growth shocks.
    tml      transformed (first-difference) ML (Hsiao, Pesaran & Tahmiscioglu 2002), on each country's longest
             contiguous run; the first difference is projected on the whole path of x.

All except pooled OLS assume x strictly exogenous; that is the price of not relying on weak lagged
instruments. 09_monte_carlo.py checks what happens when that and other assumptions fail.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

PERIOD_YEARS = 5


@dataclass
class Panel:
    Y: np.ndarray        # N x (T+1) levels of ln y (NaN when missing)
    X: np.ndarray        # N x T x k regressors for each period
    m: np.ndarray        # N x T bool: equation for period t usable
    ids: np.ndarray      # country codes
    xnames: list

    @property
    def y0(self):
        return self.Y[:, :-1]

    @property
    def y1(self):
        return self.Y[:, 1:]

    def take(self, idx) -> "Panel":
        return Panel(self.Y[idx], self.X[idx], self.m[idx], self.ids[idx], self.xnames)


def from_frame(p: pd.DataFrame, xvars: list, demean_time: bool = True) -> Panel:
    """Build arrays from the 5-year panel (columns countrycode, period, ln_y0, ln_y1, xvars).
    Time effects are removed by cross-sectional demeaning of the *level series* Y_s (so y1_t and y0_{t+1}
    stay the same number) and of each x by period."""
    periods = np.sort(p["period"].unique())
    ids = np.sort(p["countrycode"].unique())
    N, T, k = len(ids), len(periods), len(xvars)
    ci = pd.Index(ids).get_indexer(p["countrycode"])
    ti = pd.Index(periods).get_indexer(p["period"])
    Y = np.full((N, T + 1), np.nan)
    X = np.full((N, T, k), np.nan)
    Y[ci, ti] = p["ln_y0"].values
    Y[ci, ti + 1] = np.where(np.isnan(Y[ci, ti + 1]), p["ln_y1"].values, Y[ci, ti + 1])
    X[ci, ti] = p[xvars].values
    m = ~np.isnan(Y[:, :-1]) & ~np.isnan(Y[:, 1:]) & ~np.isnan(X).any(axis=2)
    if demean_time:
        Y = Y - np.nanmean(np.where(_ext(m), Y, np.nan), axis=0)
        X = X - np.nanmean(np.where(m[..., None], X, np.nan), axis=0)
    keep = m.sum(axis=1) >= 2
    return Panel(Y[keep], X[keep], m[keep], ids[keep], list(xvars))


def _ext(m):
    """Mark levels Y_s that belong to at least one usable equation."""
    e = np.zeros((m.shape[0], m.shape[1] + 1), bool)
    e[:, :-1] |= m
    e[:, 1:] |= m
    return e


def lam(rho):
    """Annual convergence speed from a 5-year AR coefficient; <= 0 means no convergence."""
    rho = np.asarray(rho, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(rho > 0, -np.log(rho) / PERIOD_YEARS, np.inf)


# ------------------------------------------------------------------ within estimator (batched)
def fe(y1, y0, X, m, with_ac=False):
    """Within estimator of (rho, beta). y1, y0: (..., N, T); X: (N, T, k) or (..., N, T, k); m: (N, T).
    Leading batch dims (simulations) are supported. Returns (..., 1 + k); with_ac also returns the pooled
    first-order autocorrelation of the within residuals (the auxiliary statistic for serial correlation)."""
    y0 = np.asarray(y0)
    Xb = np.broadcast_to(X, y0.shape + X.shape[-1:])
    R = np.concatenate([y0[..., None], Xb], axis=-1)
    w = m.astype(float)
    n = w.sum(-1, keepdims=True)
    n = np.where(n > 0, n, 1.0)

    def dm(v, extra=False):
        ww = w[..., None] if extra else w
        v = np.where(ww > 0, v, 0.0)
        mu = v.sum(-2 if extra else -1, keepdims=True) / (n[..., None] if extra else n)
        return (v - mu) * ww

    Rd, yd = dm(R, True), dm(y1)
    A = np.einsum("...ntk,...ntl->...kl", Rd, Rd)
    b = np.einsum("...ntk,...nt->...k", Rd, yd)
    coef = np.linalg.solve(A, b[..., None])[..., 0]
    if not with_ac:
        return coef
    r = (yd - np.einsum("...ntk,...k->...nt", Rd, coef)) * w
    both = w[..., 1:] * w[..., :-1]
    ac = (r[..., 1:] * r[..., :-1] * both).sum((-1, -2)) / (r ** 2).sum((-1, -2))
    return coef, ac


def fe_panel(P: Panel):
    return fe(P.y1, P.y0, P.X, P.m)


def pooled_ols(P: Panel):
    """Pooled OLS with a constant (biased up: eta_i correlated with y0)."""
    m = P.m
    R = np.column_stack([P.y0[m], P.X[m], np.ones(m.sum())])
    return np.linalg.lstsq(R, P.y1[m], rcond=None)[0][:-1]


def hk(P: Panel):
    th = fe_panel(P).copy()
    Tbar = P.m.sum(1)[P.m.sum(1) >= 2].mean()
    th[0] = th[0] + (1 + th[0]) / Tbar
    return th


def hpj(P: Panel):
    """Half-panel jackknife; for odd T the two half-splits are averaged (Dhaene & Jochmans 2015)."""
    T = P.m.shape[1]
    full = fe_panel(P)
    splits = [T // 2] if T % 2 == 0 else [T // 2, T // 2 + 1]
    halves = []
    for c in splits:
        for sl in (slice(0, c), slice(c, T)):
            mm = np.zeros_like(P.m)
            mm[:, sl] = P.m[:, sl]
            mm &= (mm.sum(1) >= 2)[:, None]
            halves.append(fe(P.y1, P.y0, P.X, mm))
    return 2 * full - np.mean(halves, axis=0)


# ------------------------------------------------------------------ simulation bias correction
def ar1_shocks(m, eps, phi):
    """Turn innovations eps (R, N, T) into AR(1) shocks along each contiguous run, stationary at run start."""
    e = np.empty_like(eps)
    for t in range(eps.shape[-1]):
        cont = m[:, t - 1] if t > 0 else np.zeros(m.shape[0], bool)
        prev = e[..., t - 1] if t > 0 else 0.0
        e[..., t] = np.where(cont, phi * prev + eps[..., t], eps[..., t] / np.sqrt(1 - phi ** 2))
    return e


def simulate(P: Panel, theta, E, eta, Y0=None):
    """Recursively generate y under theta. Each contiguous run starts from Y0 (default: the observed level).
    E: (R, N, T) shocks; Y0: (N, T) or (R, N, T) starting levels. Returns (y1, y0) of shape (R, N, T)."""
    rho, beta = theta[0], theta[1:]
    R_, N, T = E.shape
    xb = np.einsum("ntk,k->nt", np.nan_to_num(P.X), beta)
    Y0 = np.nan_to_num(P.y0) if Y0 is None else Y0
    Y0 = np.broadcast_to(Y0, (R_, N, T))
    y0 = np.zeros((R_, N, T))
    y1 = np.zeros((R_, N, T))
    for t in range(T):
        cont = P.m[:, t - 1] if t > 0 else np.zeros(N, bool)
        y0[:, :, t] = np.where(cont, y1[:, :, t - 1], Y0[:, :, t]) if t > 0 else Y0[:, :, t]
        y1[:, :, t] = rho * y0[:, :, t] + xb[:, t] + eta + E[:, :, t]
    return y1, y0


def iibc(P: Panel, R: int = 50, iters: int = 40, tol: float = 1e-5, seed: int = 0, serial: bool = False,
         return_path=False):
    """Indirect-inference bias-corrected FE. Shocks: wild (Rademacher) bootstrap of the residuals under the
    current theta, with common random numbers across iterations.

    Initial conditions matter for the Nickell bias when rho is near 1. The estimated fixed effect
    eta_hat_i = eta_i + mean(e_i) carries the country's average shock, so starting each simulated run at the
    observed level would overstate how far countries start from their steady state (and under-correct).
    Instead each run starts at the estimated steady state plus a deviation whose variance is corrected for
    that noise: var(d) = var(d_hat) - var(mean e_i) / (1 - rho)^2.

    serial=True adds AR(1) growth shocks e_t = phi e_{t-1} + eps_t: phi is the extra parameter and the
    autocorrelation of the within residuals the extra auxiliary statistic. Returns (rho, beta..., phi)."""
    rng = np.random.default_rng(seed)
    target = fe_panel(P)
    if serial:
        c, ac = fe(P.y1, P.y0, P.X, P.m, with_ac=True)
        target = np.r_[c, ac]
    N, T = P.m.shape
    signs = rng.choice([-1.0, 1.0], size=(R, N, T))
    zdev = rng.standard_normal((R, N))
    first = np.argmax(P.m, axis=1)
    theta = np.r_[target[:-1], 0.0] if serial else target.copy()
    w = P.m.astype(float)
    n = np.maximum(w.sum(1), 1)
    Tn = np.where(n > 1, n / np.maximum(n - 1, 1), 1.0)       # dof rescale of within residuals
    Xn = np.nan_to_num(P.X)
    xbar = (Xn * w[..., None]).sum(1) / n[:, None]
    prev_ok = np.zeros_like(P.m)
    prev_ok[:, 1:] = P.m[:, 1:] & P.m[:, :-1]
    path = [theta.copy()]
    for _ in range(iters):
        coef, phi = (theta[:-1], theta[-1]) if serial else (theta, 0.0)
        u = np.where(P.m, P.y1 - coef[0] * P.y0 - np.einsum("ntk,k->nt", Xn, coef[1:]), 0.0)
        eta = u.sum(1) / n
        e = (u - eta[:, None]) * w * np.sqrt(Tn)[:, None]
        if serial:                                            # innovations; run starts scaled to innovation sd
            lag = np.zeros_like(e)
            lag[:, 1:] = e[:, :-1]
            e = np.where(prev_ok, e - phi * lag, e * np.sqrt(1 - phi ** 2)) * w
        gap = max(1 - coef[0], 0.02)
        ss = (eta + xbar @ coef[1:]) / gap
        d_hat = P.y0[np.arange(N), first] - ss
        s2 = (e ** 2).sum() / w.sum() / (1 - phi ** 2)
        lrv = s2 * (1 + phi) / (1 - phi)                       # long-run variance of the mean shock
        v_d = max(d_hat.var() - np.mean(lrv / n) / gap ** 2, 0.0)
        Y0 = np.broadcast_to(np.nan_to_num(P.y0), (R, N, T)).copy()
        Y0[:, np.arange(N), first] = ss + d_hat.mean() + np.sqrt(v_d) * zdev
        E = signs * e
        if serial:
            E = ar1_shocks(P.m, E, phi)
        y1s, y0s = simulate(P, coef, E, eta, Y0)
        if serial:
            c, ac = fe(y1s, y0s, P.X, P.m, with_ac=True)
            sim = np.r_[c.mean(0), ac.mean()]
        else:
            sim = fe(y1s, y0s, P.X, P.m).mean(0)
        step = target - sim
        theta = theta + step
        if serial:
            theta[-1] = np.clip(theta[-1], -0.8, 0.9)
        path.append(theta.copy())
        if np.max(np.abs(step)) < tol:
            break
    return (theta, np.array(path)) if return_path else theta


def iibc_serial(P: Panel):
    return iibc(P, serial=True)[:-1]


# ------------------------------------------------------------------ transformed ML
def _runs(m_row):
    """Longest contiguous run of True in a boolean vector -> (start, end_inclusive) or None."""
    best, cur = None, None
    for t, v in enumerate(m_row):
        if v:
            cur = (cur[0], t) if cur else (t, t)
            if best is None or cur[1] - cur[0] > best[1] - best[0]:
                best = cur
        else:
            cur = None
    return best


def tml(P: Panel, return_extra=False):
    """Transformed MLE (HPT 2002). First-differenced model; the first difference is projected on a
    constant, x at the run start (deviated from its run mean) and every later x difference, with Var = omega*sigma^2 and Cov with the next
    differenced error = -sigma^2. sigma^2 and the coefficients are concentrated out; omega is searched."""
    k = P.X.shape[2]
    blocks = []
    for i in range(P.m.shape[0]):
        r = _runs(P.m[i])
        if r is None or r[1] - r[0] < 1:
            continue
        a, b = r
        y1, y0, X = P.y1[i, a:b + 1], P.y0[i, a:b + 1], P.X[i, a:b + 1]
        L = b - a + 1
        dX = np.diff(X, axis=0)
        d = np.r_[y1[0] - y0[0], np.diff(y1)]
        blocks.append((d, y0, X, dX, L))
    Lmax = max(L for *_, L in blocks)
    q = k + k * (Lmax - 1)                       # initial projection: x_a - xbar and every later dx
    blocks_ = []
    for d, y0, X, dX, L in blocks:
        W = np.zeros((L, 1 + q + 1 + k))
        W[0, 0] = 1.0
        proj = np.zeros(q)
        proj[:k] = X[0] - X.mean(0)
        proj[k:k + dX.size] = dX.ravel()
        W[0, 1:1 + q] = proj
        W[1:, 1 + q] = np.diff(y0)
        W[1:, 2 + q:] = dX
        blocks_.append((d, W, L))
    blocks = blocks_
    Ls = sorted({L for *_, L in blocks})
    ntot = sum(L for *_, L in blocks)

    def omega_star(L, om):
        O = 2 * np.eye(L) - np.eye(L, k=1) - np.eye(L, k=-1)
        O[0, 0] = om
        return O

    def solve(om):
        inv = {L: np.linalg.inv(omega_star(L, om)) for L in Ls}
        A = sum(W.T @ inv[L] @ W for d, W, L in blocks)
        c = sum(W.T @ inv[L] @ d for d, W, L in blocks)
        th = np.linalg.solve(A, c)
        ssr = sum((d - W @ th) @ inv[L] @ (d - W @ th) for d, W, L in blocks)
        logdet = sum(np.log(1 + L * (om - 1)) for *_, L in blocks)    # |Omega*| = 1 + L(omega-1)
        s2 = ssr / ntot
        return th, s2, 0.5 * logdet + 0.5 * ntot * np.log(s2)

    lo = 1 - 1 / max(Ls) + 1e-6
    res = minimize_scalar(lambda z: solve(lo + np.exp(z))[2], bounds=(-12, 5), method="bounded")
    om = lo + np.exp(res.x)
    th, s2, _ = solve(om)
    out = th[-(1 + k):]
    return (out, {"omega": om, "sigma2": s2, "N": len(blocks)}) if return_extra else out


ESTIMATORS = {
    "Pooled OLS": pooled_ols,
    "Within FE": fe_panel,
    "FE + analytic HK correction": hk,
    "Half-panel jackknife": hpj,
    "Simulation bias-corrected FE": iibc,
    "Sim. BC-FE, AR(1) shocks": iibc_serial,
    "Transformed ML": tml,
}


def country_bootstrap(P: Panel, fn, B: int, seed: int = 1):
    """Resample countries with replacement; returns (B, 1+k) estimates."""
    rng = np.random.default_rng(seed)
    N = P.m.shape[0]
    return np.array([fn(P.take(rng.integers(0, N, N))) for _ in range(B)])
