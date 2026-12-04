"""Dynamic-panel growth regressions on 5-year intervals (Islam 1995; Caselli, Esquivel & Lefort 1996;
Bond, Hoeffler & Temple 2001).

ln y_{i,t+1} = rho ln y_{i,t} + b1 ln s_k + b2 ln(n+g+d) + eta_i + tau_t + e_it,   lambda = -ln(rho)/5

Pooled OLS is biased up (eta_i correlated with ln y_it); within FE biased down (Nickell, T small),
so credible GMM estimates of rho should fall between them. Time effects are removed by cross-sectional
demeaning each period. GMM here is implemented from scratch (collapsed instruments a la Roodman 2009) so
the mechanics are visible. Reported: one-step estimates with cluster-robust SEs, two-step estimates with
Windmeijer (2005) corrected SEs, and Arellano-Bond AR(1)/AR(2) tests that include the estimation-error
terms (the naive versions are kept as *_naive for comparison). 11_bootstrap_coverage.py checks the
coverage of these intervals and the size of the AR(2) test in simulated panels.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from linearmodels.panel import PanelOLS, PooledOLS

from common import OIL
from utils import compare_to_benchmark, header, load_panel, save_table, section

XVARS = ["ln_sk", "ln_ngd"]
LAGS_Y = (1, 3)     # instruments for lagged ln y in differences: L_{t-1}..L_{t-3}
LAGS_X = (2, 3)     # endogenous x: x_{t-2}..x_{t-3}


def prepare() -> pd.DataFrame:
    p = load_panel(five_year=True)
    p = p[~p.countrycode.isin(OIL)].dropna(subset=["ln_y0", "ln_y1"] + XVARS)
    for c in ["ln_y1", "ln_y0"] + XVARS:                        # remove common time effects
        p[c] = p[c] - p.groupby("period")[c].transform("mean")
    p["t"] = ((p["period"] - 1960) // 5).astype(int)
    return p.sort_values(["countrycode", "t"])


def build_gmm(p: pd.DataFrame, system: bool):
    """Return per-country lists of (y, X, Z, H, eq_type, t)."""
    T = p["t"].max() + 1
    nzy = LAGS_Y[1] - LAGS_Y[0] + 1
    nzx = (LAGS_X[1] - LAGS_X[0] + 1) * len(XVARS)
    nz_diff, nz_lev = nzy + nzx, (1 + len(XVARS) if system else 0) + (1 if system else 0)
    groups = []
    for _, g in p.groupby("countrycode"):
        a = {v: np.full(T, np.nan) for v in ["ln_y1", "ln_y0"] + XVARS}
        for v in a:
            a[v][g["t"].values] = g[v].values
        rows_y, rows_X, rows_Z, kinds, ts = [], [], [], [], []
        for t in range(1, T):     # differenced equations
            dy = a["ln_y1"][t] - a["ln_y1"][t - 1]
            dX = [a["ln_y0"][t] - a["ln_y0"][t - 1]] + [a[x][t] - a[x][t - 1] for x in XVARS]
            if np.isnan(dy) or np.isnan(dX).any():
                continue
            z = [a["ln_y0"][t - s] if t - s >= 0 else np.nan for s in range(LAGS_Y[0], LAGS_Y[1] + 1)]
            for x in XVARS:
                z += [a[x][t - s] if t - s >= 0 else np.nan for s in range(LAGS_X[0], LAGS_X[1] + 1)]
            z = np.nan_to_num(np.array(z))
            rows_y.append(dy); rows_X.append(dX); rows_Z.append(np.r_[z, np.zeros(nz_lev)]); kinds.append("d"); ts.append(t)
        if system:
            for t in range(1, T):     # level equations, instruments: lagged differences
                yv, Xv = a["ln_y1"][t], [a["ln_y0"][t]] + [a[x][t] for x in XVARS]
                if np.isnan(yv) or np.isnan(Xv).any():
                    continue
                z = [a["ln_y0"][t] - a["ln_y0"][t - 1]] + [a[x][t - 1] - a[x][t - 2] if t >= 2 else np.nan for x in XVARS]
                z = np.r_[np.nan_to_num(np.array(z)), 1.0]            # constant for levels
                rows_y.append(yv); rows_X.append(Xv); rows_Z.append(np.r_[np.zeros(nz_diff), z]); kinds.append("l"); ts.append(t)
        if not rows_y:
            continue
        kinds = np.array(kinds)
        n = len(kinds)
        H = np.eye(n)
        di = np.where(kinds == "d")[0]
        tt = np.array(ts)
        for i in di:
            H[i, i] = 2.0
            for j in di:
                if abs(tt[i] - tt[j]) == 1:
                    H[i, j] = -1.0
        groups.append((np.array(rows_y), np.array(rows_X), np.array(rows_Z), H, kinds, tt))
    return groups


def windmeijer(groups, res1, Zx, W2, g2, V1, V2):
    """Windmeijer (2005) finite-sample corrected variance of the two-step estimator.

    The two-step weight W2 = S(b1)^-1 is built from one-step residuals, and the textbook variance
    V2 = (Zx' W2 Zx)^-1 ignores that W2 is estimated; with many instruments relative to groups it is far
    too small. Column p of D is d b2 / d b1_p = -V2 Zx' W2 (dS/db_p) W2 g(b2), and
    Var_c(b2) = V2 + D V2 + V2 D' + D V1 D', with V1 the robust one-step variance."""
    k = Zx.shape[1]
    D = np.empty((k, k))
    a = W2 @ g2
    for p in range(k):
        dS = np.zeros_like(W2)
        for (_, X, Z, _, _, _), e in zip(groups, res1):       # dS/db_p = -sum Z'(x_p e' + e x_p')Z
            ze, zx = Z.T @ e, Z.T @ X[:, p]
            dS -= np.outer(zx, ze) + np.outer(ze, zx)
        D[:, p] = -V2 @ Zx.T @ W2 @ dS @ a
    return V2 + D @ V2 + V2 @ D.T + D @ V1 @ D.T, D


def ar_tests(groups, res, M, j):
    """Arellano-Bond AR(j) test on the differenced residuals, as (z_corrected, z_naive).

    The statistic sum_i q_i, q_i = sum_t w_it w_i,t-j, is evaluated at the estimated b. The naive variance
    sum_i q_i^2 treats the residuals as known errors. The corrected one adds the estimation-error terms of
    Arellano & Bond (1991) by the delta method: psi_i = q_i + G M Z_i' e_i, where b_hat - b = M sum_i Z_i'e_i
    and G = dN/db = -sum_i sum_t (dX_t w_t-j + dX_t-j w_t)."""
    q = np.empty(len(groups))
    G = np.zeros(M.shape[0])
    for i, ((_, X, _, _, kind, tt), e) in enumerate(zip(groups, res)):
        d = kind == "d"
        w, dX, td = e[d], X[d], tt[d]
        pos = {t: r for r, t in enumerate(td)}
        pairs = [(pos[t], pos[t - j]) for t in td if t - j in pos]
        q[i] = sum(w[a] * w[b] for a, b in pairs)
        for a, b in pairs:
            G -= dX[a] * w[b] + dX[b] * w[a]
    num = q.sum()
    zeta = np.array([Z.T @ e for (_, _, Z, _, _, _), e in zip(groups, res)])   # groups x instruments
    psi = q + zeta @ M.T @ G
    den_c, den_n = (psi ** 2).sum(), (q ** 2).sum()
    return (num / np.sqrt(den_c) if den_c > 0 else np.nan, num / np.sqrt(den_n) if den_n > 0 else np.nan)


def gmm(groups, names, inference: bool = True):
    """One-step and two-step GMM. inference=False skips the Windmeijer and AR(m) computations
    (the Monte Carlo in 09 only needs the coefficients)."""
    Zx = sum(Z.T @ X for _, X, Z, _, _, _ in groups)
    Zy = sum(Z.T @ y for y, _, Z, _, _, _ in groups)
    W1 = np.linalg.pinv(sum(Z.T @ H @ Z for _, _, Z, H, _, _ in groups))
    A = Zx.T @ W1 @ Zx
    b1 = np.linalg.solve(A, Zx.T @ W1 @ Zy)
    res = [y - X @ b1 for y, X, _, _, _, _ in groups]
    S = sum(Z.T @ np.outer(e, e) @ Z for (_, _, Z, _, _, _), e in zip(groups, res))
    Ainv = np.linalg.inv(A)
    V1 = Ainv @ Zx.T @ W1 @ S @ W1 @ Zx @ Ainv
    W2 = np.linalg.pinv(S)
    V2 = np.linalg.inv(Zx.T @ W2 @ Zx)
    b2 = V2 @ Zx.T @ W2 @ Zy
    res2 = [y - X @ b2 for y, X, _, _, _, _ in groups]
    g = sum(Z.T @ e for (_, _, Z, _, _, _), e in zip(groups, res2))
    J = float(g @ W2 @ g)
    L = Zx.shape[0] - np.sum(~Zx.any(axis=1))
    df_J = int(L - len(b1))
    out = {"coef": pd.Series(b1, names), "se": pd.Series(np.sqrt(np.diag(V1)), names),
           "coef_2step": pd.Series(b2, names), "N_groups": len(groups),
           "N_obs": int(sum(len(y) for y, *_ in groups)), "instruments": int(L),
           "hansen_J": J, "hansen_df": df_J, "hansen_p": float(stats.chi2.sf(J, df_J)) if df_J > 0 else np.nan}
    if not inference:
        return out
    Vc, _ = windmeijer(groups, res, Zx, W2, g, V1, V2)
    out["se_2step_naive"] = pd.Series(np.sqrt(np.diag(V2)), names)
    out["se_2step"] = pd.Series(np.sqrt(np.diag(Vc)), names)
    M1 = Ainv @ Zx.T @ W1                                   # one-step influence: b1 - b = M1 sum Z_i'e_i
    for jj in (1, 2):                                       # AR tests on the one-step residuals (the reported fit)
        zc, zn = ar_tests(groups, res, M1, jj)
        out[f"AR{jj}_z"], out[f"AR{jj}_p"] = zc, float(2 * stats.norm.sf(abs(zc)))
        out[f"AR{jj}_z_naive"], out[f"AR{jj}_p_naive"] = zn, float(2 * stats.norm.sf(abs(zn)))
    return out


def main() -> None:
    header("06  Dynamic panel growth regressions")
    p = prepare()
    print(f"5-yr panel: {len(p)} obs, {p.countrycode.nunique()} countries, periods {p.period.min()}-{p.period.max()}")
    names = ["ln_y0"] + XVARS
    rows = []
    pp = p.set_index(["countrycode", "period"])
    pooled = PooledOLS(pp["ln_y1"], pp[names].assign(const=1.0)).fit(cov_type="clustered", cluster_entity=True)
    fe = PanelOLS(pp["ln_y1"], pp[names], entity_effects=True).fit(cov_type="clustered", cluster_entity=True)
    for lab, m in [("Pooled OLS (biased up)", pooled), ("Within FE (Nickell, biased down)", fe)]:
        rows.append({"estimator": lab, "rho": m.params["ln_y0"], "se_rho": m.std_errors["ln_y0"],
                     "ln_sk": m.params["ln_sk"], "ln_ngd": m.params["ln_ngd"], "N_obs": int(m.nobs)})
    for lab, system in [("Difference GMM (Arellano-Bond)", False), ("System GMM (Blundell-Bond)", True)]:
        r = gmm(build_gmm(p, system), names)
        rows.append({"estimator": lab, "rho": r["coef"]["ln_y0"], "se_rho": r["se"]["ln_y0"],
                     "ln_sk": r["coef"]["ln_sk"], "ln_ngd": r["coef"]["ln_ngd"], "N_obs": r["N_obs"],
                     "rho_2step": r["coef_2step"]["ln_y0"], "se_rho_2step": r["se_2step"]["ln_y0"],
                     "se_rho_2step_naive": r["se_2step_naive"]["ln_y0"], "instruments": r["instruments"],
                     "N_groups": r["N_groups"], "hansen_p": r["hansen_p"], "AR1_p": r["AR1_p"], "AR2_p": r["AR2_p"],
                     "AR2_p_naive": r["AR2_p_naive"]})
    tab = pd.DataFrame(rows).set_index("estimator")
    tab["lambda"] = -np.log(tab["rho"]) / 5
    z = 1.6449                                   # 90% interval for rho, mapped to lambda (monotone)
    with np.errstate(invalid="ignore"):
        tab["lambda_lo"] = -np.log(tab["rho"] + z * tab["se_rho"]) / 5
        tab["lambda_hi"] = -np.log((tab["rho"] - z * tab["se_rho"]).clip(lower=1e-12)) / 5
    section("Estimates (time effects removed; clustered / one-step robust SE; two-step SE Windmeijer-corrected)")
    save_table(tab, "06_dynamic_panel")

    lo, hi = tab.loc["Within FE (Nickell, biased down)", "rho"], tab.loc["Pooled OLS (biased up)", "rho"]
    section("Diagnostics")
    for est in ["Difference GMM (Arellano-Bond)", "System GMM (Blundell-Bond)"]:
        r = tab.loc[est]
        inside = lo <= r["rho"] <= hi
        print(f"{est}: rho={r['rho']:.3f} {'inside' if inside else 'OUTSIDE'} [FE {lo:.3f}, OLS {hi:.3f}]; "
              f"AR(2) p={r['AR2_p']:.2f}; Hansen p={r['hansen_p']:.2f}; instruments {int(r['instruments'])} "
              f"vs {int(r['N_groups'])} groups")
        print(f"   two-step rho={r['rho_2step']:.3f}: SE {r['se_rho_2step_naive']:.3f} naive -> "
              f"{r['se_rho_2step']:.3f} Windmeijer; AR(2) p {r['AR2_p_naive']:.3f} naive -> {r['AR2_p']:.3f} corrected")
    print("Difference GMM is known to be weakly identified when rho is near 1 (Blundell & Bond 1998);"
          " if it falls near/below FE, prefer system GMM.")
    section("Instrument sensitivity (lag depth for ln y; lags for x: (2,3)=endogenous, (1,2)=predetermined)")
    global LAGS_Y, LAGS_X
    sens = []
    for ly in [(1, 2), (1, 3), (1, 5)]:
        for lx in [(2, 3), (1, 2)]:
            LAGS_Y, LAGS_X = ly, lx
            for lab, system in [("diff", False), ("system", True)]:
                r = gmm(build_gmm(p, system), names)
                sens.append({"gmm": lab, "lags_y": str(ly), "lags_x": str(lx), "rho": r["coef"]["ln_y0"],
                             "se": r["se"]["ln_y0"], "rho_2step": r["coef_2step"]["ln_y0"],
                             "se_2step": r["se_2step"]["ln_y0"],
                             "instruments": r["instruments"], "hansen_p": r["hansen_p"], "AR2_p": r["AR2_p"]})
    LAGS_Y, LAGS_X = (1, 3), (2, 3)
    save_table(pd.DataFrame(sens).set_index(["gmm", "lags_y", "lags_x"]), "06_gmm_sensitivity")
    print("System GMM rho ~1.04 is robust, but AR(2) rejects throughout: serially correlated growth shocks"
          " undermine the lagged-level / lagged-difference instruments (and mean stationarity is doubtful"
          " for transitioning economies). Treat dynamic-panel convergence rates with caution.\n"
          "See 09 (Monte Carlo) and 10 (bias-corrected FE / transformed ML with bootstrap intervals) for estimators"
          " that hold up when rho is near 1.")
    compare_to_benchmark([
        ("lambda", "Pooled OLS 5-yr panel", tab.loc["Pooled OLS (biased up)", "lambda"], 0.02,
         "~2%/yr cross-section consensus (Barro & Sala-i-Martin)"),
    ], "06_dynamic_panel")


if __name__ == "__main__":
    main()
