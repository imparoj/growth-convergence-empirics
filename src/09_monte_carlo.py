"""Monte Carlo: which dynamic-panel estimator recovers a known convergence speed in data shaped like ours?

The DGP copies the real 5-year panel: N = 139 countries, T = 11 periods, two regressors that behave like
ln s_k and ln(n+g+d) (persistent, with country means correlated with the fixed effect), shock variance
and income dispersion calibrated to PWT. Every estimator from 06 and panel_bc.py is run on each draw,
with the time-demeaning used on the real data.

Cells: the baseline at lambda = 1%, 2% and 4%/yr, then four ways the real data may differ, at lambda = 2%:
    serial   growth shocks AR(1) with coefficient 0.3 (06 finds AR(2) rejections)
    transit  countries start halfway to their steady states (breaks system-GMM mean stationarity)
    endog    the investment share responds to the same-period shock (x not strictly exogenous)
    meas     classical measurement error (sd 0.10) in log income

    uv run python src/09_monte_carlo.py              # 200 draws per cell
    uv run python src/09_monte_carlo.py --reps 50    # quick
"""
from __future__ import annotations

import argparse
import importlib
import os
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import OIL
from panel_bc import ESTIMATORS, PERIOD_YEARS, from_frame, lam
from utils import PALETTE, TABLES, TEXT, TEXT_2, header, load_panel, save_fig, save_table, section

XVARS = ["ln_sk", "ln_ngd"]
N, T = 139, 11
BETA = np.array([0.12, -0.10])
CELLS = [("baseline", 0.01), ("baseline", 0.02), ("baseline", 0.04),
         ("serial", 0.02), ("transit", 0.02), ("endog", 0.02), ("meas", 0.02)]


def calibrate() -> dict:
    """Moments of the real panel that the DGP reproduces."""
    p = load_panel(five_year=True)
    p = p[~p.countrycode.isin(OIL)].dropna(subset=["ln_y0", "ln_y1"] + XVARS)
    P = from_frame(p, XVARS)
    c = {}
    for j, x in enumerate(XVARS):
        v = np.where(P.m, P.X[:, :, j], np.nan)
        mu = np.nanmean(v, 1)
        c[f"{x}_between_sd"] = float(np.nanstd(mu))
        c[f"{x}_within_sd"] = float(np.nanstd(v - mu[:, None]))
    th = ESTIMATORS["Simulation bias-corrected FE"](P)
    u = np.where(P.m, P.y1 - th[0] * P.y0 - np.einsum("ntk,k->nt", np.nan_to_num(P.X), th[1:]), np.nan)
    c["sigma_e"] = float(np.nanstd(u - np.nanmean(u, 1, keepdims=True)) * np.sqrt(T / (T - 1)))
    c["sd_ln_y"] = float(np.nanstd(P.Y[:, 0]))
    return c


def draw(cal: dict, scen: str, lam_true: float, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rho = np.exp(-lam_true * PERIOD_YEARS)
    phi = 0.6                                                    # within persistence of x
    eta_z = rng.standard_normal(N)
    X = np.empty((N, T, 2))
    for j, x in enumerate(XVARS):
        mu = cal[f"{x}_between_sd"] * (0.5 * eta_z + np.sqrt(0.75) * rng.standard_normal(N))
        sd = cal[f"{x}_within_sd"]
        a = np.empty((N, T))
        a[:, 0] = rng.standard_normal(N) * sd
        for t in range(1, T):
            a[:, t] = phi * a[:, t - 1] + np.sqrt(1 - phi ** 2) * sd * rng.standard_normal(N)
        X[:, :, j] = mu[:, None] + a
    # steady state y*_i = (eta_i + mu_x' beta) / (1 - rho); target sd(y*) ~ sd of ln y in 1960
    xs = X.mean(1) @ BETA
    sd_ystar = cal["sd_ln_y"]
    ystar_raw = eta_z * sd_ystar
    eta = ystar_raw * (1 - rho) - xs
    ystar = (eta + xs) / (1 - rho)
    se = cal["sigma_e"]
    u = rng.standard_normal((N, T)) * se
    if scen == "serial":
        e = np.empty_like(u)
        e[:, 0] = u[:, 0]
        for t in range(1, T):
            e[:, t] = 0.3 * e[:, t - 1] + np.sqrt(1 - 0.09) * u[:, t]
    else:
        e = u
    if scen == "endog":
        X[:, :, 0] += 0.5 * cal["ln_sk_within_sd"] * e / se
    dev_sd = 0.5
    Y = np.empty((N, T + 1))
    Y[:, 0] = (0.5 * ystar if scen == "transit" else ystar) + dev_sd * rng.standard_normal(N)
    for t in range(T):
        Y[:, t + 1] = rho * Y[:, t] + X[:, t] @ BETA + eta + e[:, t]
    if scen == "meas":
        Y = Y + 0.10 * rng.standard_normal(Y.shape)
    rows = []
    for i in range(N):
        for t in range(T):
            rows.append((f"C{i:03d}", 1960 + 5 * t, Y[i, t], Y[i, t + 1], X[i, t, 0], X[i, t, 1]))
    return pd.DataFrame(rows, columns=["countrycode", "period", "ln_y0", "ln_y1"] + XVARS)


def run_one(args) -> list[dict]:
    cal, scen, lam_true, seed = args
    dp = importlib.import_module("06_dynamic_panel")
    df = draw(cal, scen, lam_true, seed)
    P = from_frame(df, XVARS)
    out = []
    for name, fn in ESTIMATORS.items():
        out.append({"estimator": name, "rho": float(fn(P)[0])})
    # GMM from 06, on the same time-demeaned data
    g = pd.DataFrame({"countrycode": np.repeat(P.ids, T), "t": np.tile(np.arange(T), len(P.ids)),
                      "ln_y0": P.y0.ravel(), "ln_y1": P.y1.ravel(),
                      **{x: P.X[:, :, j].ravel() for j, x in enumerate(XVARS)}})
    for name, system in [("Difference GMM", False), ("System GMM", True)]:
        r = dp.gmm(dp.build_gmm(g, system), ["ln_y0"] + XVARS, inference=False)
        out.append({"estimator": name, "rho": float(r["coef"]["ln_y0"])})
    for o in out:
        o.update(scenario=scen, lambda_true=lam_true, seed=seed)
    return out


def summarise(raw: pd.DataFrame) -> pd.DataFrame:
    raw = raw.assign(rho_true=np.exp(-raw["lambda_true"] * PERIOD_YEARS), lam_hat=lam(raw["rho"]))
    raw["lam_hat"] = raw["lam_hat"].clip(-0.05, 0.25)            # rho <= 0 or >> 1 are clipped for summaries
    g = raw.groupby(["scenario", "lambda_true", "estimator"], sort=False)
    s = pd.DataFrame({
        "rho_true": g["rho_true"].first(),
        "mean_rho": g["rho"].mean(),
        "bias_rho": g.apply(lambda d: (d["rho"] - d["rho_true"]).mean()),
        "rmse_rho": g.apply(lambda d: np.sqrt(((d["rho"] - d["rho_true"]) ** 2).mean())),
        "median_lambda": g["lam_hat"].median(),
        "lambda_bias": g.apply(lambda d: d["lam_hat"].median() - d["lambda_true"].iloc[0]),
        "p_within_0.5pp": g.apply(lambda d: ((d["lam_hat"] - d["lambda_true"]).abs() <= 0.005).mean()),
        "reps": g.size(),
    })
    return s


def figure(s: pd.DataFrame) -> None:
    s = s.reset_index()
    cells = list(dict.fromkeys(zip(s.scenario, s.lambda_true)))
    ests = list(dict.fromkeys(s.estimator))
    colors = (PALETTE + [TEXT])[:len(ests)] if len(ests) <= len(PALETTE) + 1 else plt.cm.tab20.colors
    fig, ax = plt.subplots(figsize=(11, 5.4))
    w = 0.8 / len(ests)
    for j, e in enumerate(ests):
        d = s[s.estimator == e].set_index(["scenario", "lambda_true"]).loc[cells]
        ax.bar(np.arange(len(cells)) + (j - len(ests) / 2 + .5) * w, d["lambda_bias"] * 100, w,
               color=colors[j], label=e)
    ax.axhline(0, color=TEXT_2, lw=.8)
    for y in (-0.5, 0.5):
        ax.axhline(y, color=TEXT_2, lw=.6, ls=":")
    ax.set_xticks(range(len(cells)), [f"{sc}\nλ={lt:.0%}" for sc, lt in cells])
    ax.set_ylim(-3, 6)
    ax.set(ylabel="median λ̂ − λ, pp/yr (clipped)", title="Monte Carlo: bias in the convergence speed")
    ax.legend(ncol=5, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14))
    save_fig(fig, "09_monte_carlo")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=200)
    reps = ap.parse_args().reps
    header("09  Monte Carlo: dynamic-panel estimators under a known lambda")
    cal = calibrate()
    section("Calibration from the real panel")
    print(pd.Series(cal).round(4).to_string())
    print(f"true beta = {BETA}; x within AR(1) = 0.6; initial deviation from steady state sd = 0.5")
    jobs = [(cal, sc, lt, 10_000 * k + r) for k, (sc, lt) in enumerate(CELLS) for r in range(reps)]
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as ex:
        raw = pd.DataFrame([o for res in ex.map(run_one, jobs, chunksize=8) for o in res])
    raw.to_csv(TABLES / "09_monte_carlo_draws.csv", index=False)
    s = summarise(raw)
    section(f"Results ({reps} draws per cell; lambda clipped to [-5%, 25%] for medians)")
    save_table(s, "09_monte_carlo")
    piv = s["lambda_bias"].unstack(["scenario", "lambda_true"]) * 100
    piv.columns = [f"{sc} λ={lt:.0%}" for sc, lt in piv.columns]
    section("Median bias in lambda, percentage points per year")
    save_table(piv.reindex(s.index.get_level_values("estimator").unique()), "09_monte_carlo_lambda_bias")
    figure(s)
    section("Reading")
    base = s.loc["baseline"].reset_index()
    ok = base.groupby("estimator")["lambda_bias"].apply(lambda b: (b.abs() <= 0.005).all())
    print("estimators within 0.5pp of the true lambda in all baseline cells:", ", ".join(ok[ok].index) or "none")


if __name__ == "__main__":
    main()
