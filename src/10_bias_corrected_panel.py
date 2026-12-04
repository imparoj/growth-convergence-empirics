"""Convergence speed from the 5-year panel with estimators that stay reliable when rho is near 1,
with country-bootstrap confidence intervals, read against the Monte Carlo in 09.

06 shows that GMM is fragile here: difference GMM falls below FE and system GMM gives rho > 1 with AR(2)
rejected. This script brackets rho with bias-corrected FE estimators (panel_bc.py), reports 90%
percentile intervals from resampling countries, and uses 09's simulated bias to say which numbers can be
believed. lambda = -ln(rho)/5 is monotone in rho, so lambda's interval is the transformed rho interval.

    uv run python src/10_bias_corrected_panel.py            # B = 499 bootstrap draws
    uv run python src/10_bias_corrected_panel.py --B 99     # quick
"""
from __future__ import annotations

import argparse
import importlib
import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import OIL
from panel_bc import ESTIMATORS, from_frame, iibc, lam
from utils import BLUE, GRID, ORANGE, TABLES, TEXT_2, header, load_panel, save_fig, save_table, section

XVARS = ["ln_sk", "ln_ngd"]
ALPHA = 0.10
SERIAL = "Sim. BC-FE, AR(1) shocks"


def panel():
    p = load_panel(five_year=True)
    p = p[~p.countrycode.isin(OIL)].dropna(subset=["ln_y0", "ln_y1"] + XVARS)
    return from_frame(p, XVARS)


def _boot_one(seed: int, name: str):
    P = panel()
    rng = np.random.default_rng(seed)
    N = P.m.shape[0]
    Pb = P.take(rng.integers(0, N, N))
    if name == SERIAL:
        return iibc(Pb, serial=True)
    return ESTIMATORS[name](Pb)


def bootstrap(name: str, B: int) -> np.ndarray:
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as ex:
        return np.array(list(ex.map(partial(_boot_one, name=name), range(1000, 1000 + B), chunksize=8)))


def mc_bias() -> pd.DataFrame | None:
    path = TABLES / "09_monte_carlo.csv"
    if not path.exists():
        print("(09_monte_carlo.csv not found - run 09 first to attach simulated biases)")
        return None
    s = pd.read_csv(path)
    s = s[s.lambda_true == 0.02].pivot(index="estimator", columns="scenario", values="lambda_bias")
    return s.add_prefix("mc_bias_")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=499)
    B = ap.parse_args().B
    header("10  Bias-corrected dynamic panel with bootstrap intervals")
    P = panel()
    print(f"{P.m.shape[0]} countries, {P.m.shape[1]} five-year periods, {int(P.m.sum())} observations; "
          f"time effects removed; {B} country-bootstrap draws; {1 - ALPHA:.0%} percentile intervals")

    rows, phi_draws = [], None
    for name in ESTIMATORS:
        th = iibc(P, R=100, serial=True) if name == SERIAL else ESTIMATORS[name](P)
        draws = bootstrap(name, B)
        if name == SERIAL:
            phi_hat, phi_draws = th[-1], draws[:, -1]
            th, draws = th[:-1], draws[:, :-1]
        lo, hi = np.quantile(draws[:, 0], [ALPHA / 2, 1 - ALPHA / 2])
        rows.append({"estimator": name, "rho": th[0], "rho_lo": lo, "rho_hi": hi, "se_rho": draws[:, 0].std(),
                     "lambda": float(lam(th[0])), "lambda_lo": float(lam(hi)), "lambda_hi": float(lam(lo)),
                     "half_life_yrs": np.log(2) / float(lam(th[0])) if th[0] < 1 else np.inf,
                     "b_ln_sk": th[1], "b_ln_ngd": th[2]})
        print(f"  {name:32s} rho {th[0]:.3f} [{lo:.3f}, {hi:.3f}]")
    dp = importlib.import_module("06_dynamic_panel")
    g = pd.DataFrame({"countrycode": np.repeat(P.ids, P.m.shape[1]), "t": np.tile(np.arange(P.m.shape[1]), len(P.ids)),
                      "ln_y0": P.y0.ravel(), "ln_y1": P.y1.ravel(),
                      **{x: P.X[:, :, j].ravel() for j, x in enumerate(XVARS)}})
    z = 1.6449
    for name, system in [("Difference GMM", False), ("System GMM", True)]:
        r = dp.gmm(dp.build_gmm(g, system), ["ln_y0"] + XVARS)
        rho, se = r["coef"]["ln_y0"], r["se"]["ln_y0"]
        rows.append({"estimator": name, "rho": rho, "rho_lo": rho - z * se, "rho_hi": rho + z * se, "se_rho": se,
                     "lambda": float(lam(rho)), "lambda_lo": float(lam(rho + z * se)), "lambda_hi": float(lam(rho - z * se)),
                     "half_life_yrs": np.log(2) / float(lam(rho)) if rho < 1 else np.inf,
                     "b_ln_sk": r["coef"]["ln_sk"], "b_ln_ngd": r["coef"]["ln_ngd"]})
    tab = pd.DataFrame(rows).set_index("estimator")
    tab.loc[["Difference GMM", "System GMM"], "ci_type"] = "analytic (one-step robust SE)"
    tab["ci_type"] = tab["ci_type"].fillna("country bootstrap, percentile")
    mc = mc_bias()
    if mc is not None:
        tab = tab.join(mc)
    section("Estimates (lambda in per cent per year below; table stores fractions)")
    save_table(tab, "10_bias_corrected_panel")

    section("Serial correlation of growth shocks")
    plo, phi_hi = np.quantile(phi_draws, [ALPHA / 2, 1 - ALPHA / 2])
    ser = pd.DataFrame([{"phi": phi_hat, "phi_lo": plo, "phi_hi": phi_hi, "P(phi > 0)": (phi_draws > 0).mean()}])
    save_table(ser, "10_shock_persistence", index=False)
    print("phi > 0 means growth shocks persist from one 5-year period to the next. That breaks the moment"
          " conditions of every estimator that assumes serially uncorrelated shocks (FE corrections, TML, GMM).")

    # headline: rank estimators by worst-case simulated bias over the 09 cells the data cannot rule out.
    # Serial correlation is testable here (phi): if the interval excludes 0, the serial cell is in and the
    # iid baseline only counts as a check. Endogenous x and measurement error cannot be tested with these
    # data, so they are reported as caveats instead of driving the choice.
    section("Headline")
    serial_present = (phi_draws > 0).mean() > 1 - ALPHA / 2
    if mc is not None:
        cols = ["mc_bias_baseline", "mc_bias_transit"] + (["mc_bias_serial"] if serial_present else [])
        worst = tab[cols].abs().max(axis=1).dropna().sort_values()
        print(f"shock persistence {'detected' if serial_present else 'not detected'} -> ranking on {cols}")
        print("worst-case |median lambda bias| over those cells at lambda = 2%, pp:")
        print((worst * 100).round(2).to_string())
        best = worst.index[0]
    else:
        best = SERIAL
    h = tab.loc[best]
    print(f"\nPreferred: {best}. lambda = {h['lambda']:.1%}/yr, 90% CI [{h['lambda_lo']:.1%}, {h['lambda_hi']:.1%}];"
          f" half-life {h['half_life_yrs']:.0f} years. Shock persistence phi = {phi_hat:.2f} [{plo:.2f}, {phi_hi:.2f}].")
    if mc is not None:
        print("Untestable caveats, as simulated median bias of this estimator in 09 (positive = overstates lambda):\n"
              f"  investment share responding to same-period shocks: {tab.loc[best, 'mc_bias_endog'] * 100:+.1f} pp\n"
              f"  classical measurement error in log GDP (sd 0.10):    {tab.loc[best, 'mc_bias_meas'] * 100:+.1f} pp")
    pd.DataFrame([{"estimator": best, "lambda": h["lambda"], "lambda_lo": h["lambda_lo"], "lambda_hi": h["lambda_hi"],
                   "half_life_yrs": h["half_life_yrs"], "phi": phi_hat}]).to_csv(TABLES / "10_headline.csv", index=False)

    # figure: forest plot of lambda
    fig, ax = plt.subplots(figsize=(9, 4.8))
    order = tab.sort_values("lambda").index
    for i, e in enumerate(order):
        r = tab.loc[e]
        lo_, hi_ = [np.clip(v * 100, -4, 16) for v in (r["lambda_lo"], r["lambda_hi"])]
        c = ORANGE if e == best else (BLUE if r["ci_type"].startswith("country") else TEXT_2)
        ax.plot([lo_, hi_], [i, i], color=c, lw=2.5, solid_capstyle="round")
        ax.plot(np.clip(r["lambda"] * 100, -4, 16), i, "o", color=c, ms=7)
    ax.axvline(2, color=GRID, lw=6, zorder=0)
    ax.text(2.15, -0.45, "2% 'iron law'", color=TEXT_2, fontsize=8, va="center")
    ax.set_yticks(range(len(order)), order)
    ax.set_xlim(-4, 16)
    ax.set_ylim(-0.8, len(order) - 0.5)
    ax.set(xlabel="λ, % per year (90% interval; clipped at −4 and 16)",
           title="Convergence speed by estimator: orange is preferred after the Monte Carlo")
    save_fig(fig, "10_lambda_forest")


if __name__ == "__main__":
    main()
