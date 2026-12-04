"""Do the confidence intervals mean what they say? Coverage of the 90% intervals from 10 (and 06) in
simulated panels with a known convergence speed.

09 measures bias; this script measures inference. Each Monte Carlo draw uses 09's data-generating process
(N = 139 countries, T = 11 five-year periods, calibrated to PWT) and then repeats what 10 does on the real
data: a point estimate plus a country bootstrap (resample countries with replacement, B draws), giving a 90%
percentile interval for rho. Coverage is the share of draws whose interval contains the true rho; lambda =
-ln(rho)/5 is monotone, so this is also the coverage of the lambda interval. A well-calibrated interval
covers 90% of the time, within the Monte Carlo error +-1.96 * sqrt(0.9 * 0.1 / reps).

For the preferred estimator (simulation bias-corrected FE with AR(1) shocks) the interval for the shock
persistence phi is checked too, since 10 uses it to decide whether shocks are serially correlated.

GMM inference from 06 is checked on the same draws: analytic 90% intervals from the one-step robust SE,
the naive two-step SE and the Windmeijer-corrected two-step SE, and the rejection rate of the AR(2) test at
5% with and without the estimation-error correction (the size of the test in iid cells, its power in the
serial cell).

Not run by run_all.py unless asked for (it takes ~35-40 minutes on 8 cores at the defaults):
    uv run python src/11_bootstrap_coverage.py                   # 100 draws per cell, B = 99
    uv run python src/11_bootstrap_coverage.py --reps 20 --B 49  # quick look (~3 min)
    uv run python src/11_bootstrap_coverage.py --all-cells       # adds the endog and meas cells
    uv run python src/run_all.py 11
"""
from __future__ import annotations

import argparse
import importlib
import os
import time
from concurrent.futures import ProcessPoolExecutor

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")        # one BLAS thread per worker: 8 workers x N threads oversubscribes

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
import pandas as pd

from panel_bc import ESTIMATORS, PERIOD_YEARS, from_frame, iibc, lam
from utils import GRID, ORANGE, PALETTE, TABLES, TEXT_2, header, save_fig, save_table, section

XVARS = ["ln_sk", "ln_ngd"]
ALPHA = 0.10
Z90 = 1.6449
SERIAL = "Sim. BC-FE, AR(1) shocks"
CELLS = [("baseline", 0.01), ("baseline", 0.02), ("baseline", 0.04), ("serial", 0.02), ("transit", 0.02)]
EXTRA_CELLS = [("endog", 0.02), ("meas", 0.02)]
PHI_TRUE = {"serial": 0.3}                                   # 09's AR(1) coefficient; 0 in every other cell

mc = importlib.import_module("09_monte_carlo")
dp = importlib.import_module("06_dynamic_panel")


def estimate(P, name, point: bool):
    """Same calls as 10: the serial estimator uses R = 100 simulations for the point estimate and the
    default R = 50 inside the bootstrap. Returns (rho, phi or nan)."""
    if name == SERIAL:
        th = iibc(P, R=100, serial=True) if point else iibc(P, serial=True)
        return th[0], th[-1]
    return ESTIMATORS[name](P)[0], np.nan


def run_one(args) -> list[dict]:
    cal, scen, lam_true, seed, B = args
    rho_true = np.exp(-lam_true * PERIOD_YEARS)
    phi_true = PHI_TRUE.get(scen, 0.0)
    P = from_frame(mc.draw(cal, scen, lam_true, seed), XVARS)
    N = P.m.shape[0]
    rng = np.random.default_rng(seed + 7)
    idx = [rng.integers(0, N, N) for _ in range(B)]           # same resamples for every estimator
    base = {"scenario": scen, "lambda_true": lam_true, "seed": seed, "rho_true": rho_true}
    out = []
    for name in ESTIMATORS:
        rho, phi = estimate(P, name, point=True)
        draws = np.array([estimate(P.take(i), name, point=False) for i in idx])
        lo, hi = np.quantile(draws[:, 0], [ALPHA / 2, 1 - ALPHA / 2])
        row = {**base, "estimator": name, "interval": "country bootstrap", "rho": rho, "lo": lo, "hi": hi}
        if name == SERIAL:
            plo, phi_hi = np.quantile(draws[:, 1], [ALPHA / 2, 1 - ALPHA / 2])
            row.update(phi=phi, phi_lo=plo, phi_hi=phi_hi, phi_true=phi_true)
        out.append(row)
    g = pd.DataFrame({"countrycode": np.repeat(P.ids, P.m.shape[1]), "t": np.tile(np.arange(P.m.shape[1]), N),
                      "ln_y0": P.y0.ravel(), "ln_y1": P.y1.ravel(),
                      **{x: P.X[:, :, j].ravel() for j, x in enumerate(XVARS)}})
    for name, system in [("Difference GMM", False), ("System GMM", True)]:
        r = dp.gmm(dp.build_gmm(g, system), ["ln_y0"] + XVARS)
        ar = {"AR2_reject": r["AR2_p"] < 0.05, "AR2_reject_naive": r["AR2_p_naive"] < 0.05}
        for lab, b, se in [("one-step robust SE", r["coef"], r["se"]),
                           ("two-step, naive SE", r["coef_2step"], r["se_2step_naive"]),
                           ("two-step, Windmeijer SE", r["coef_2step"], r["se_2step"])]:
            rho, s = b["ln_y0"], se["ln_y0"]
            out.append({**base, "estimator": name, "interval": lab, "rho": rho,
                        "lo": rho - Z90 * s, "hi": rho + Z90 * s, **ar})
    return out


def coverage(raw: pd.DataFrame) -> pd.DataFrame:
    d = raw.assign(cover=(raw.lo <= raw.rho_true) & (raw.rho_true <= raw.hi),
                   above=raw.lo > raw.rho_true,              # interval sits above the truth: lambda understated
                   below=raw.hi < raw.rho_true,              # interval below the truth: lambda overstated
                   lam_width=lam(raw.lo.clip(lower=1e-6)) - lam(raw.hi))
    g = d.groupby(["estimator", "interval", "scenario", "lambda_true"], sort=False)
    s = g.agg(coverage=("cover", "mean"), miss_lambda_too_low=("above", "mean"),
              miss_lambda_too_high=("below", "mean"), median_lambda_width=("lam_width", "median"),
              reps=("cover", "size"))
    s["mc_se"] = np.sqrt(s["coverage"] * (1 - s["coverage"]) / s["reps"])
    return s


def figure(s: pd.DataFrame, reps: int) -> None:
    s = s.reset_index()
    s["label"] = np.where(s.interval == "country bootstrap", s.estimator, s.estimator + ", " + s.interval)
    cells = list(dict.fromkeys(zip(s.scenario, s.lambda_true)))
    labels = list(dict.fromkeys(s.label))
    fig, ax = plt.subplots(figsize=(10, 0.42 * len(labels) + 1.6))
    band = 1.96 * np.sqrt(0.9 * 0.1 / reps)
    ax.axvspan(90 - band * 100, 90 + band * 100, color=GRID, zorder=0)
    ax.axvline(90, color=TEXT_2, lw=0.8)
    off = np.linspace(-0.28, 0.28, len(cells))
    for c, (cell, o) in enumerate(zip(cells, off)):
        d = s[(s.scenario == cell[0]) & (s.lambda_true == cell[1])].set_index("label").reindex(labels)
        ax.plot(d["coverage"] * 100, np.arange(len(labels)) + o, "o", ms=5, color=PALETTE[c % len(PALETTE)],
                label=f"{cell[0]}, λ={cell[1]:.0%}")
    ax.set_yticks(range(len(labels)), labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set(xlabel=f"coverage of the nominal 90% interval for ρ, % (grey band: ±1.96 Monte Carlo SE at {reps} draws)",
           title="Do the 90% intervals cover the true convergence speed?")
    ax.legend(fontsize=8, loc="lower left")
    for t in ax.get_yticklabels():
        if t.get_text() == SERIAL:
            t.set_color(ORANGE)
    save_fig(fig, "11_bootstrap_coverage")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--B", type=int, default=99)
    ap.add_argument("--all-cells", action="store_true")
    a = ap.parse_args()
    cells = CELLS + (EXTRA_CELLS if a.all_cells else [])
    header("11  Coverage of the bootstrap and GMM intervals under a known lambda")
    cal = mc.calibrate()
    print(f"{len(cells)} cells x {a.reps} draws; {a.B} country-bootstrap resamples per draw; nominal level 90%")
    jobs = [(cal, sc, lt, 10_000 * k + r, a.B) for k, (sc, lt) in enumerate(cells) for r in range(a.reps)]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as ex:
        raw = pd.DataFrame([o for res in ex.map(run_one, jobs, chunksize=1) for o in res])
    print(f"done in {(time.time() - t0) / 60:.1f} min")
    raw.to_csv(TABLES / "11_coverage_draws.csv", index=False)

    s = coverage(raw)
    section("Coverage of the 90% interval for rho (equivalently lambda), by cell")
    save_table(s, "11_coverage")
    piv = (s["coverage"] * 100).unstack(["scenario", "lambda_true"])
    piv.columns = [f"{sc} λ={lt:.0%}" for sc, lt in piv.columns]
    piv.index = [e if i == "country bootstrap" else f"{e}, {i}" for e, i in piv.index]
    section(f"Coverage, % (nominal 90; Monte Carlo SE about {100 * np.sqrt(0.09 / a.reps):.1f}pp)")
    save_table(piv, "11_coverage_summary")

    ser = raw[raw.estimator == SERIAL].dropna(subset=["phi_lo"])
    phi = ser.assign(cover=(ser.phi_lo <= ser.phi_true) & (ser.phi_true <= ser.phi_hi),
                     detect=ser.phi_lo > 0).groupby(["scenario", "lambda_true"], sort=False).agg(
        phi_true=("phi_true", "first"), mean_phi=("phi", "mean"), phi_coverage=("cover", "mean"),
        share_interval_excludes_0=("detect", "mean"))
    section("Shock persistence phi from the preferred estimator (10 calls shocks persistent when the interval excludes 0)")
    save_table(phi, "11_phi_coverage")

    gm = raw[raw.interval == "one-step robust SE"].groupby(["estimator", "scenario", "lambda_true"], sort=False)[
        ["AR2_reject", "AR2_reject_naive"]].mean()
    section("AR(2) test, rejection rate at 5% (size in iid cells, power in 'serial'; corrected vs naive)")
    save_table(gm, "11_ar2_rejection")

    figure(s, a.reps)
    section("Reading")
    main_cells = s.xs("country bootstrap", level="interval")
    pref = main_cells.loc[SERIAL]
    print(f"Preferred estimator in 10 ({SERIAL}): coverage "
          + ", ".join(f"{sc} λ={lt:.0%} {c:.0%}" for (sc, lt), c in pref["coverage"].items()))
    ok = main_cells["coverage"].groupby("estimator").apply(
        lambda c: (c - 0.9).abs().le(1.96 * np.sqrt(0.09 / a.reps)).all())
    print("bootstrap intervals within Monte Carlo error of 90% in every cell:", ", ".join(ok[ok].index) or "none")


if __name__ == "__main__":
    main()
