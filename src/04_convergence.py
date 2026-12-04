"""Beta-, sigma- and club convergence.

beta: ln(y_T/y_0) = c + b ln y_0 [+ Solow controls];  lambda = -ln(1+b)/T  (Barro & Sala-i-Martin 1992; MRW 1992)
sigma: cross-sectional std of ln y over time, on a balanced sample.
club: Phillips & Sul (2007) log-t test on HP-filtered log income.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib.pyplot as plt
from statsmodels.tsa.filters.hp_filter import hpfilter

from common import OIL, cross_section, ols
from utils import BLUE, ORANGE, AQUA, TEXT_2, compare_to_benchmark, header, load_panel, save_fig, save_table, section


B_BOOT = 1999


def lambda_of(beta, T):
    """implied_lambda that maps beta <= -1 (full catch-up within the window) to +inf."""
    beta = np.asarray(beta, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(1 + beta > 0, -np.log(np.clip(1 + beta, 1e-300, None)) / T, np.inf)


def boot_beta(m, rng, B: int = B_BOOT) -> np.ndarray:
    """Pairs bootstrap over countries of the ln y0 coefficient."""
    X, y = m.model.exog, m.model.endog
    j = m.model.exog_names.index("ln_y0")
    n = len(y)
    out = np.empty(B)
    for b in range(B):
        i = rng.integers(0, n, n)
        out[b] = np.linalg.lstsq(X[i], y[i], rcond=None)[0][j]
    return out


def beta_regressions(cs: pd.DataFrame, T: int, label: str) -> list[dict]:
    """beta and lambda with 90% country-bootstrap intervals. lambda is decreasing in beta, so its interval is
    the transformed beta interval; P(lambda=inf) is the share of draws with beta <= -1, where the
    formula breaks down (the long-window problem)."""
    rng = np.random.default_rng(4)
    specs = {
        "absolute": "dlny ~ ln_y0",
        "conditional (Solow)": "dlny ~ ln_y0 + ln_sk + ln_ngd",
        "conditional (+ human capital)": "dlny ~ ln_y0 + ln_sk + ln_ngd + ln_hc0",
    }
    rows = []
    for name, f in specs.items():
        d = cs.dropna(subset=["ln_hc0"]) if "hc0" in f else cs
        m = ols(f, d)
        b = m.params["ln_y0"]
        bb = boot_beta(m, rng)
        blo, bhi = np.quantile(bb, [0.05, 0.95])
        lmb = float(lambda_of(b, T))
        rows.append({"sample": label, "spec": name, "N": int(m.nobs), "beta": b, "se": m.bse["ln_y0"],
                     "beta_lo": blo, "beta_hi": bhi,
                     "lambda": lmb, "lambda_lo": float(lambda_of(bhi, T)), "lambda_hi": float(lambda_of(blo, T)),
                     "P(lambda=inf)": float((bb <= -1).mean()),
                     "half_life_yrs": np.log(2) / lmb if lmb > 0 else np.inf, "R2": m.rsquared})
    return rows


def phillips_sul(X: pd.DataFrame, r: float = 0.3) -> dict:
    """log-t test. X: years x countries of log income (balanced). H0: convergence (b >= 0)."""
    trend = X.apply(lambda s: hpfilter(s, lamb=400)[1])          # annual data -> lambda 400 per P&S
    h = trend / trend.mean(axis=1).values[:, None]
    H = ((h - 1) ** 2).mean(axis=1).values
    T = len(H)
    t0 = int(np.floor(r * T))
    t = np.arange(1, T + 1)[t0:]
    y = np.log(H[0] / H[t0:]) - 2 * np.log(np.log(t))
    m = sm.OLS(y, sm.add_constant(np.log(t))).fit(cov_type="HAC", cov_kwds={"maxlags": int(np.floor(len(t) ** (1 / 3)))})
    return {"b": m.params[1], "t": m.tvalues[1], "converge": bool(m.tvalues[1] > -1.65), "N": X.shape[1]}


def main() -> None:
    header("04  Convergence")
    df = load_panel()
    rows = []
    cs85 = cross_section(df, 1960, 1985)
    cs19 = cross_section(df, 1960, 2019)
    cs90 = cross_section(df, 1990, 2019)
    for cs, T, label in [(cs85, 25, "1960-85 (MRW)"), (cs19, 59, "1960-2019"), (cs90, 29, "1990-2019")]:
        rows += beta_regressions(cs, T, label)
    tab = pd.DataFrame(rows).set_index(["sample", "spec"])
    section("Beta convergence (dependent var: total log change; robust SE; 90% country-bootstrap intervals)")
    print("note: over long windows b -> -1 makes lambda = -ln(1+b)/T explode; prefer the 25-30 yr windows.\n"
          "lambda_hi = inf means the upper end of the beta interval reaches full catch-up: lambda is not bounded above.")
    save_table(tab, "04_beta_convergence")

    mrw = tab.loc["1960-85 (MRW)"]
    compare_to_benchmark([
        ("beta (ln y0)", "absolute, non-oil 1960-85", mrw.loc["absolute", "beta"], 0.094, "MRW 1992 Table III"),
        ("beta (ln y0)", "conditional Solow, 1960-85", mrw.loc["conditional (Solow)", "beta"], -0.141, "MRW 1992 Table IV"),
        ("beta (ln y0)", "conditional + human capital, 1960-85", mrw.loc["conditional (+ human capital)", "beta"], -0.289, "MRW 1992 Table V"),
        ("lambda", "conditional + human capital, 1960-85", mrw.loc["conditional (+ human capital)", "lambda"], 0.0137, "MRW 1992 Table V"),
        ("lambda", "conditional + human capital, 1990-2019", tab.loc[("1990-2019", "conditional (+ human capital)"), "lambda"], 0.02, "Barro & Sala-i-Martin 'iron law'"),
    ], "04_convergence")

    # sigma convergence on a balanced sample
    section("Sigma convergence")
    wide = df[df.year >= 1960].pivot(index="year", columns="countrycode", values="ln_y")
    wide = wide.drop(columns=[c for c in wide.columns if c in OIL])
    bal = wide.dropna(axis=1)
    sig = pd.DataFrame({"sd_balanced": bal.std(axis=1), "sd_all": wide.std(axis=1), "N_all": wide.notna().sum(axis=1)})
    print(f"balanced sample: {bal.shape[1]} countries")
    save_table(sig.loc[[1960, 1970, 1980, 1990, 2000, 2010, 2019]], "04_sigma_convergence")

    # Phillips-Sul
    section("Phillips-Sul log-t test (H0: overall convergence; reject if t < -1.65)")
    ps = [{"group": "all (balanced)", **phillips_sul(bal)}]
    y60 = bal.loc[1960]
    rich, poor = y60[y60 >= y60.median()].index, y60[y60 < y60.median()].index
    ps += [{"group": "richer half in 1960", **phillips_sul(bal[rich])},
           {"group": "poorer half in 1960", **phillips_sul(bal[poor])}]
    oecd = [c for c in ["AUS", "AUT", "BEL", "CAN", "CHE", "DNK", "ESP", "FIN", "FRA", "GBR", "GRC", "IRL", "ISL", "ITA",
                        "JPN", "LUX", "NLD", "NOR", "NZL", "PRT", "SWE", "USA", "DEU", "TUR"] if c in bal.columns]
    ps.append({"group": "OECD-1990 members", **phillips_sul(bal[oecd])})
    save_table(pd.DataFrame(ps).set_index("group"), "04_phillips_sul")

    # figures
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    ax = axes[0]
    ax.scatter(cs19["ln_y0"], cs19["growth"] * 100, s=16, color=BLUE, alpha=.8, label="raw growth")
    m = ols("growth ~ ln_sk + ln_ngd + ln_hc0", cs19.dropna(subset=["ln_hc0"]))
    resid = cs19.dropna(subset=["ln_hc0"])
    adj = resid["growth"] - (m.params["ln_sk"] * resid["ln_sk"] + m.params["ln_ngd"] * resid["ln_ngd"]
                             + m.params["ln_hc0"] * resid["ln_hc0"])
    adj = adj - adj.mean() + resid["growth"].mean()
    ax.scatter(resid["ln_y0"], adj * 100, s=16, color=ORANGE, alpha=.8, label="net of s_k, n, h")
    ax.axhline(0, color=TEXT_2, lw=.8)
    ax.set(xlabel="ln GDP per capita, 1960", ylabel="avg annual growth 1960-2019, %",
           title="Absolute vs conditional convergence")
    ax.legend()
    ax = axes[1]
    ax.plot(sig.index, sig["sd_balanced"], color=BLUE, label=f"balanced ({bal.shape[1]} countries)")
    ax.plot(sig.index, sig["sd_all"], color=AQUA, label="all available")
    ax.set(xlabel="year", ylabel="std. dev. of ln GDP per capita", title="Sigma convergence")
    ax.legend()
    save_fig(fig, "04_convergence")


if __name__ == "__main__":
    main()
