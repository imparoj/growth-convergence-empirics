"""Cross-section builders and small econometric helpers shared by the analysis scripts."""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

# Countries MRW (1992) dropped as oil producers.
OIL = {"BHR", "GAB", "IRN", "IRQ", "KWT", "OMN", "SAU", "ARE", "QAT", "BRN"}
DELTA_PLUS_G = 0.05


def cross_section(df: pd.DataFrame, start: int, end: int, drop_oil: bool = True) -> pd.DataFrame:
    """MRW-style cross-section: income at start/end, window averages of s_k and n, initial human capital."""
    a = df[df.year == start].set_index("countrycode")
    b = df[df.year == end].set_index("countrycode")
    win = df[(df.year > start) & (df.year <= end)].groupby("countrycode")
    cs = pd.DataFrame({
        "country": b["country"],
        "ln_y0": a["ln_y"], "ln_y1": b["ln_y"],
        "ln_yna0": a["ln_yna"], "ln_yna1": b["ln_yna"],
        "ln_sk": np.log(win["csh_i"].mean()),
        "n": win["n"].mean(),
        "ln_hc0": a["ln_hc"], "ln_hc_avg": np.log(win["hc"].mean()),
        "labsh": win["labsh"].mean(),
        "life_exp": win["wdi_life_exp"].mean(),
        "trade": np.log(win["wdi_trade_gdp"].mean()),
        "inflation": np.log1p(win["wdi_inflation"].median() / 100),
        "gov_cons": win["wdi_gov_cons"].mean(),
        "sec_enrol": win["wdi_sec_enrol"].mean(),
    })
    cs["ln_ngd"] = np.log(cs["n"] + DELTA_PLUS_G)
    cs["dlny"] = cs["ln_y1"] - cs["ln_y0"]                     # total log change over window
    cs["growth"] = cs["dlny"] / (end - start)                  # average annual
    cs["growth_na"] = (cs["ln_yna1"] - cs["ln_yna0"]) / (end - start)
    if drop_oil:
        cs = cs[~cs.index.isin(OIL)]
    return cs.dropna(subset=["ln_y0", "ln_y1", "ln_sk", "ln_ngd"])


def implied_lambda(beta_total: float, T: int) -> float:
    """Speed of convergence from a regression of ln(y_T/y_0) on ln y_0: beta = -(1 - e^{-lambda T})."""
    return -np.log(1 + beta_total) / T


def ols(formula: str, data: pd.DataFrame, robust: bool = True):
    return smf.ols(formula, data=data).fit(cov_type="HC1" if robust else "nonrobust")
