"""Robustness of growth determinants.

(a) Bayesian Averaging of Classical Estimates (Sala-i-Martin, Doppelhofer & Miller 2004): enumerate all
    2^K models on a common sample; posterior weight ~ prior(k) * T^{-k/2} * SSE^{-T/2}; report posterior
    inclusion probabilities (PIP) and model-averaged coefficients.
(b) Conditional-convergence slope across alternative measurement / sample choices.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib.pyplot as plt

from common import cross_section, implied_lambda, ols
from utils import BLUE, GRID, header, load_panel, save_fig, save_table, section

CANDIDATES = {
    "ln_y0": "initial ln income", "ln_sk": "ln investment share", "ln_ngd": "ln(n+g+d)",
    "ln_hc0": "initial human capital", "life_exp": "life expectancy", "trade": "ln trade/GDP",
    "inflation": "ln(1+inflation)", "gov_cons": "gov. consumption/GDP",
}
PRIOR_SIZE = 4


def bace(d: pd.DataFrame, y: str, xs: list[str]) -> pd.DataFrame:
    T, K = len(d), len(xs)
    p = PRIOR_SIZE / K
    logw, coefs, ses, incl = [], [], [], []
    for k in range(K + 1):
        for S in combinations(range(K), k):
            cols = [xs[j] for j in S]
            m = sm.OLS(d[y], sm.add_constant(d[cols]) if cols else np.ones((T, 1))).fit()
            logw.append(k * np.log(p) + (K - k) * np.log(1 - p) - k / 2 * np.log(T) - T / 2 * np.log(m.ssr))
            b, s = np.zeros(K), np.zeros(K)
            for j, c in zip(S, cols):
                b[j], s[j] = m.params[c], m.bse[c]
            coefs.append(b); ses.append(s); incl.append(np.isin(range(K), S))
    w = np.exp(np.array(logw) - max(logw)); w /= w.sum()
    coefs, ses, incl = map(np.array, (coefs, ses, incl))
    pip = w @ incl
    mean_cond = (w @ coefs) / pip
    var_cond = (w @ (ses ** 2 + coefs ** 2)) / pip - mean_cond ** 2
    sign_pos = (w @ (incl & (coefs > 0))) / pip
    return pd.DataFrame({"description": [CANDIDATES[x] for x in xs], "PIP": pip, "post_mean_if_incl": mean_cond,
                         "post_sd_if_incl": np.sqrt(var_cond), "P(sign>0 | incl)": sign_pos}, index=xs
                        ).sort_values("PIP", ascending=False)


def main() -> None:
    header("08  Robustness")
    df = load_panel()
    cs = cross_section(df, 1990, 2019)
    xs = list(CANDIDATES)
    d = cs.dropna(subset=xs + ["growth"])
    section(f"BACE over {2 ** len(xs)} models, 1990-2019 avg growth, N={len(d)}, prior model size {PRIOR_SIZE}")
    tab = bace(d, "growth", xs)
    save_table(tab, "08_bace")
    print(f"prior inclusion probability = {PRIOR_SIZE / len(xs):.2f}; PIP above it = data favour inclusion")

    section("Conditional convergence across specifications, 1990-2019")
    f = "dlny ~ ln_y0 + ln_sk + ln_ngd + ln_hc0"
    variants = {"baseline (rgdpo, non-oil)": cs}
    with_oil = cross_section(df, 1990, 2019, drop_oil=False)
    variants["include oil producers"] = with_oil
    na = cs.copy(); na["dlny"] = na["ln_yna1"] - na["ln_yna0"]; na["ln_y0"] = na["ln_yna0"]
    variants["national-accounts growth (rgdpna)"] = na
    base = cs.dropna(subset=["ln_hc0"])
    infl = ols(f, base).get_influence().cooks_distance[0]
    variants["drop Cook's D > 4/N"] = base[infl <= 4 / len(base)]
    variants["common BACE sample"] = d
    rows = []
    for lab, data in variants.items():
        m = ols(f, data.dropna(subset=["ln_hc0"]))
        rows.append({"variant": lab, "N": int(m.nobs), "beta": m.params["ln_y0"], "se": m.bse["ln_y0"],
                     "lambda": implied_lambda(m.params["ln_y0"], 29), "R2": m.rsquared})
    save_table(pd.DataFrame(rows).set_index("variant"), "08_specification_robustness")

    fig, ax = plt.subplots(figsize=(7, 4))
    t = tab.iloc[::-1]
    ax.barh(t["description"], t["PIP"], color=BLUE)
    ax.axvline(PRIOR_SIZE / len(xs), color="#191919", ls="--", lw=1, label="prior inclusion prob.")
    ax.set(xlim=(0, 1), xlabel="posterior inclusion probability", title="Which growth determinants are robust? (BACE)")
    ax.legend(loc="lower right")
    save_fig(fig, "08_bace_pip")


if __name__ == "__main__":
    main()
