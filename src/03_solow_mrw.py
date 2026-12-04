"""Mankiw, Romer & Weil (1992): textbook and augmented Solow model in levels.

ln y = c + a/(1-a) ln s_k - a/(1-a) ln(n+g+d)                                (Solow)
ln y = c + a/(1-a-b) ln s_k + b/(1-a-b) ln s_h - (a+b)/(1-a-b) ln(n+g+d)     (augmented)
Here human capital enters as ln(hc) (a stock), so ln y = c + a/(1-a)[ln s_k - ln(n+g+d)] + ln h with b-share
implicit; we report both the MRW-sample replication (1960-85) and the modern sample (1990-2019).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import cross_section, ols
from utils import BLUE, compare_to_benchmark, header, load_panel, save_fig, save_table, save_text, section


def solow(cs: pd.DataFrame, label: str) -> tuple[list, dict]:
    rows, res = [], {}
    m1 = ols("ln_y1 ~ ln_sk + ln_ngd", cs)
    m2 = ols("ln_y1 ~ I(ln_sk - ln_ngd)", cs)                         # restricted
    m3 = ols("ln_y1 ~ ln_sk + ln_ngd + ln_hc_avg", cs.dropna(subset=["ln_hc_avg"]))
    m4 = ols("ln_y1 ~ I(ln_sk - ln_ngd) + ln_hc_avg", cs.dropna(subset=["ln_hc_avg"]))
    for name, m in [("solow", m1), ("solow_restricted", m2), ("augmented", m3), ("augmented_restricted", m4)]:
        save_text(m.summary(), f"03_{label}_{name}")
        res[name] = m
    b = m2.params.iloc[1]
    alpha = b / (1 + b)
    b4 = m4.params.iloc[1]
    alpha_aug = b4 / (1 + b4)
    wald = m1.wald_test("ln_sk + ln_ngd = 0", scalar=True)
    for name, m in res.items():
        rows.append({"sample": label, "model": name, "N": int(m.nobs), "R2": m.rsquared,
                     **{k: m.params[k] for k in m.params.index if k != "Intercept"}})
    summary = {"alpha_solow": alpha, "alpha_aug": alpha_aug, "p_restriction": float(wald.pvalue),
               "coef_sk": m1.params["ln_sk"], "coef_ngd": m1.params["ln_ngd"], "R2": m1.rsquared}
    return rows, summary


def main() -> None:
    header("03  Solow / Mankiw-Romer-Weil")
    df = load_panel()
    out, bench = [], []
    for label, (s, e) in {"mrw_1960_85": (1960, 1985), "modern_1990_2019": (1990, 2019)}.items():
        cs = cross_section(df, s, e)
        rows, sm = solow(cs, label)
        out += rows
        section(f"{label}: N={len(cs)}  implied alpha (Solow) = {sm['alpha_solow']:.3f}, "
                f"augmented = {sm['alpha_aug']:.3f}, p(restriction) = {sm['p_restriction']:.3f}")
        print(f"mean labour share in sample -> capital share 1 - labsh = {1 - cs['labsh'].mean():.3f}")
        if label == "mrw_1960_85":
            bench += [
                ("coef ln(s_k)", "Solow unrestricted, non-oil", sm["coef_sk"], 1.42, "MRW 1992 Table I"),
                ("coef ln(n+g+d)", "Solow unrestricted, non-oil", sm["coef_ngd"], -1.97, "MRW 1992 Table I"),
                ("R2", "Solow unrestricted, non-oil", sm["R2"], 0.59, "MRW 1992 Table I"),
                ("alpha", "Solow restricted, non-oil", sm["alpha_solow"], 0.60, "MRW 1992 Table I"),
            ]
        cs_plot = cs
    save_table(pd.DataFrame(out).set_index(["sample", "model"]), "03_mrw_models")
    compare_to_benchmark(bench, "03_solow_mrw")

    fig, ax = plt.subplots(figsize=(6.5, 5))
    x = cs_plot["ln_sk"] - cs_plot["ln_ngd"]
    ax.scatter(x, cs_plot["ln_y1"], s=18, color=BLUE, alpha=.8)
    m = np.polyfit(x, cs_plot["ln_y1"], 1)
    xs = np.linspace(x.min(), x.max(), 50)
    ax.plot(xs, np.polyval(m, xs), color="#f47230")
    ax.set(xlabel="ln s_k − ln(n+g+δ)", ylabel="ln GDP per capita, 2019",
           title=f"Solow prediction holds in levels (slope {m[0]:.2f})")
    save_fig(fig, "03_mrw_restricted")


if __name__ == "__main__":
    main()
