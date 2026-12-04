"""Growth and development accounting.

Development accounting (Caselli 2005; Hall & Jones 1999):  y = A^{1/(1-a)} (K/Y)^{a/(1-a)} h,  per worker.
  y_KH = (K/Y)^{a/(1-a)} h; success = var(ln y_KH)/var(ln y);  alt: (p90/p10 of y_KH)/(p90/p10 of y).
Growth accounting (Solow 1957): g_y = a g_k + (1-a) g_h + g_A, per worker, with a = 1 - labsh (country-specific).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from utils import BLUE, ORANGE, AQUA, YELLOW, header, load_panel, save_fig, save_table, section

ALPHA = 1 / 3


def development_accounting(df: pd.DataFrame, year: int) -> dict:
    d = df[df.year == year].dropna(subset=["rgdpo", "cn", "emp", "hc"]).copy()
    d["y"] = d["rgdpo"] / d["emp"]
    d["ky"] = d["cn"] / d["rgdpo"]                         # current-PPP capital/output (level comparisons)
    d["y_kh"] = d["ky"] ** (ALPHA / (1 - ALPHA)) * d["hc"]
    d["A"] = d["y"] / d["y_kh"]
    v = lambda s: np.var(np.log(s))
    r = lambda s: s.quantile(.9) / s.quantile(.1)
    return {"year": year, "N": len(d), "var_ln_y": v(d["y"]), "var_ln_ykh": v(d["y_kh"]), "var_ln_A": v(d["A"]),
            "success_var": v(d["y_kh"]) / v(d["y"]), "success_9010": r(d["y_kh"]) / r(d["y"]),
            "cov_share_A": np.cov(np.log(d["A"]), np.log(d["y"]))[0, 1] / v(d["y"])}


def growth_accounting(df: pd.DataFrame, start: int, end: int) -> pd.DataFrame:
    a = df[df.year == start].set_index("countrycode")
    b = df[df.year == end].set_index("countrycode")
    alpha = 1 - df[df.year.between(start, end)].groupby("countrycode")["labsh"].mean()
    T = end - start
    g = lambda col: (np.log(b[col] / b["emp"]) - np.log(a[col] / a["emp"])) / T
    out = pd.DataFrame({"country": b["country"], "g_y": g("rgdpna"), "g_k": g("rnna"),
                        "g_h": (np.log(b["hc"]) - np.log(a["hc"])) / T, "alpha": alpha})
    out["contrib_k"] = out["alpha"] * out["g_k"]
    out["contrib_h"] = (1 - out["alpha"]) * out["g_h"]
    out["tfp"] = out["g_y"] - out["contrib_k"] - out["contrib_h"]
    return out.dropna()


def main() -> None:
    header("05  Growth & development accounting")
    df = load_panel()

    section(f"Development accounting (alpha = {ALPHA:.3f}); Caselli 2005 finds success ~0.4 for 1996")
    da = pd.DataFrame([development_accounting(df, y) for y in [1970, 1980, 1990, 2000, 2010, 2019]]).set_index("year")
    save_table(da, "05_development_accounting")

    section("Growth accounting 1990-2019, per worker (shares of g_y)")
    ga = growth_accounting(df, 1990, 2019)
    focus = ["USA", "GBR", "DEU", "JPN", "KOR", "CHN", "IND", "BRA", "MEX", "IDN", "NGA", "ZAF", "VNM", "POL", "ETH"]
    sel = ga.loc[[c for c in focus if c in ga.index]]
    save_table(sel[["country", "g_y", "contrib_k", "contrib_h", "tfp", "alpha"]], "05_growth_accounting_1990_2019")
    print(f"\nall countries: median TFP share of growth = "
          f"{(ga.loc[ga.g_y > 0.005, 'tfp'] / ga.loc[ga.g_y > 0.005, 'g_y']).median():.2f} (countries with g_y > 0.5%)")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), gridspec_kw={"width_ratios": [1, 1.6], "wspace": 0.45})
    ax = axes[0]
    ax.plot(da.index, da["success_var"], marker="o", color=BLUE, label="var(ln y_KH)/var(ln y)")
    ax.plot(da.index, da["success_9010"], marker="o", color=ORANGE, label="90/10 ratio share")
    ax.set(ylim=(0, 1), xlabel="year", title="Income gaps explained by K and H")
    ax.legend()
    ax = axes[1]
    s = sel.sort_values("g_y")[["g_y", "contrib_k", "contrib_h", "tfp"]] * 100
    idx = np.arange(len(s))
    pos, neg = np.zeros(len(s)), np.zeros(len(s))
    for col, color, lab in [("contrib_k", BLUE, "capital"), ("contrib_h", AQUA, "human capital"), ("tfp", YELLOW, "TFP")]:
        v = s[col].values
        left = np.where(v >= 0, pos, neg)
        ax.barh(idx, v, left=left, color=color, label=lab)
        pos, neg = pos + np.clip(v, 0, None), neg + np.clip(v, None, 0)
    ax.scatter(s["g_y"], idx, color="#191919", zorder=3, s=14, label="output/worker growth")
    ax.set_yticks(idx, sel.loc[s.index, "country"].str.slice(0, 18))
    ax.set(xlabel="% per year", title="Growth accounting per worker, 1990-2019")
    ax.legend(loc="lower right", fontsize=8)
    save_fig(fig, "05_accounting")


if __name__ == "__main__":
    main()
