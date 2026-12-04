"""Stylized facts of cross-country income: distribution, dispersion over time, growth vs initial income."""
from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from utils import BLUE, ORANGE, TEXT_2, header, load_panel, save_fig, save_table, section


def main() -> None:
    header("02  Descriptive stylized facts")
    df = load_panel()

    section("Income per capita by decade (PWT rgdpo/pop, 2017 US$)")
    d = df[df.year.isin([1960, 1980, 2000, 2019])]
    tab = d.groupby("year")["y"].describe(percentiles=[.1, .5, .9])
    tab["p90/p10"] = tab["90%"] / tab["10%"]
    save_table(tab[["count", "mean", "10%", "50%", "90%", "p90/p10"]], "02_income_by_year")

    section("Richest and poorest 5 (2019)")
    last = df[df.year == 2019].dropna(subset=["y"]).sort_values("y")
    save_table(last[["country", "y"]].iloc[np.r_[0:5, -5:0]].set_index("country"), "02_extremes_2019")

    # Figure: log income 1960 vs 2019 (45-degree line)
    w = df[df.year.isin([1960, 2019])].pivot(index="countrycode", columns="year", values="ln_y").dropna()
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(w[1960], w[2019], s=18, color=BLUE, alpha=.8)
    lo, hi = w.min().min() - .2, w.max().max() + .2
    ax.plot([lo, hi], [lo, hi], color=TEXT_2, lw=1, ls="--", label="45° line (no growth)")
    for c in ["USA", "CHN", "KOR", "BWA", "COD", "IND", "NER", "SGP"]:
        if c in w.index:
            ax.annotate(c, (w.loc[c, 1960], w.loc[c, 2019]), fontsize=8, xytext=(3, 3), textcoords="offset points")
    ax.set(xlabel="ln GDP per capita, 1960", ylabel="ln GDP per capita, 2019",
           title=f"Income 1960 vs 2019 ({len(w)} countries)")
    ax.legend()
    save_fig(fig, "02_income_1960_vs_2019")

    # Figure: world growth rate distribution by decade
    df["decade"] = (df.year // 10) * 10
    g = df[df.decade.between(1960, 2010)].groupby(["countrycode", "decade"])["growth"].mean().unstack()
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.boxplot([g[c].dropna() * 100 for c in g.columns], labels=[f"{c}s" for c in g.columns],
               medianprops={"color": ORANGE})
    ax.axhline(0, color=TEXT_2, lw=.8)
    ax.set(ylabel="avg annual growth, %", title="Country growth rates by decade")
    save_fig(fig, "02_growth_by_decade")


if __name__ == "__main__":
    main()
