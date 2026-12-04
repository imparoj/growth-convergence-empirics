"""Distribution dynamics (Quah 1993, 1996, 'twin peaks').

Relative income x_i = y_i / world mean (unweighted). Kernel densities by year; a discrete Markov chain
on relative-income bins estimated from 10-year transitions, and its ergodic (long-run) distribution.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
from scipy.signal import argrelextrema

from utils import PALETTE, DIVERGING, header, load_panel, save_fig, save_table, section

BINS = [0, 0.25, 0.5, 1, 2, np.inf]
LABELS = ["<1/4", "1/4-1/2", "1/2-1", "1-2", ">2"]
STEP = 10


def ergodic(P: np.ndarray) -> np.ndarray:
    w, v = np.linalg.eig(P.T)
    pi = np.real(v[:, np.argmin(np.abs(w - 1))])
    return pi / pi.sum()


def main() -> None:
    header("07  Distribution dynamics")
    df = load_panel()
    wide = df[df.year >= 1960].pivot(index="year", columns="countrycode", values="y")
    rel = wide.div(wide.mean(axis=1), axis=0)

    section("Kernel density modes of ln relative income")
    grid = np.linspace(-4, 2.5, 400)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    modes = []
    for yr, col in zip([1960, 1980, 2000, 2019], PALETTE):
        x = np.log(rel.loc[yr].dropna())
        dens = gaussian_kde(x)(grid)
        mx = grid[argrelextrema(dens, np.greater)[0]]
        modes.append({"year": yr, "N": len(x), "n_modes": len(mx), "modes_rel_income": ", ".join(f"{np.exp(m):.2f}" for m in mx)})
        axes[0].plot(grid, dens, color=col, label=f"{yr} (N={len(x)})")
    save_table(pd.DataFrame(modes).set_index("year"), "07_kde_modes")
    axes[0].set(xlabel="ln(GDP per capita / cross-country mean)", ylabel="density", title="Cross-country income distribution")
    axes[0].legend()

    section(f"{STEP}-year transition matrix (start years every 5 years, 1960-2005)")
    pairs = []
    for t in range(1960, 2019 - STEP + 1, 5):          # start years every 5y; 10y transitions
        a, b = rel.loc[t], rel.loc[t + STEP]
        ok = a.notna() & b.notna()
        pairs.append(pd.DataFrame({"from": pd.cut(a[ok], BINS, labels=LABELS), "to": pd.cut(b[ok], BINS, labels=LABELS)}))
    pairs = pd.concat(pairs)
    counts = pd.crosstab(pairs["from"], pairs["to"]).reindex(index=LABELS, columns=LABELS, fill_value=0)
    P = counts.div(counts.sum(axis=1), axis=0)
    P["N_obs"] = counts.sum(axis=1)
    save_table(P, "07_transition_matrix")

    pi = ergodic(P[LABELS].values)
    init = pd.cut(rel.loc[1960].dropna(), BINS, labels=LABELS).value_counts(normalize=True).reindex(LABELS)
    last = pd.cut(rel.loc[2019].dropna(), BINS, labels=LABELS).value_counts(normalize=True).reindex(LABELS)
    dist = pd.DataFrame({"1960": init, "2019": last, "ergodic": pi}, index=LABELS)
    section("Distribution across bins: observed vs ergodic")
    save_table(dist, "07_ergodic")
    print("Quah's 'twin peaks': mass accumulating at both ends (<1/4 and >1) signals polarisation, not convergence.")

    ax = axes[1]
    im = ax.imshow(P[LABELS].values, cmap="Blues", vmin=0, vmax=1)
    for i in range(len(LABELS)):
        for j in range(len(LABELS)):
            v = P[LABELS].values[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", color="white" if v > .5 else "#191919", fontsize=9)
    ax.set_xticks(range(len(LABELS)), LABELS); ax.set_yticks(range(len(LABELS)), LABELS)
    ax.set(xlabel=f"relative income after {STEP} years", ylabel="relative income at start",
           title=f"{STEP}-year transition probabilities")
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=.046)
    save_fig(fig, "07_distribution_dynamics")


if __name__ == "__main__":
    main()
