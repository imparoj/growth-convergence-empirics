"""Build the README banner (light and dark) and the GitHub social-preview image from the processed panel.

Each line is one country's log real GDP per capita, 1960-2019 (PWT 10.0, 5-year rolling mean), coloured by its
1960 income quartile. Run from the project root after src/01_build_panel.py:

    uv run python assets/make_banner.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "assets"

THEMES = {
    "light": dict(bg="#ffffff", title="#0d1117", sub="#57606a",
                  lines=["#c42b2c", "#f47230", "#00a383", "#257de0"], alpha=0.35),
    "dark": dict(bg="#0d1117", title="#f0f6fc", sub="#8b949e",
                 lines=["#ff7b72", "#ffa657", "#3fb950", "#58a6ff"], alpha=0.45),
}


def load() -> pd.DataFrame:
    d = pd.read_parquet(ROOT / "data/processed/panel_annual.parquet", columns=["countrycode", "year", "ln_y"])
    d = d[(d.year >= 1960) & (d.year <= 2019)].dropna()
    wide = d.pivot(index="year", columns="countrycode", values="ln_y")
    wide = wide.loc[:, wide.notna().sum() >= 55].interpolate(limit_area="inside")
    # Drop the most volatile paths (oil producers, war collapses) so the picture reads as trends.
    vol = wide.diff().abs().max()
    wide = wide.loc[:, vol < vol.quantile(0.9)]
    return wide.rolling(5, center=True, min_periods=1).mean()


def fade(ax, bg: str, side: str, width: float) -> None:
    """Overlay a horizontal gradient from opaque background to transparent, in axes coordinates."""
    n = 256
    a = np.linspace(1, 0, n) ** 1.6 if side == "left" else np.linspace(1, 0, n)
    img = np.zeros((1, n, 4))
    img[..., :3] = to_rgba(bg)[:3]
    img[..., 3] = a
    ax.imshow(img, extent=[0, width, 0, 1], transform=ax.transAxes, aspect="auto", zorder=5)


def draw(wide: pd.DataFrame, theme: str, path: Path, social: bool = False) -> None:
    t = THEMES[theme]
    quart = pd.qcut(wide.bfill().iloc[0], 4, labels=False)
    size = (6.4, 3.2) if social else (12, 3.2)
    fig = plt.figure(figsize=size, dpi=200, facecolor=t["bg"])
    ax = fig.add_axes([0, 0, 1, 0.55] if social else [0.40, 0.10, 0.60, 0.80])
    ax.set_facecolor(t["bg"])
    for code in wide.columns:
        ax.plot(wide.index, wide[code], color=t["lines"][int(quart[code])], lw=1.0, alpha=t["alpha"],
                solid_capstyle="round")
    ax.set_xlim(1960, 2019)
    lo, hi = np.nanpercentile(wide.values, [0.5, 99.5])
    ax.set_ylim(lo - 0.4, hi + 0.6)
    ax.axis("off")
    if not social:
        fade(ax, t["bg"], "left", 0.45)

    if social:
        x0 = 0.07
        fig.text(x0, 0.84, "Growth & Convergence Empirics", color=t["title"], fontsize=21, fontweight="bold",
                 va="center")
        fig.text(x0, 0.71, "Do poor countries catch up? Solow, MRW, Barro, GMM and beyond,\n"
                 "replicated on open data with bias-corrected panel estimators.",
                 color=t["sub"], fontsize=9, va="center", linespacing=1.5)
    else:
        x0 = 0.045
        fig.text(x0, 0.66, "Growth & Convergence", color=t["title"], fontsize=30, fontweight="bold", va="center")
        fig.text(x0, 0.47, "Empirics", color=t["title"], fontsize=30, fontweight="light", va="center")
        fig.text(x0, 0.30, "Do poor countries catch up? Solow, MRW, Barro, GMM and beyond,\n"
                 "replicated on open data with bias-corrected panel estimators.",
                 color=t["sub"], fontsize=10.5, va="top", linespacing=1.5)
    if not social:
        fig.text(0.985, 0.035, f"{wide.shape[1]} countries · log real GDP per capita, 1960–2019 · PWT 10.0",
                 color=t["sub"], fontsize=7.5, va="bottom", ha="right", alpha=0.9)
    fig.savefig(path, facecolor=t["bg"])
    plt.close(fig)


def main() -> None:
    wide = load()
    draw(wide, "light", OUT / "banner-light.png")
    draw(wide, "dark", OUT / "banner-dark.png")
    draw(wide, "dark", OUT / "social-preview.png", social=True)
    print(f"wrote banner-light.png, banner-dark.png, social-preview.png ({wide.shape[1]} countries)")


if __name__ == "__main__":
    main()
