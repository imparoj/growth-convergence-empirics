"""Shared helpers: paths, data loading, plot style, table/figure export, benchmark comparison."""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # scripts run headless; figures go to outputs/figures
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from cycler import cycler  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
PANEL = PROC / "panel_annual.parquet"
PANEL5 = PROC / "panel_5yr.parquet"
MANIFEST = ROOT / "data" / "manifest.json"
OUT = ROOT / "outputs"
TABLES = OUT / "tables"
FIGS = OUT / "figures"
for _d in (TABLES, FIGS, RAW, PROC):
    _d.mkdir(parents=True, exist_ok=True)

warnings.filterwarnings("ignore", category=FutureWarning)

# ---------------------------------------------------------------- plot style
# Categorical palette in a fixed order (validated for colour-vision deficiency on adjacent pairs).
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = PALETTE
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"
# Diverging blue <-> gray <-> red map for correlations
DIVERGING = LinearSegmentedColormap.from_list("div", ["#1757ac", "#84b9f3", "#efefef", "#f39a9a", "#c42b2c"])

plt.rcParams.update({
    "axes.prop_cycle": cycler(color=PALETTE),
    "figure.dpi": 110, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.labelcolor": TEXT_2, "text.color": TEXT,
    "axes.edgecolor": "#bbbbbb", "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": TEXT_2, "ytick.color": TEXT_2,
    "lines.linewidth": 2, "lines.markersize": 5,
    "legend.frameon": False, "patch.linewidth": 0,
})


# ---------------------------------------------------------------- data
def load_panel(five_year: bool = False) -> pd.DataFrame:
    """Processed country-year panel (run 00_fetch_data.py then 01_build_panel.py first)."""
    path = PANEL5 if five_year else PANEL
    if not path.exists():
        raise FileNotFoundError(f"{path} missing - run src/00_fetch_data.py and src/01_build_panel.py first.")
    return pd.read_parquet(path)


# ---------------------------------------------------------------- output
def header(title: str) -> None:
    bar = "=" * 78
    print(f"\n{bar}\n{title}\n{bar}")


def section(title: str) -> None:
    print(f"\n--- {title} " + "-" * max(0, 72 - len(title)))


def save_table(df: pd.DataFrame, name: str, index: bool = True, show: bool = True) -> Path:
    path = TABLES / f"{name}.csv"
    df.to_csv(path, index=index)
    if show:
        with pd.option_context("display.width", 140, "display.max_columns", 20,
                               "display.float_format", "{:,.4f}".format):
            print(df)
    return path


def save_text(text: str, name: str) -> Path:
    """Save a full model summary (e.g. statsmodels .summary()) as text."""
    path = TABLES / f"{name}.txt"
    path.write_text(str(text))
    return path


def save_fig(fig, name: str) -> Path:
    path = FIGS / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    print(f"[figure] {path.relative_to(ROOT)}")
    return path


def compare_to_benchmark(rows: list[tuple], script: str) -> pd.DataFrame:
    """rows: (parameter, method, estimate, published_benchmark, source). Saved as
    <script>_benchmark_comparison.csv, which run_all.py collects into the summary report.
    Differences are expected: the data are newer/revised than the original papers."""
    df = pd.DataFrame(rows, columns=["parameter", "method", "estimate", "benchmark", "source"])
    df["diff"] = df["estimate"] - df["benchmark"]
    section("Estimates vs. published benchmarks")
    save_table(df, f"{script}_benchmark_comparison", index=False)
    return df
