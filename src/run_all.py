"""Run the pipeline in order and build outputs/summary_report.md.

    uv run python src/run_all.py            # fetch (cached) -> build panel -> all analyses
    uv run python src/run_all.py --refetch  # force re-download of the open data
    uv run python src/run_all.py 04 06      # only selected analyses (data steps still run if missing)
    uv run python src/run_all.py 11         # opt-in scripts (OPT_IN) run only when named; 11 takes ~1h+
"""
import json
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

from utils import FIGS, MANIFEST, OUT, PANEL, ROOT, TABLES

SRC = Path(__file__).resolve().parent
DATA_STEPS = ["00_fetch_data.py", "01_build_panel.py"]
SCRIPTS = sorted(p for p in SRC.glob("[0-9][0-9]_*.py") if p.name not in DATA_STEPS)
OPT_IN = {"11_bootstrap_coverage.py"}   # slow Monte Carlo of interval coverage: run only when named
LOGS = OUT / "logs"

KEY_TABLES = [   # (csv, heading, note)
    ("04_beta_convergence", "Beta convergence", "Total log change on initial log income; λ = −ln(1+β)/T."),
    ("04_phillips_sul", "Phillips–Sul log-t test", "H0: convergence; rejected when t < −1.65."),
    ("05_development_accounting", "Development accounting", "Share of cross-country income variance explained by K and H (α = 1/3)."),
    ("06_dynamic_panel", "Dynamic panel (5-year intervals)", "Credible ρ should lie between FE (down-biased) and pooled OLS (up-biased)."),
    ("10_headline", "Headline convergence speed", "Preferred dynamic-panel estimate after the Monte Carlo in 09; 90% country-bootstrap interval."),
    ("10_bias_corrected_panel", "Bias-corrected dynamic panel", "λ with 90% intervals; mc_bias_* = median simulated bias in λ at a true λ of 2% (09)."),
    ("10_shock_persistence", "Persistence of growth shocks", "AR(1) coefficient of 5-year growth shocks, estimated jointly with ρ."),
    ("09_monte_carlo_lambda_bias", "Monte Carlo: bias in λ (pp/yr)", "Median λ̂ − λ over 200 simulated panels shaped like the data; see 09_monte_carlo.py for the cells."),
    ("11_coverage_summary", "Monte Carlo: coverage of the 90% intervals (%)", "Share of simulated panels whose 90% interval contains the true ρ (11_bootstrap_coverage.py; Monte Carlo SE ≈ 3pp at 100 draws)."),
    ("11_ar2_rejection", "Monte Carlo: AR(2) test rejection rate at 5%", "Size in the iid cells, power in 'serial'; Arellano-Bond corrected vs naive variance."),
    ("07_ergodic", "Distribution dynamics", "Relative-income bins: 1960, 2019 and the ergodic limit of the 10-year Markov chain."),
    ("08_bace", "BACE: robust growth determinants", "Posterior inclusion probabilities; prior = 0.5."),
]


def run(script: Path, *extra) -> tuple[bool, float]:
    LOGS.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    proc = subprocess.run([sys.executable, str(script), *extra], cwd=SRC, capture_output=True, text=True)
    (LOGS / f"{script.stem}.log").write_text(proc.stdout + ("\n[stderr]\n" + proc.stderr if proc.stderr else ""))
    return proc.returncode == 0, time.time() - t0


def md_table(df: pd.DataFrame) -> list[str]:
    fmt = lambda v: f"{v:,.4f}" if isinstance(v, float) else str(v)
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(fmt(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return out


def build_report(status: dict) -> Path:
    man = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    lines = ["# Growth & Convergence: Summary Report", "",
             f"Data: Penn World Table 10.0 + World Bank WDI, retrieved {man.get('retrieved', '?')} "
             "(see `data/manifest.json` for URLs and checksums).", "",
             "## Run status", "", "| step | status | seconds |", "|---|---|---|"]
    for name, (ok, secs) in status.items():
        lines.append(f"| {name} | {'OK' if ok else 'FAILED (see outputs/logs)'} | {secs:.1f} |")
    lines += ["", "## Replication: estimates vs published benchmarks", "",
              "Differences are expected: PWT 10.0 revises PPPs and national accounts, and our variables differ",
              "from the originals (e.g. population rather than working-age growth; the PWT human-capital index",
              "rather than MRW's secondary-enrolment proxy).", ""]
    for csv in sorted(TABLES.glob("*_benchmark_comparison.csv")):
        df = pd.read_csv(csv)
        lines += [f"### {csv.stem.replace('_benchmark_comparison', '')}", ""] + md_table(df) + [""]
    lines += ["## Key results", ""]
    for stem, head, note in KEY_TABLES:
        p = TABLES / f"{stem}.csv"
        if p.exists():
            df = pd.read_csv(p)
            df = df.rename(columns={df.columns[0]: ""}) if df.columns[0].startswith("Unnamed") else df
            lines += [f"### {head}", "", f"_{note}_", ""] + md_table(df) + [""]
    lines += ["## Figures", ""]
    lines += [f"![{png.stem}](figures/{png.name})" for png in sorted(FIGS.glob("*.png"))]
    path = OUT / "summary_report.md"
    path.write_text("\n".join(lines) + "\n")
    return path


def main():
    args = sys.argv[1:]
    status = {}
    if "--refetch" in args or not MANIFEST.exists():
        status["00_fetch_data"] = run(SRC / "00_fetch_data.py", *(["--force"] if "--refetch" in args else []))
    if "--refetch" in args or not PANEL.exists() or "00_fetch_data" in status:
        status["01_build_panel"] = run(SRC / "01_build_panel.py")
    if not all(ok for ok, _ in status.values()):
        print("data step failed - see outputs/logs"); sys.exit(1)
    wanted = [a for a in args if not a.startswith("--")]
    todo = [s for s in SCRIPTS if any(s.name.startswith(w) for w in wanted)] if wanted else \
        [s for s in SCRIPTS if s.name not in OPT_IN]
    for s in todo:
        print(f"running {s.name:28s}", end=" ", flush=True)
        status[s.stem] = run(s)
        print(f"{'OK' if status[s.stem][0] else 'FAILED'}  ({status[s.stem][1]:.1f}s)")
    report = build_report(status)
    print(f"\nTables:  {TABLES.relative_to(ROOT)}/ ({len(list(TABLES.iterdir()))} files)\n"
          f"Figures: {FIGS.relative_to(ROOT)}/ ({len(list(FIGS.glob('*.png')))} files)\nReport:  {report.relative_to(ROOT)}")
    sys.exit(0 if all(ok for ok, _ in status.values()) else 1)


if __name__ == "__main__":
    main()
