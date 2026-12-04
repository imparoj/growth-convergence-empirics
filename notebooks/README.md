# Teaching notebooks

Run: `uv sync`, then `uv run jupyter lab notebooks/` (run from the project root; the notebooks add `../src` to `sys.path` and read cached tables from `outputs/tables/`). Each ends with exercises.

| Notebook | What it teaches |
|---|---|
| `01_solow_mrw.ipynb` | Solow and Mankiw-Romer-Weil (1992): the MRW cross-section, textbook and augmented Solow in levels, implied capital share alpha, test of the restriction, comparison with MRW's published numbers and why they differ. |
| `02_convergence.ipynb` | Absolute vs conditional beta-convergence, lambda = -ln(1+beta)/T, why absolute convergence only appears for 1990-2019, why long-window lambda blows up as beta -> -1, sigma convergence. |
| `03_dynamic_panel.ipynb` | Dynamic panel on 5-year intervals: Nickell bias (pooled OLS vs FE), difference and system GMM with Windmeijer-corrected SEs and corrected AR(2) tests, the Monte Carlo showing why GMM fails, the bias-corrected estimate, and coverage results. |

Notes:
- Only light computation runs live (OLS, one FE fit, one difference and one system GMM fit). The Monte Carlo (`09`), the bias-corrected panel with bootstrap (`10`) and the coverage study (`11`) are **read** from `outputs/tables/*.csv`; re-run those scripts to refresh them, then re-execute the notebook.
- Section (f) of notebook 3 displays whatever `11_coverage_summary.csv` and `11_ar2_rejection.csv` currently hold.
- Re-execute in place: `uv run jupyter nbconvert --to notebook --execute --inplace notebooks/<name>.ipynb`.
