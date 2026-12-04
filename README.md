<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="assets/banner-light.png">
  <img alt="Growth & Convergence Empirics: country income paths, 1960-2019" src="assets/banner-light.png" width="100%">
</picture>

<p align="center">
  <a href="pyproject.toml"><img alt="Python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white"></a>
  <a href="https://github.com/astral-sh/uv"><img alt="uv" src="https://img.shields.io/badge/env-uv-6C47FF?style=flat-square"></a>
  <a href="#data"><img alt="Data: PWT 10.0 + WDI" src="https://img.shields.io/badge/data-PWT%2010.0%20%C2%B7%20WDI-2E8B57?style=flat-square"></a>
  <a href="#reproducibility"><img alt="Reproducible" src="https://img.shields.io/badge/reproducible-one%20command-0969DA?style=flat-square"></a>
  <a href="notebooks/"><img alt="Notebooks" src="https://img.shields.io/badge/notebooks-3-F37626?style=flat-square&logo=jupyter&logoColor=white"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-lightgrey?style=flat-square"></a>
  <a href="CITATION.cff"><img alt="Cite" src="https://img.shields.io/badge/cite-CITATION.cff-8250DF?style=flat-square"></a>
</p>

<p align="center">
  <b><a href="#quick-start">Quick start</a></b> ·
  <b><a href="#results-at-a-glance">Results</a></b> ·
  <b><a href="#replication-scorecard">Replication</a></b> ·
  <b><a href="#pipeline">Pipeline</a></b> ·
  <b><a href="#teaching-notebooks">Notebooks</a></b> ·
  <b><a href="#citation">Cite</a></b>
</p>

<br>

**Do poor countries catch up with rich ones, and how fast?** This repository answers that question on real, freely downloadable data. It runs the empirical growth canon from a first-year PhD or Master's sequence, from Solow, Mankiw-Romer-Weil and Barro through development accounting, dynamic-panel GMM, Quah's distribution dynamics and Bayesian model averaging. Wherever a published number exists, it **replicates against it and reports the gap**.

It then goes past the textbook. Dynamic-panel GMM breaks down on this data, so the project **diagnoses why with a Monte Carlo**, **replaces it with a bias-corrected estimator**, and **checks by simulation that its confidence intervals cover the truth**.

<table>
<tr>
<td width="25%" valign="top"><b>Open data</b><br><sub>Penn World Table 10.0 and World Bank WDI. No API keys. Every download logged with a SHA-256 checksum.</sub></td>
<td width="25%" valign="top"><b>One command</b><br><sub>Download, panel build, every analysis and a Markdown report from <code>run_all.py</code>.</sub></td>
<td width="25%" valign="top"><b>Estimators from scratch</b><br><sub>Difference and system GMM with Windmeijer SEs, jackknife, indirect inference, transformed ML.</sub></td>
<td width="25%" valign="top"><b>Built to teach</b><br><sub>Three notebooks with exercises, and every script prints its full results on its own.</sub></td>
</tr>
</table>

## Results at a glance

<table>
<tr>
<td align="center" width="33%"><h2>3.0%<sub>/yr</sub></h2><sub><b>Convergence speed</b>, bias-corrected panel<br>90% CI 1.4–5.5% · half-life ≈ 23 years</sub></td>
<td align="center" width="33%"><h2>15–27%</h2><sub><b>Share of income variance</b> explained by<br>physical and human capital (Caselli: ~40%)</sub></td>
<td align="center" width="33%"><h2>36%</h2><sub><b>Countries below ¼ of mean income</b><br>in the ergodic distribution (15% in 1960)</sub></td>
</tr>
</table>

| Question | Answer on PWT 10.0 | Where |
|---|---|---|
| Do poor countries grow faster, unconditionally? | **Not until recently.** β ≈ 0 for 1960-85 and 1960-2019; for 1990-2019 it is −0.10 (SE 0.04), λ ≈ 0.4%/yr, in line with Patel, Sandefur & Subramanian (2021). | `04` |
| Conditional on savings, population growth and schooling? | **Yes, at about 2%/yr**: 0.020 for 1960-85 (MRW: 0.0137) and 0.025 for 1990-2019, close to the "iron law". | `04` |
| Is cross-country dispersion shrinking? | **No.** σ-divergence until about 2000, then a plateau. Phillips-Sul rejects overall convergence. | `04` |
| Does the augmented Solow model fit? | **Qualitatively.** Adding human capital cuts α from 0.53 to 0.33 and lifts R² from 0.54 to 0.78. The coefficient restriction is rejected, unlike in MRW. | `03` |
| What explains income gaps? | **Mostly TFP.** K and H explain 15-27% of the variance, and the share falls over time. | `05` |
| Can dynamic-panel GMM pin down λ? | **No.** Difference GMM falls below the FE bound, system GMM gives ρ ≈ 1.04, AR(2) rejects throughout. | `06`, `09` |
| So what is the panel estimate? | **λ ≈ 3.0%/yr**, with a defensible range of roughly **1.5–3%/yr** after the untestable caveats below. | `10` |
| Which growth correlates are robust? | Initial income and life expectancy (PIP ≈ 1). Inflation, trade and investment share are moderate; government consumption and population growth are not. | `08` |

<table>
<tr>
<td width="50%"><img src="outputs/figures/04_convergence.png" alt="Absolute vs conditional convergence and sigma convergence"><br><sub><b>Convergence.</b> Raw growth shows no catch-up; net of s<sub>k</sub>, n and h it does. Dispersion rises until about 2000.</sub></td>
<td width="50%"><img src="outputs/figures/07_distribution_dynamics.png" alt="Distribution dynamics"><br><sub><b>Distribution dynamics.</b> The distribution spreads out after 1960, and the poorest group is the stickiest state (85% stay over 10 years).</sub></td>
</tr>
<tr>
<td width="50%"><img src="outputs/figures/10_lambda_forest.png" alt="Convergence speed by estimator"><br><sub><b>λ by estimator.</b> Orange is the estimator the Monte Carlo supports; grey band is the 2% "iron law".</sub></td>
<td width="50%"><img src="outputs/figures/08_bace_pip.png" alt="BACE posterior inclusion probabilities"><br><sub><b>Model averaging.</b> Posterior inclusion probabilities over 256 models.</sub></td>
</tr>
</table>

## Replication scorecard

Published benchmarks against this repository's estimates. Gaps are expected: PWT 10.0 revises PPPs and national accounts, and the variables differ from the originals (see [Caveats](#caveats)).

| Quantity | Specification | Published | This repo | Source |
|---|---|---:|---:|---|
| α (capital share) | Solow, restricted, non-oil, 1960-85 | 0.60 | 0.53 | MRW (1992) Table I |
| R² | Solow, unrestricted, non-oil, 1960-85 | 0.59 | 0.54 | MRW (1992) Table I |
| β on ln y₀ | conditional + human capital, 1960-85 | −0.289 | −0.391 | MRW (1992) Table V |
| λ | conditional + human capital, 1960-85 | 0.0137 | 0.0199 | MRW (1992) Table V |
| λ | conditional + human capital, 1990-2019 | ≈ 0.02 | 0.0245 | Barro & Sala-i-Martin "iron law" |

The full table, including every coefficient, is written to [`outputs/summary_report.md`](outputs/summary_report.md) on each run.

## Quick start

```bash
git clone https://github.com/imparoj/growth-convergence-empirics.git
cd growth-convergence-empirics
uv sync                                  # create .venv from pyproject.toml + uv.lock
uv run python src/run_all.py             # download (cached) -> build panel -> analyses -> report
```

```bash
uv run python src/run_all.py 04 06       # selected analyses only
uv run python src/run_all.py --refetch   # re-download raw data
uv run python src/06_dynamic_panel.py    # any script on its own prints full results
uv run jupyter lab notebooks/            # teaching notebooks
```

Outputs land in `outputs/`: the report in `summary_report.md`, tables in `tables/`, figures in `figures/` and console logs in `logs/`.

## Why the panel estimate is 3%, not 0.8% or 5.5%

Short panels with a lagged dependent variable are biased: pooled OLS understates the speed of convergence and within-FE overstates it (Nickell bias). GMM is meant to fix that, but with ρ close to 1 the lagged-level instruments are weak.

1. **`06` shows the symptom.** Difference GMM lands *below* the FE lower bound; system GMM gives ρ ≈ 1.04; AR(2) rejects in every system specification.
2. **`09` finds the cause.** A Monte Carlo on panels shaped like the data, at a known λ, under five failure modes. Persistent growth shocks push every standard estimator's λ down by 0.7–6.7pp and reproduce `06`'s symptoms exactly.
3. **`10` fixes it.** Simulation (indirect-inference) bias-corrected FE that also estimates the shock persistence φ. Shocks are clearly persistent (φ = 0.24, CI 0.13–0.37), and this estimator stays within 0.3pp of the truth in every Monte Carlo cell the data cannot rule out.
4. **`11` checks the inference.** Coverage of the 90% bootstrap intervals in simulated panels, plus the size and power of the AR(2) test.

<details>
<summary><b>Caveats on the headline number</b></summary>

<br>

- Ignoring shock persistence, the jackknife, simulation-corrected FE and transformed ML give 1.7–2.2%.
- Two untestable channels would each make the estimate overstate λ by about 1.5pp: investment that responds to same-period shocks, and measurement error in GDP. A defensible range is therefore **roughly 1.5–3%/yr**. Within FE (5.5%) and pooled OLS (0.8%) are far outside it.
- Long windows do not help: the 1960-2019 cross-section λ of 8.7% has a 90% bootstrap interval of [1.9%, ∞), and 47% of draws reach β ≤ −1, where λ = −ln(1+β)/T is undefined.

<img src="outputs/figures/09_monte_carlo.png" alt="Monte Carlo of dynamic-panel estimators" width="720">

</details>

## Pipeline

```mermaid
flowchart LR
    A[("PWT 10.0<br/>World Bank WDI")] --> B["00 fetch<br/>+ checksums"]
    B --> C["01 build<br/>panels"]
    C --> D["02–05<br/>facts · Solow/MRW<br/>convergence · accounting"]
    C --> E["06–08<br/>GMM · distribution<br/>BACE"]
    E --> F["09 Monte Carlo"]
    F --> G["10 bias-corrected<br/>panel"]
    G --> H["11 coverage"]
    D --> R[["summary_report.md"]]
    E --> R
    G --> R
```

| Script | What it does | Key references |
|---|---|---|
| `00_fetch_data.py` | download, cache, write `data/manifest.json` | |
| `01_build_panel.py` | annual and 5-year panels, data dictionary, PWT-vs-WDI cross-check | |
| `02_descriptive.py` | income distribution and growth stylized facts | Jones (2016) |
| `03_solow_mrw.py` | Solow and augmented Solow in levels, implied α, restriction test | Mankiw, Romer & Weil (1992) |
| `04_convergence.py` | absolute and conditional β, λ, σ-convergence, Phillips-Sul clubs, bootstrap intervals | Barro (1991); Barro & Sala-i-Martin (1992); Phillips & Sul (2007) |
| `05_growth_accounting.py` | development and growth accounting | Hall & Jones (1999); Caselli (2005) |
| `06_dynamic_panel.py` | pooled OLS, FE, difference and system GMM from scratch; Windmeijer SEs; corrected AR(m) tests; instrument sensitivity | Islam (1995); Caselli, Esquivel & Lefort (1996); Arellano & Bond (1991); Blundell & Bond (1998); Windmeijer (2005); Roodman (2009) |
| `07_distribution.py` | kernel densities, Markov transitions, ergodic distribution | Quah (1993, 1996) |
| `08_robustness.py` | BACE over 256 models; specification checks | Sala-i-Martin, Doppelhofer & Miller (2004) |
| `09_monte_carlo.py` | every panel estimator at a known λ under five failure modes (`--reps`, default 200; ~3 min on 8 cores) | |
| `10_bias_corrected_panel.py` | jackknife, indirect-inference FE with and without AR(1) shocks, transformed ML; country-bootstrap intervals (`--B`, default 499) | Hahn & Kuersteiner (2002); Hsiao, Pesaran & Tahmiscioglu (2002); Everaert & Pozzi (2007); Gouriéroux, Phillips & Yu (2010); Dhaene & Jochmans (2015) |
| `11_bootstrap_coverage.py` | coverage of the `10` and `06` intervals by simulation; opt-in, ~35-40 min on 8 cores (`run_all.py 11`) | |
| `run_all.py` | orchestrates everything and writes the report | |

Shared modules: `utils.py` (paths, plot style, export, benchmark comparison), `common.py` (MRW cross-section, λ formula, OLS helper), `panel_bc.py` (bias-corrected estimators used by `09`–`11`).

<details>
<summary><b>Repository layout</b></summary>

```text
growth-convergence-empirics/
├── src/                  # numbered pipeline scripts + shared modules
├── notebooks/            # three teaching notebooks with exercises
├── outputs/
│   ├── summary_report.md # generated report with replication tables
│   ├── tables/           # every estimate as CSV / text
│   └── figures/          # every figure as PNG
├── data/
│   ├── manifest.json     # source URLs, retrieval dates, SHA-256 checksums
│   ├── raw/              # cached downloads (git-ignored)
│   └── processed/        # built panels (git-ignored)
├── assets/               # README banner and its generator
├── pyproject.toml
└── uv.lock
```

</details>

## Data

| Source | Variables | Access |
|---|---|---|
| **Penn World Table 10.0** (Feenstra, Inklaar & Timmer 2015) | real GDP (output side and national accounts), population, employment, human capital, capital stock, labour share, investment share; 183 countries, 1950-2019 | `rug.nl/ggdc/docs/pwt100.xlsx` |
| **World Bank WDI** | life expectancy, trade/GDP, inflation, government consumption, secondary enrolment, GDP per capita (cross-check) | public v2 REST API |

The sample keeps countries with at least 1m people. MRW-style cross-sections also drop the oil producers MRW excluded.

> [!NOTE]
> PWT 10.01 and 11.0 have no stable direct-download URL (the Dataverse files need interactive access). To upgrade, place the newer `.xlsx` in `data/raw/` and update `PWT_URL` and the file name in `00_fetch_data.py`.

## Teaching notebooks

| Notebook | Covers |
|---|---|
| [`01_solow_mrw`](notebooks/01_solow_mrw.ipynb) | the MRW cross-section, implied capital share, the restriction test, and why the numbers differ from the paper |
| [`02_convergence`](notebooks/02_convergence.ipynb) | absolute vs conditional β, λ = −ln(1+β)/T, why λ explodes as β → −1, σ-convergence |
| [`03_dynamic_panel`](notebooks/03_dynamic_panel.ipynb) | Nickell bias, difference and system GMM, why GMM fails here, the bias-corrected estimate and its coverage |

Each ends with exercises. Heavy simulations are read from `outputs/tables/`, so the notebooks run quickly. See [`notebooks/README.md`](notebooks/README.md).

## Reproducibility

- **Pinned environment.** `uv.lock` fixes every dependency version.
- **Logged inputs.** `data/manifest.json` records each source URL, retrieval date and SHA-256 checksum.
- **Seeded simulations.** The bootstrap, Monte Carlo and coverage scripts use fixed NumPy seeds.
- **Generated, not hand-edited.** Every number in `outputs/` comes from a script, and `summary_report.md` is rebuilt on each run.

## Caveats

- `06` includes Windmeijer-corrected SEs and the estimation-error term in the AR(m) tests. For publication-grade GMM, cross-check against Stata `xtabond2` or R `plm::pgmm`.
- The MRW replication uses population growth (not working-age growth) and PWT `hc` (not MRW's secondary-enrolment proxy). These choices explain much of the gap from the published coefficients.
- The `panel_bc.py` estimators assume s<sub>k</sub> and n are strictly exogenous, the price of avoiding weak lagged instruments. `09` measures the cost (the `endog` cell).
- Over long windows λ = −ln(1+β)/T explodes as β → −1, so the 25-30 year windows are the informative ones.

## Roadmap

- [ ] Maddison Project data for pre-1950 history
- [ ] Regional convergence: US states (BEA or FRED) and EU NUTS-2 regions (Eurostat)
- [ ] Institutions and geography: an IV exercise with Acemoglu-Johnson-Robinson settler mortality

## Citation

If you use this code or its results, please cite it. GitHub's **Cite this repository** button (from [`CITATION.cff`](CITATION.cff)) gives APA and BibTeX.

```bibtex
@software{imparo_growth_convergence_empirics,
  author = {Imparo, Joe},
  title  = {Growth \& Convergence Empirics: Open-Data Replications for Graduate Growth Courses},
  year   = {2026},
  url    = {https://github.com/imparoj/growth-convergence-empirics}
}
```

Please also cite the data: Feenstra, Inklaar & Timmer (2015), "The Next Generation of the Penn World Table", *American Economic Review* 105(10), and the World Bank's World Development Indicators.

## License

Code is released under the [MIT License](LICENSE). The data belong to their providers: see the Penn World Table and World Bank terms of use.

<details>
<summary><b>References</b></summary>

<br>

Arellano & Bond (1991) · Barro (1991) · Barro & Sala-i-Martin (1992) · Blundell & Bond (1998) · Bond, Hoeffler & Temple (2001) · Caselli (2005) · Caselli, Esquivel & Lefort (1996) · Dhaene & Jochmans (2015) · Everaert & Pozzi (2007) · Feenstra, Inklaar & Timmer (2015) · Gouriéroux, Phillips & Yu (2010) · Hahn & Kuersteiner (2002) · Hall & Jones (1999) · Hsiao, Pesaran & Tahmiscioglu (2002) · Islam (1995) · Jones (2016) · Mankiw, Romer & Weil (1992) · Patel, Sandefur & Subramanian (2021) · Phillips & Sul (2007) · Quah (1993, 1996) · Roodman (2009) · Sala-i-Martin, Doppelhofer & Miller (2004) · Windmeijer (2005)

</details>
