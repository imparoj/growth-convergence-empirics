<div align="center">

# 📈 Growth & Convergence Empirics

### Do poor countries catch up? A reproducible, open-data answer.

**The core empirical growth literature, replicated end to end on real data, with every estimator written to be inspected.**

[![Python](https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![uv](https://img.shields.io/badge/managed%20with-uv-6C47FF)](https://github.com/astral-sh/uv)
[![Data](https://img.shields.io/badge/data-PWT%2010.0%20%2B%20World%20Bank%20WDI-2E8B57)](#-data)
[![No API keys](https://img.shields.io/badge/API%20keys-none%20needed-brightgreen)](#-data)
[![Notebooks](https://img.shields.io/badge/teaching-3%20notebooks-F37626?logo=jupyter&logoColor=white)](notebooks/)

[**Quick start**](#-quick-start) · [**Headline findings**](#-headline-findings) · [**Pipeline**](#-pipeline) · [**Data**](#-data) · [**Caveats**](#-caveats)

<br>

<img src="outputs/figures/10_lambda_forest.png" alt="Convergence speed by estimator" width="820">

<sub>Convergence speed λ by estimator. The orange estimate is the one the Monte Carlo supports. The grey band is the 2% "iron law".</sub>

</div>

---

## ✨ What is this?

A first-year PhD or Master's growth sequence, turned into code you can run. It starts with **Solow**, **Mankiw-Romer-Weil** and **Barro**, then moves through development accounting, dynamic-panel GMM, **Quah's** distribution dynamics and Bayesian model averaging. Wherever a published number exists, it **replicates against it** and reports the gap.

It also goes past the textbook. Dynamic-panel GMM turns out to be fragile on this data, so the project **diagnoses why with a Monte Carlo** and **replaces it with a bias-corrected estimator**, with bootstrap intervals.

| 🔓 **Open data** | 🔁 **Reproducible** | 🧪 **Stress-tested** | 🎓 **Teachable** |
|---|---|---|---|
| PWT 10.0 + World Bank WDI. No keys. SHA-256 manifest of every download. | One command runs download → panel → analyses → report. | Monte Carlo of every estimator under five failure modes. | Three notebooks with exercises. |

---

## 🚀 Quick start

```bash
uv sync                                  # creates .venv from pyproject.toml
uv run python src/run_all.py             # download (cached) -> build panel -> 7 analyses -> report
uv run python src/run_all.py 04 06       # selected analyses only
uv run python src/run_all.py --refetch   # re-download raw data
uv run python src/06_dynamic_panel.py    # any script on its own prints full results
```

Results land in `outputs/summary_report.md`, with tables in `outputs/tables/`, figures in `outputs/figures/` and console logs in `outputs/logs/`.

Prefer to learn interactively?

```bash
uv run jupyter lab notebooks/
```

---

## 🔬 Headline findings

*All numbers use PWT 10.0.*

<table>
<tr>
<td width="33%" align="center"><h3>λ ≈ 3.0%/yr</h3><sub>bias-corrected panel estimate<br>90% CI 1.4–5.5% · half-life ≈ 23 yrs</sub></td>
<td width="33%" align="center"><h3>α ≈ 0.33</h3><sub>capital share in the MRW model with human capital<br>(0.53 without it; MRW: 0.60)</sub></td>
<td width="33%" align="center"><h3>~36%</h3><sub>of countries below ¼ of mean income in the ergodic distribution<br>(15% in 1960)</sub></td>
</tr>
</table>

### 1. Conditional convergence holds. Absolute convergence appears only recently.
<img src="outputs/figures/04_convergence.png" alt="Absolute vs conditional convergence and sigma convergence" width="760">

- The unconditional β on initial income is about zero for 1960-85 and 1960-2019. For **1990-2019** it is negative and significant (**−0.10**, SE 0.04, λ ≈ 0.4%/yr), in line with Patel, Sandefur & Subramanian (2021).
- Conditional on s<sub>k</sub>, n and h, λ ≈ **2%/yr** (1960-85: 0.020 against MRW's 0.0137; 1990-2019: 0.025), close to the "iron law".
- **σ-divergence through about 2000, then a plateau.** Phillips-Sul rejects overall convergence.

### 2. MRW replicates qualitatively
On 1960-85 the textbook Solow model implies α ≈ 0.53 (MRW: 0.60). Adding human capital brings α down to ≈ 0.33 and raises R² from 0.54 to 0.78. The restriction β(s<sub>k</sub>) = −β(n+g+δ) is **rejected**, unlike in MRW.

### 3. TFP dominates income differences
K and H explain only about **15-27%** of the cross-country variance in output per worker. That is less than Caselli's roughly 40%, and the share falls over time.

### 4. Quah's polarisation shows up
The ergodic distribution puts about **36%** of countries below a quarter of mean income, against 15% in 1960.

<img src="outputs/figures/07_distribution_dynamics.png" alt="Distribution dynamics" width="760">

### 5. Dynamic-panel GMM is fragile, so the project fixes it
Difference GMM falls *below* the FE lower bound (weak instruments when ρ ≈ 1), and system GMM gives ρ ≈ 1.04. AR(2) rejects in every system specification, so the convergence speeds from these estimators should not be trusted. This makes a useful classroom example of how hard these models are to identify. `09` and `10` diagnose why and replace them.

<details>
<summary><b>The bias-corrected estimate, in detail (click to expand)</b></summary>

<br>

**λ ≈ 3.0%/yr (90% CI 1.4–5.5%, half-life ≈ 23 years)** (`10`). The estimator is simulation (indirect-inference) bias-corrected FE that also estimates the persistence of growth shocks.

- Shocks are clearly persistent (φ = 0.24, CI 0.13–0.37).
- In the Monte Carlo (`09`) that persistence pushes every other estimator's λ down by 0.7–6.7pp. It also reproduces `06`'s symptom of system GMM above 1 with AR(2) rejected.
- The selected estimator stays within 0.3pp of the truth in every cell the data cannot rule out.
- Ignoring persistence, the jackknife, simulation-corrected FE and transformed ML give 1.7–2.2%.
- Two untestable caveats: investment that responds to same-period shocks, or measurement error in GDP, would each make this overstate λ by about 1.5pp. **A defensible range is therefore roughly 1.5–3%/yr.** Within FE (5.5%) and pooled OLS (0.8%) are far outside it.

<img src="outputs/figures/09_monte_carlo.png" alt="Monte Carlo of dynamic-panel estimators" width="700">

</details>

### 6. Long-window cross-section λ is uninformative
The 1960-2019 conditional + human capital λ of 8.7% has a 90% bootstrap interval of [1.9%, ∞), and 47% of the draws reach β ≤ −1 (`04`).

### 7. BACE: what is robust?
Initial income and life expectancy are robust (PIP ≈ 1). Inflation, trade and the investment share are moderately robust. Government consumption and population growth are not.

<img src="outputs/figures/08_bace_pip.png" alt="BACE posterior inclusion probabilities" width="620">

---

## 🧭 Pipeline

```mermaid
flowchart LR
    A[("PWT 10.0<br>World Bank WDI")] --> B["00 fetch<br>+ checksums"]
    B --> C["01 build<br>panels"]
    C --> D["02-05<br>stylized facts · Solow/MRW<br>convergence · accounting"]
    C --> E["06-08<br>GMM · distribution<br>BACE"]
    E --> F["09 Monte Carlo"]
    F --> G["10 bias-corrected<br>panel"]
    G --> H["11 bootstrap<br>coverage"]
    D --> R[["summary_report.md"]]
    G --> R
```

| Script | Topic | Key references |
|---|---|---|
| `00_fetch_data.py` | download + manifest | |
| `01_build_panel.py` | annual and 5-year panels, data dictionary, PWT-vs-WDI cross-check | |
| `02_descriptive.py` | income distribution and growth stylized facts | Jones (2016) *Facts of Growth* |
| `03_solow_mrw.py` | Solow / augmented Solow in levels, implied α, test of the restriction | Mankiw, Romer & Weil (1992) |
| `04_convergence.py` | absolute and conditional β-convergence, λ, σ-convergence, Phillips-Sul club test, 90% country-bootstrap intervals for β and λ | Barro (1991); Barro & Sala-i-Martin (1992); Phillips & Sul (2007) |
| `05_growth_accounting.py` | development accounting and growth accounting | Hall & Jones (1999); Caselli (2005) |
| `06_dynamic_panel.py` | pooled OLS / FE / difference GMM / system GMM, written from scratch, instrument sensitivity, Windmeijer SEs, corrected AR(m) tests, λ intervals | Islam (1995); Caselli, Esquivel & Lefort (1996); Blundell & Bond (1998); Bond, Hoeffler & Temple (2001); Roodman (2009) |
| `07_distribution.py` | kernel densities, Markov transition matrix, ergodic distribution | Quah (1993, 1996) |
| `08_robustness.py` | BACE model averaging over 256 models; specification checks | Sala-i-Martin, Doppelhofer & Miller (2004) |
| `09_monte_carlo.py` | every dynamic-panel estimator on simulated panels shaped like the data, at a known λ, under five failure modes (`--reps`, default 200; ~3 min on 8 cores) | |
| `10_bias_corrected_panel.py` | half-panel jackknife, simulation (indirect-inference) bias-corrected FE with and without AR(1) shocks, transformed ML; 90% country-bootstrap intervals for ρ and λ; picks the estimator `09` supports best (`--B`, default 499) | Hahn & Kuersteiner (2002); Hsiao, Pesaran & Tahmiscioglu (2002); Everaert & Pozzi (2007); Gouriéroux, Phillips & Yu (2010); Dhaene & Jochmans (2015) |
| `11_bootstrap_coverage.py` | do the 90% intervals from `10` (and `06`) cover the truth in simulated panels? Opt-in: ~35-40 min on 8 cores at the defaults (`uv run python src/run_all.py 11`) | |
| `run_all.py` | runs everything and writes `outputs/summary_report.md` | |

Shared code: `utils.py` (paths, plot style, export, benchmark comparison), `common.py` (MRW cross-section builder, λ formula, OLS helper) and `panel_bc.py` (the bias-corrected dynamic-panel estimators used by `09`, `10` and `11`).

---

## 🗄️ Data

Open, no API keys.

| Source | What | How |
|---|---|---|
| **Penn World Table 10.0** (Feenstra, Inklaar & Timmer 2015) | real GDP (output side and national accounts), population, employment, human-capital index, capital stock, labour share, investment share; 183 countries, 1950-2019 | `rug.nl/ggdc/docs/pwt100.xlsx` |
| **World Bank WDI** | life expectancy, trade/GDP, inflation, government consumption, secondary enrolment, GDP per capita (cross-check) | public v2 REST API |

`src/00_fetch_data.py` caches the raw files in `data/raw/` and writes `data/manifest.json` with each URL, the retrieval date and a SHA-256 checksum. The sample keeps countries with at least 1m people. MRW-style cross-sections also drop the oil producers that MRW excluded.

> **Upgrading PWT.** PWT 10.01 / 11.0 are not available at a stable direct-download URL (the Dataverse files require interactive access). To upgrade, place the newer `.xlsx` in `data/raw/` and change `PWT_URL` and the file name in `00_fetch_data.py`. The Maddison Project Database (for pre-1950 history) is a natural extension but has no stable direct URL either.

---

## 🎓 Teaching notebooks

Run `uv run jupyter lab notebooks/` from the project root. Each notebook ends with exercises.

| Notebook | What it teaches |
|---|---|
| [`01_solow_mrw`](notebooks/01_solow_mrw.ipynb) | the MRW cross-section, implied capital share, test of the restriction, why the numbers differ from the paper |
| [`02_convergence`](notebooks/02_convergence.ipynb) | absolute vs conditional β, λ = −ln(1+β)/T, why λ blows up as β → −1, σ-convergence |
| [`03_dynamic_panel`](notebooks/03_dynamic_panel.ipynb) | Nickell bias, difference and system GMM, the Monte Carlo showing why GMM fails, the bias-corrected estimate, coverage |

More detail in [`notebooks/README.md`](notebooks/README.md).

---

## ⚠️ Caveats

- The GMM standard errors in `06` include the Windmeijer correction and the AR(m) tests include the estimation-error term, but for publication-grade results cross-check with Stata `xtabond2` or R `plm::pgmm`.
- The MRW replication uses population growth (not working-age growth) and PWT `hc` (not the secondary enrolment share of the working-age population). Those choices explain much of the gap from the published coefficients.
- `panel_bc.py` estimators assume s<sub>k</sub> and n are strictly exogenous. That is the price of not using weak lagged instruments. `09` measures the cost (the `endog` cell). `11` checks the coverage of the bootstrap intervals by simulation.
- Over long windows, λ = −ln(1+β)/T explodes as β → −1, so the 25-30 year windows are the ones to use.

## 🔭 Possible extensions

- 🌍 Maddison long-run data
- 🗺️ Regional convergence: US states via BEA or FRED, EU NUTS-2 via Eurostat
- 🏛️ Institutions and geography: Acemoglu-Johnson-Robinson settler mortality, an IV exercise

---

<div align="center">
<sub>Built on the Penn World Table 10.0 and World Bank WDI. See <code>data/manifest.json</code> for exact sources and checksums.</sub>
</div>
