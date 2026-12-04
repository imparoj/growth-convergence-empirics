# Growth & Convergence: open-data empirics for graduate macro / growth courses

This project runs the core empirical growth literature from a first-year PhD or Master's growth sequence on
**real, freely downloadable data**. It starts with Solow, Mankiw-Romer-Weil and Barro, then covers
development accounting, dynamic-panel GMM, Quah's distribution dynamics and Bayesian model averaging. It
reports a replication against the published numbers wherever one exists.

## Quick start

```bash
uv sync                                  # creates .venv from pyproject.toml
uv run python src/run_all.py             # download (cached) -> build panel -> 7 analyses -> report
uv run python src/run_all.py 04 06       # selected analyses only
uv run python src/run_all.py --refetch   # re-download raw data
uv run python src/06_dynamic_panel.py    # any script on its own prints full results
```

Results are in `outputs/summary_report.md`, with the tables in `outputs/tables/`, the figures in
`outputs/figures/` and the console logs in `outputs/logs/`.

## Data (open, no API keys)

| Source | What | How |
|---|---|---|
| **Penn World Table 10.0** (Feenstra, Inklaar & Timmer 2015) | real GDP (output side and national accounts), population, employment, human-capital index, capital stock, labour share, investment share; 183 countries, 1950-2019 | `rug.nl/ggdc/docs/pwt100.xlsx` |
| **World Bank WDI** | life expectancy, trade/GDP, inflation, government consumption, secondary enrolment, GDP per capita (cross-check) | public v2 REST API |

`src/00_fetch_data.py` caches the raw files in `data/raw/` and writes `data/manifest.json` with each URL,
the retrieval date and a SHA-256 checksum. The sample keeps countries with at least 1m people. MRW-style
cross-sections also drop the oil producers that MRW excluded.

> PWT 10.01 / 11.0 are not available at a stable direct-download URL (the Dataverse files require
> interactive access). To upgrade, place the newer `.xlsx` in `data/raw/` and change `PWT_URL` and the file name in `00_fetch_data.py`.
> The Maddison Project Database (for pre-1950 history) is a natural extension but has no stable direct URL either.

## Pipeline

| Script | Topic | Key references |
|---|---|---|
| `00_fetch_data.py` | download + manifest | |
| `01_build_panel.py` | annual and 5-year panels, data dictionary, PWT-vs-WDI cross-check | |
| `02_descriptive.py` | income distribution and growth stylized facts | Jones (2016) *Facts of Growth* |
| `03_solow_mrw.py` | Solow / augmented Solow in levels, implied α, test of the restriction | Mankiw, Romer & Weil (1992) |
| `04_convergence.py` | absolute and conditional β-convergence, λ, σ-convergence, Phillips-Sul club test | Barro (1991); Barro & Sala-i-Martin (1992); Phillips & Sul (2007) |
| `05_growth_accounting.py` | development accounting and growth accounting | Hall & Jones (1999); Caselli (2005) |
| `06_dynamic_panel.py` | pooled OLS / FE / difference GMM / system GMM, written from scratch, instrument sensitivity | Islam (1995); Caselli, Esquivel & Lefort (1996); Blundell & Bond (1998); Bond, Hoeffler & Temple (2001); Roodman (2009) |
| `07_distribution.py` | kernel densities, Markov transition matrix, ergodic distribution | Quah (1993, 1996) |
| `08_robustness.py` | BACE model averaging over 256 models; specification checks | Sala-i-Martin, Doppelhofer & Miller (2004) |
| `09_monte_carlo.py` | Monte Carlo: every dynamic-panel estimator on simulated panels shaped like the data, at a known λ, under five failure modes (`--reps`, default 200; ~3 min on 8 cores) | |
| `10_bias_corrected_panel.py` | half-panel jackknife, simulation (indirect-inference) bias-corrected FE with and without AR(1) shocks, transformed ML; 90% country-bootstrap intervals for ρ and λ; picks the estimator 09 supports best (`--B`, default 499) | Hahn & Kuersteiner (2002); Hsiao, Pesaran & Tahmiscioglu (2002); Everaert & Pozzi (2007); Gouriéroux, Phillips & Yu (2010); Dhaene & Jochmans (2015) |
| `run_all.py` | runs everything and writes `outputs/summary_report.md` | |

Shared code: `utils.py` (paths, plot style, export, benchmark comparison), `common.py` (MRW cross-section
builder, λ formula, OLS helper) and `panel_bc.py` (the bias-corrected dynamic-panel estimators used by 09 and 10).

`04` now reports 90% country-bootstrap intervals for β and λ; `06` maps its GMM standard errors to λ intervals.

## Headline findings (PWT 10.0)

- **MRW replicates qualitatively.** On 1960-85 the textbook Solow model implies α ≈ 0.53 (MRW: 0.60). Adding
  human capital brings α down to ≈ 0.33 and raises R² from 0.54 to 0.78. The restriction β(s_k) = −β(n+g+δ)
  is rejected, unlike in MRW.
- **Conditional convergence holds, and absolute convergence appears only recently.** The unconditional β on
  initial income is about zero for 1960-85 and 1960-2019. For 1990-2019 it is negative and significant
  (−0.10, SE 0.04, λ ≈ 0.4%/yr), in line with Patel, Sandefur & Subramanian (2021). Conditional on s_k, n and h it implies λ ≈ 2%/yr
  (1960-85: 0.020, against MRW's 0.0137; 1990-2019: 0.025), close to the "iron law".
- **σ-divergence through about 2000, then a plateau.** Phillips-Sul rejects overall convergence.
- **TFP dominates income differences.** K and H explain only about 15-27% of the cross-country variance in
  output per worker. That is less than Caselli's roughly 40%, and the share falls over time.
- **Dynamic-panel GMM is fragile.** Difference GMM falls *below* the FE lower bound (weak instruments when
  ρ ≈ 1), and system GMM gives ρ ≈ 1.04. AR(2) rejects in every system specification, so the convergence
  speeds from these estimators should not be trusted. This is a useful classroom example of how hard it is
  to identify these models. `09` and `10` diagnose why and replace them.
- **Bias-corrected panel estimate: λ ≈ 3.0%/yr (90% CI 1.4–5.5%, half-life ≈ 23 years)** (`10`). The
  estimator is simulation (indirect-inference) bias-corrected FE that also estimates the persistence of
  growth shocks. Shocks are clearly persistent (φ = 0.24, CI 0.13–0.37). In the Monte Carlo (`09`) that
  persistence pushes every other estimator's λ down by 0.7–6.7pp, and it reproduces 06's symptom of system
  GMM above 1 with AR(2) rejected. The selected estimator stays within 0.3pp of the truth in every cell the
  data cannot rule out. Ignoring persistence, the jackknife, simulation-corrected FE and transformed ML give 1.7–2.2%.
  Two untestable caveats: investment that responds to same-period shocks, or measurement error in GDP, would
  each make this overstate λ by about 1.5pp. A defensible range is therefore roughly 1.5–3%/yr. Within FE
  (5.5%) and pooled OLS (0.8%) are far outside it.
- **Long-window cross-section λ is uninformative.** The 1960-2019 conditional + human capital λ of 8.7% has a
  90% bootstrap interval of [1.9%, ∞), and 47% of the draws reach β ≤ −1 (`04`).
- **Quah's polarisation shows up.** The ergodic distribution puts about 36% of countries below a quarter of
  mean income, against 15% in 1960.
- **BACE:** initial income and life expectancy are robust (PIP ≈ 1). Inflation, trade and the investment
  share are moderately robust, and government consumption and population growth are not.

## Caveats

- The AR(m) tests in `06` leave out the estimation-error correction term, and the GMM standard errors are
  one-step robust (no Windmeijer correction). Use Stata `xtabond2` or R `plm::pgmm` for publication-grade results.
- The MRW replication uses population growth (not working-age growth) and PWT `hc` (not the secondary
  enrolment share of the working-age population). Those choices explain much of the gap from the published
  coefficients.
- `panel_bc.py` estimators assume s_k and n are strictly exogenous. That is the price of not using weak
  lagged instruments. `09` measures the cost (the `endog` cell). The Monte Carlo reports bias, not the
  coverage of the bootstrap intervals: running a bootstrap inside each simulated draw would be too slow for the default run.
- Over long windows, λ = −ln(1+β)/T explodes as β → −1, so the 25-30 year windows are the ones to use.

## Possible extensions

Maddison long-run data; regional convergence (US states via BEA or FRED, EU NUTS-2 via Eurostat);
institutions and geography (Acemoglu-Johnson-Robinson settler mortality, an IV exercise); a
`notebooks/` walkthrough for teaching.
