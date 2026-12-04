# Growth & Convergence: Summary Report

Data: Penn World Table 10.0 + World Bank WDI, retrieved 2026-12-04 (see `data/manifest.json` for URLs and checksums).

## Run status

| step | status | seconds |
|---|---|---|
| 10_bias_corrected_panel | OK | 105.6 |

## Replication: estimates vs published benchmarks

Differences are expected: PWT 10.0 revises PPPs and national accounts, and our variables differ
from the originals (e.g. population rather than working-age growth; the PWT human-capital index
rather than MRW's secondary-enrolment proxy).

### 03_solow_mrw

| parameter | method | estimate | benchmark | source | diff |
|---|---|---|---|---|---|
| coef ln(s_k) | Solow unrestricted, non-oil | 0.8891 | 1.4200 | MRW 1992 Table I | -0.5309 |
| coef ln(n+g+d) | Solow unrestricted, non-oil | -3.3503 | -1.9700 | MRW 1992 Table I | -1.3803 |
| R2 | Solow unrestricted, non-oil | 0.5432 | 0.5900 | MRW 1992 Table I | -0.0468 |
| alpha | Solow restricted, non-oil | 0.5303 | 0.6000 | MRW 1992 Table I | -0.0697 |

### 04_convergence

| parameter | method | estimate | benchmark | source | diff |
|---|---|---|---|---|---|
| beta (ln y0) | absolute, non-oil 1960-85 | 0.0226 | 0.0940 | MRW 1992 Table III | -0.0714 |
| beta (ln y0) | conditional Solow, 1960-85 | -0.1815 | -0.1410 | MRW 1992 Table IV | -0.0405 |
| beta (ln y0) | conditional + human capital, 1960-85 | -0.3912 | -0.2890 | MRW 1992 Table V | -0.1022 |
| lambda | conditional + human capital, 1960-85 | 0.0199 | 0.0137 | MRW 1992 Table V | 0.0062 |
| lambda | conditional + human capital, 1990-2019 | 0.0245 | 0.0200 | Barro & Sala-i-Martin 'iron law' | 0.0045 |

### 06_dynamic_panel

| parameter | method | estimate | benchmark | source | diff |
|---|---|---|---|---|---|
| lambda | Pooled OLS 5-yr panel | 0.0083 | 0.0200 | ~2%/yr cross-section consensus (Barro & Sala-i-Martin) | -0.0117 |

## Key results

### Beta convergence

_Total log change on initial log income; λ = −ln(1+β)/T._

| sample | spec | N | beta | se | beta_lo | beta_hi | lambda | lambda_lo | lambda_hi | P(lambda=inf) | half_life_yrs | R2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1960-85 (MRW) | absolute | 100 | 0.0226 | 0.0506 | -0.0612 | 0.0993 | -0.0009 | -0.0038 | 0.0025 | 0.0000 | inf | 0.0018 |
| 1960-85 (MRW) | conditional (Solow) | 100 | -0.1815 | 0.0791 | -0.3142 | -0.0519 | 0.0080 | 0.0021 | 0.0151 | 0.0000 | 86.5386 | 0.2199 |
| 1960-85 (MRW) | conditional (+ human capital) | 96 | -0.3912 | 0.0996 | -0.5499 | -0.2176 | 0.0199 | 0.0098 | 0.0319 | 0.0000 | 34.9143 | 0.3293 |
| 1960-2019 | absolute | 100 | -0.0856 | 0.0982 | -0.2462 | 0.0685 | 0.0015 | -0.0011 | 0.0048 | 0.0000 | 456.7333 | 0.0065 |
| 1960-2019 | conditional (Solow) | 100 | -0.6071 | 0.1235 | -0.8116 | -0.3980 | 0.0158 | 0.0086 | 0.0283 | 0.0025 | 43.7795 | 0.3315 |
| 1960-2019 | conditional (+ human capital) | 96 | -0.9942 | 0.2089 | -1.3672 | -0.6724 | 0.0873 | 0.0189 | inf | 0.4717 | 7.9358 | 0.4467 |
| 1990-2019 | absolute | 139 | -0.0985 | 0.0417 | -0.1675 | -0.0325 | 0.0036 | 0.0011 | 0.0063 | 0.0000 | 193.9513 | 0.0303 |
| 1990-2019 | conditional (Solow) | 139 | -0.3190 | 0.0571 | -0.4094 | -0.2177 | 0.0132 | 0.0085 | 0.0182 | 0.0000 | 52.3196 | 0.2298 |
| 1990-2019 | conditional (+ human capital) | 126 | -0.5090 | 0.1022 | -0.7014 | -0.3570 | 0.0245 | 0.0152 | 0.0417 | 0.0000 | 28.2632 | 0.2607 |

### Phillips–Sul log-t test

_H0: convergence; rejected when t < −1.65._

| group | b | t | converge | N |
|---|---|---|---|---|
| all (balanced) | -0.7915 | -12.2249 | False | 100 |
| richer half in 1960 | -1.1097 | -24.7762 | False | 50 |
| poorer half in 1960 | -1.3501 | -16.4796 | False | 50 |
| OECD-1990 members | -0.2832 | -11.4386 | False | 22 |

### Development accounting

_Share of cross-country income variance explained by K and H (α = 1/3)._

| year | N | var_ln_y | var_ln_ykh | var_ln_A | success_var | success_9010 | cov_share_A |
|---|---|---|---|---|---|---|---|
| 1970 | 103 | 1.2971 | 0.3513 | 0.9534 | 0.2708 | 0.3298 | 0.7393 |
| 1980 | 118 | 1.3758 | 0.3080 | 0.8575 | 0.2239 | 0.2149 | 0.7057 |
| 1990 | 134 | 1.2315 | 0.2740 | 0.6358 | 0.2225 | 0.2097 | 0.6517 |
| 2000 | 134 | 1.4398 | 0.2325 | 0.9703 | 0.1615 | 0.1241 | 0.7619 |
| 2010 | 134 | 1.3158 | 0.1737 | 0.8068 | 0.1320 | 0.1369 | 0.7462 |
| 2019 | 134 | 1.3041 | 0.1925 | 0.8427 | 0.1476 | 0.1652 | 0.7549 |

### Dynamic panel (5-year intervals)

_Credible ρ should lie between FE (down-biased) and pooled OLS (up-biased)._

| estimator | rho | se_rho | ln_sk | ln_ngd | N_obs | rho_2step | instruments | N_groups | hansen_p | AR1_p | AR2_p | lambda | lambda_lo | lambda_hi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Pooled OLS (biased up) | 0.9592 | 0.0091 | 0.1141 | -0.0863 | 1362 | nan | nan | nan | nan | nan | nan | 0.0083 | 0.0052 | 0.0115 |
| Within FE (Nickell, biased down) | 0.7624 | 0.0246 | 0.1211 | 0.0960 | 1362 | nan | nan | nan | nan | nan | nan | 0.0543 | 0.0439 | 0.0651 |
| Difference GMM (Arellano-Bond) | 0.5371 | 0.2496 | 0.0204 | 1.0347 | 1223 | 0.4032 | 7.0000 | 139.0000 | 0.6379 | 0.0000 | 0.2057 | 0.1243 | 0.0108 | 0.4135 |
| System GMM (Blundell-Bond) | 1.0442 | 0.0360 | 0.2304 | 0.2004 | 2485 | 1.0271 | 11.0000 | 139.0000 | 0.2717 | 0.0000 | 0.0039 | -0.0086 | -0.0197 | 0.0030 |

### Headline convergence speed

_Preferred dynamic-panel estimate after the Monte Carlo in 09; 90% country-bootstrap interval._

| estimator | lambda | lambda_lo | lambda_hi | half_life_yrs | phi |
|---|---|---|---|---|---|
| Sim. BC-FE, AR(1) shocks | 0.0302 | 0.0136 | 0.0550 | 22.9670 | 0.2442 |

### Bias-corrected dynamic panel

_λ with 90% intervals; mc_bias_* = median simulated bias in λ at a true λ of 2% (09)._

| estimator | rho | rho_lo | rho_hi | se_rho | lambda | lambda_lo | lambda_hi | half_life_yrs | b_ln_sk | b_ln_ngd | ci_type | mc_bias_baseline | mc_bias_endog | mc_bias_meas | mc_bias_serial | mc_bias_transit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Pooled OLS | 0.9592 | 0.9433 | 0.9725 | 0.0090 | 0.0083 | 0.0056 | 0.0117 | 83.2991 | 0.1141 | -0.0863 | country bootstrap, percentile | -0.0134 | -0.0087 | -0.0110 | -0.0158 | -0.0143 |
| Within FE | 0.7591 | 0.7115 | 0.7961 | 0.0249 | 0.0551 | 0.0456 | 0.0681 | 12.5718 | 0.1211 | 0.0990 | country bootstrap, percentile | 0.0557 | 0.0362 | 0.0833 | 0.0269 | 0.0488 |
| FE + analytic HK correction | 0.9386 | 0.8866 | 0.9771 | 0.0263 | 0.0127 | 0.0046 | 0.0241 | 54.6770 | 0.1211 | 0.0990 | country bootstrap, percentile | 0.0153 | -0.0022 | 0.0397 | -0.0106 | 0.0091 |
| Half-panel jackknife | 0.9177 | 0.8529 | 0.9740 | 0.0373 | 0.0172 | 0.0053 | 0.0318 | 40.3484 | 0.1327 | 0.0857 | country bootstrap, percentile | 0.0052 | 0.0055 | 0.0192 | -0.0073 | -0.0008 |
| Simulation bias-corrected FE | 0.9165 | 0.8609 | 0.9851 | 0.0381 | 0.0174 | 0.0030 | 0.0300 | 39.7390 | 0.1214 | 0.1145 | country bootstrap, percentile | 0.0001 | 0.0079 | 0.0315 | -0.0143 | 0.0008 |
| Sim. BC-FE, AR(1) shocks | 0.8599 | 0.7596 | 0.9343 | 0.0515 | 0.0302 | 0.0136 | 0.0550 | 22.9670 | 0.1198 | 0.1124 | country bootstrap, percentile | 0.0028 | 0.0172 | 0.0137 | -0.0012 | -0.0005 |
| Transformed ML | 0.8940 | 0.8431 | 1.0885 | 0.0606 | 0.0224 | -0.0170 | 0.0341 | 30.9206 | 0.1144 | 0.1524 | country bootstrap, percentile | 0.0003 | 0.0027 | 0.0307 | -0.0193 | 0.0005 |
| Difference GMM | 0.5371 | 0.1130 | 0.9611 | 0.2578 | 0.1243 | 0.0079 | 0.4360 | 5.5751 | 0.0204 | 1.0347 | analytic (one-step robust SE) | 0.0035 | 0.0024 | 0.0552 | -0.0269 | 0.0277 |
| System GMM | 1.0451 | 0.9862 | 1.1040 | 0.0358 | -0.0088 | -0.0198 | 0.0028 | inf | 0.2309 | 0.2057 | analytic (one-step robust SE) | 0.0013 | -0.0012 | 0.0620 | -0.0673 | -0.0080 |

### Persistence of growth shocks

_AR(1) coefficient of 5-year growth shocks, estimated jointly with ρ._

| phi | phi_lo | phi_hi | P(phi > 0) |
|---|---|---|---|
| 0.2442 | 0.1314 | 0.3748 | 1.0000 |

### Monte Carlo: bias in λ (pp/yr)

_Median λ̂ − λ over 200 simulated panels shaped like the data; see 09_monte_carlo.py for the cells._

| estimator | baseline λ=1% | baseline λ=2% | baseline λ=4% | serial λ=2% | transit λ=2% | endog λ=2% | meas λ=2% |
|---|---|---|---|---|---|---|---|
| Pooled OLS | -0.5622 | -1.3372 | -3.0889 | -1.5831 | -1.4258 | -0.8662 | -1.1034 |
| Within FE | 5.8123 | 5.5672 | 4.7523 | 2.6868 | 4.8751 | 3.6154 | 8.3299 |
| FE + analytic HK correction | 1.8564 | 1.5308 | 0.5839 | -1.0565 | 0.9127 | -0.2182 | 3.9747 |
| Half-panel jackknife | 0.8283 | 0.5161 | -0.4107 | -0.7295 | -0.0823 | 0.5475 | 1.9235 |
| Simulation bias-corrected FE | 0.0119 | 0.0071 | 0.0306 | -1.4272 | 0.0757 | 0.7875 | 3.1507 |
| Sim. BC-FE, AR(1) shocks | 0.1135 | 0.2815 | 0.0444 | -0.1223 | -0.0493 | 1.7181 | 1.3660 |
| Transformed ML | 0.2861 | 0.0292 | 0.0274 | -1.9282 | 0.0521 | 0.2745 | 3.0682 |
| Difference GMM | 0.6904 | 0.3534 | 0.3255 | -2.6947 | 2.7668 | 0.2369 | 5.5228 |
| System GMM | 0.1659 | 0.1338 | 0.0082 | -6.7348 | -0.7989 | -0.1193 | 6.2046 |

### Distribution dynamics

_Relative-income bins: 1960, 2019 and the ergodic limit of the 10-year Markov chain._

|  | 1960 | 2019 | ergodic |
|---|---|---|---|
| <1/4 | 0.1471 | 0.2838 | 0.3566 |
| 1/4-1/2 | 0.2745 | 0.1216 | 0.1612 |
| 1/2-1 | 0.2549 | 0.2230 | 0.1589 |
| 1-2 | 0.1471 | 0.2095 | 0.1510 |
| >2 | 0.1765 | 0.1622 | 0.1723 |

### BACE: robust growth determinants

_Posterior inclusion probabilities; prior = 0.5._

|  | description | PIP | post_mean_if_incl | post_sd_if_incl | P(sign>0 | incl) |
|---|---|---|---|---|---|
| ln_y0 | initial ln income | 1.0000 | -0.0202 | 0.0036 | 0.0000 |
| life_exp | life expectancy | 0.9990 | 0.0016 | 0.0004 | 1.0000 |
| inflation | ln(1+inflation) | 0.7233 | -0.0811 | 0.0319 | 0.0000 |
| trade | ln trade/GDP | 0.7203 | 0.0094 | 0.0038 | 1.0000 |
| ln_sk | ln investment share | 0.6893 | 0.0150 | 0.0061 | 1.0000 |
| ln_hc0 | initial human capital | 0.5584 | 0.0241 | 0.0108 | 1.0000 |
| gov_cons | gov. consumption/GDP | 0.2082 | 0.0005 | 0.0004 | 0.9995 |
| ln_ngd | ln(n+g+d) | 0.1565 | -0.0139 | 0.0128 | 0.0000 |

## Figures

![02_growth_by_decade](figures/02_growth_by_decade.png)
![02_income_1960_vs_2019](figures/02_income_1960_vs_2019.png)
![03_mrw_restricted](figures/03_mrw_restricted.png)
![04_convergence](figures/04_convergence.png)
![05_accounting](figures/05_accounting.png)
![07_distribution_dynamics](figures/07_distribution_dynamics.png)
![08_bace_pip](figures/08_bace_pip.png)
![09_monte_carlo](figures/09_monte_carlo.png)
![10_lambda_forest](figures/10_lambda_forest.png)
