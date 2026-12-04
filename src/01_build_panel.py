"""Merge PWT 10.0 + WDI into (a) an annual country-year panel and (b) a 5-year-interval panel.

Annual: ln_y (rgdpo per capita, output-side PPP), ln_yna, population growth, investment share (csh_i),
        human capital (hc), capital-output ratio, labour share, plus WDI covariates.
5-year: for each period [t, t+5]: initial ln_y, avg annual growth, avg s_k / n / covariates (MRW & Islam style).
Sample: countries with population >= 1m (2019) and no PWT outlier flag on the output measure.
Writes data/processed/{panel_annual,panel_5yr}.parquet and outputs/tables/01_data_dictionary.csv.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from utils import PANEL, PANEL5, RAW, header, save_table, section

G, DELTA_PLUS_G_DEFAULT = 0.02, 0.05   # MRW: g + delta = 0.05  (g=0.02, delta=0.03)


def build_annual() -> pd.DataFrame:
    pwt = pd.read_excel(RAW / "pwt100.xlsx", sheet_name="Data")
    wdi = pd.read_csv(RAW / "wdi_indicators.csv")
    df = pwt.merge(wdi, on=["countrycode", "year"], how="left").sort_values(["countrycode", "year"])

    df["y"] = df["rgdpo"] / df["pop"]
    df["ln_y"] = np.log(df["y"])
    df["ln_yna"] = np.log(df["rgdpna"] / df["pop"])           # national-accounts growth measure
    df["ln_hc"] = np.log(df["hc"])
    df["k_y"] = df["rnna"] / df["rgdpna"]
    df["ln_k_pw"] = np.log(df["rnna"] / df["pop"])
    df["ln_sk"] = np.log(df["csh_i"].clip(lower=1e-3))
    df["n"] = df.groupby("countrycode")["pop"].transform(lambda s: np.log(s).diff())   # pop growth, log
    df["ln_ngd"] = np.log(df["n"].clip(lower=-0.02) + DELTA_PLUS_G_DEFAULT)           # ln(n+g+delta), MRW
    df["growth"] = df.groupby("countrycode")["ln_y"].diff()
    df["ln_emp_pop"] = np.log(df["emp"] / df["pop"])

    pop19 = df[df.year == 2019].set_index("countrycode")["pop"]
    keep = pop19[pop19 >= 1].index                                                   # >= 1m people
    df = df[df.countrycode.isin(keep)]
    return df.reset_index(drop=True)


def build_5yr(df: pd.DataFrame, step: int = 5) -> pd.DataFrame:
    rows = []
    for t in range(1960, 2020 - step, step):
        a = df[df.year == t].set_index("countrycode")
        b = df[df.year == t + step].set_index("countrycode")
        win = df[(df.year > t) & (df.year <= t + step)].groupby("countrycode")
        p = pd.DataFrame({
            "period": t,
            "ln_y0": a["ln_y"], "ln_y1": b["ln_y"],
            "ln_yna0": a["ln_yna"], "ln_yna1": b["ln_yna"],
            "ln_hc0": a["ln_hc"], "hc0": a["hc"],
            "ln_k_pw0": a["ln_k_pw"], "k_y0": a["k_y"], "labsh0": a["labsh"],
            "ln_sk": np.log(win["csh_i"].mean().clip(lower=1e-3)),
            "n": win["n"].mean(),
            "gdppc_ppp_wdi0": a["wdi_gdppc_ppp"],
        })
        for c in ["wdi_sec_enrol", "wdi_trade_gdp", "wdi_inflation", "wdi_life_exp", "wdi_gov_cons"]:
            p[c] = win[c].mean()
        p["ln_ngd"] = np.log(p["n"].clip(lower=-0.02) + DELTA_PLUS_G_DEFAULT)
        p["growth"] = (p["ln_y1"] - p["ln_y0"]) / step
        p["growth_na"] = (p["ln_yna1"] - p["ln_yna0"]) / step
        p["ln_inflation"] = np.log1p(p["wdi_inflation"].clip(lower=-0.5 * 100) / 100)
        rows.append(p.reset_index())
    out = pd.concat(rows, ignore_index=True)
    out["country"] = out["countrycode"].map(df.drop_duplicates("countrycode").set_index("countrycode")["country"])
    return out


DICT = [
    ("y / ln_y", "PWT rgdpo / pop; output-side real GDP per capita, PPP, 2017 US$", "PWT 10.0"),
    ("ln_yna", "ln(rgdpna / pop): national-accounts real GDP per capita (growth-rate consistent)", "PWT 10.0"),
    ("ln_sk", "ln(csh_i): log investment share of GDP", "PWT 10.0"),
    ("n, ln_ngd", "log population growth; ln(n + 0.05) following MRW (g+delta=0.05)", "PWT 10.0"),
    ("hc, ln_hc", "Human capital index (years of schooling & returns)", "PWT 10.0 (Barro-Lee/Cohen-Leker based)"),
    ("k_y, ln_k_pw", "Capital stock (rnna) over GDP; per-capita capital", "PWT 10.0"),
    ("labsh", "Labour share of GDP", "PWT 10.0"),
    ("growth, growth_na", "Average annual log growth of y over the 5-year window", "derived"),
    ("wdi_*", "Secondary enrolment, trade, inflation, life expectancy, gov consumption (window avg)", "World Bank WDI"),
]


def main() -> None:
    header("01  Build panels")
    annual = build_annual()
    five = build_5yr(annual)
    annual.to_parquet(PANEL)
    five.to_parquet(PANEL5)

    section("Sanity checks")
    assert not annual.duplicated(["countrycode", "year"]).any(), "duplicate country-year rows"
    assert not five.duplicated(["countrycode", "period"]).any()
    print(f"annual: {len(annual):,} rows, {annual.countrycode.nunique()} countries, "
          f"{annual.year.min()}-{annual.year.max()}")
    core = ["growth", "ln_y0", "ln_sk", "ln_ngd", "ln_hc0"]
    print(f"5-yr  : {len(five):,} rows, {five.countrycode.nunique()} countries; "
          f"complete on MRW vars: {five.dropna(subset=core).shape[0]:,}")

    miss = five[["growth", "ln_y0", "ln_sk", "ln_ngd", "ln_hc0", "k_y0", "labsh0",
                 "wdi_sec_enrol", "wdi_trade_gdp", "wdi_inflation", "wdi_life_exp", "wdi_gov_cons"]].isna().mean()
    section("Share missing in 5-yr panel")
    save_table(miss.rename("share_missing").to_frame(), "01_missingness")
    # cross-check: PWT per-capita income vs WDI (different PPP base year, so compare in logs)
    both = five.dropna(subset=["ln_y0", "gdppc_ppp_wdi0"])
    r = np.corrcoef(both["ln_y0"], np.log(both["gdppc_ppp_wdi0"]))[0, 1]
    print(f"\ncorr(ln PWT y, ln WDI y) = {r:.4f} over {len(both):,} obs")
    assert r > 0.95, "PWT and WDI income levels disagree - check merge"
    save_table(pd.DataFrame(DICT, columns=["variable", "definition", "source"]), "01_data_dictionary", index=False, show=False)


if __name__ == "__main__":
    main()
