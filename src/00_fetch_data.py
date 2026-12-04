"""Download open data (PWT, World Bank WDI) into data/raw/ and write data/manifest.json.

PWT 10.0 (Feenstra, Inklaar & Timmer 2015, updated) from the Groningen Growth and Development Centre.
World Bank indicators via the public v2 REST API (no key). Cached: re-run with --force to refetch.
"""
from __future__ import annotations

import hashlib
import json
import sys
from datetime import date

import pandas as pd
import requests

from utils import MANIFEST, RAW, header

PWT_URL = "https://www.rug.nl/ggdc/docs/pwt100.xlsx"

# World Bank indicators -> short names used in the panel
WDI = {
    "NY.GDP.PCAP.PP.KD": "wdi_gdppc_ppp",       # GDP per capita, PPP (constant 2021 intl $)
    "NE.GDI.FTOT.ZS": "wdi_gfcf_gdp",           # Gross fixed capital formation (% GDP)
    "SP.POP.GROW": "wdi_popgrowth",             # Population growth (annual %)
    "SE.SEC.ENRR": "wdi_sec_enrol",             # Secondary school gross enrolment (%)
    "NE.TRD.GNFS.ZS": "wdi_trade_gdp",          # Trade (% GDP)
    "FP.CPI.TOTL.ZG": "wdi_inflation",          # Inflation, CPI (annual %)
    "SP.DYN.LE00.IN": "wdi_life_exp",           # Life expectancy at birth
    "NE.CON.GOVT.ZS": "wdi_gov_cons",           # Government consumption (% GDP)
}
WDI_RANGE = (1960, 2024)


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_pwt(force: bool) -> dict:
    path = RAW / "pwt100.xlsx"
    if force or not path.exists():
        print(f"downloading {PWT_URL}")
        r = requests.get(PWT_URL, timeout=120)
        r.raise_for_status()
        if not r.content[:2] == b"PK":
            raise RuntimeError(f"{PWT_URL} did not return an xlsx file - URL may have moved (check rug.nl/ggdc/productivity/pwt).")
        path.write_bytes(r.content)
    return {"file": path.name, "url": PWT_URL, "sha256": sha256(path), "bytes": path.stat().st_size}


def fetch_wdi_indicator(code: str) -> pd.DataFrame:
    url = f"https://api.worldbank.org/v2/country/all/indicator/{code}"
    rows, page = [], 1
    while True:
        r = requests.get(url, params={"format": "json", "per_page": 20000, "page": page,
                                      "date": f"{WDI_RANGE[0]}:{WDI_RANGE[1]}"}, timeout=120)
        r.raise_for_status()
        meta, data = r.json()[0], r.json()[1] if len(r.json()) > 1 else None
        if not data:
            raise RuntimeError(f"World Bank returned no data for {code}: {r.json()[0]}")
        rows += [(d["countryiso3code"], int(d["date"]), d["value"]) for d in data if d["countryiso3code"]]
        if page >= meta["pages"]:
            break
        page += 1
    return pd.DataFrame(rows, columns=["countrycode", "year", WDI[code]])


def fetch_wdi(force: bool) -> dict:
    path = RAW / "wdi_indicators.csv"
    if force or not path.exists():
        out = None
        for code in WDI:
            print(f"downloading WDI {code}")
            df = fetch_wdi_indicator(code)
            out = df if out is None else out.merge(df, on=["countrycode", "year"], how="outer")
        out.to_csv(path, index=False)
    return {"file": path.name, "url": "https://api.worldbank.org/v2", "indicators": WDI,
            "sha256": sha256(path), "bytes": path.stat().st_size}


def main() -> None:
    header("00  Fetch open data")
    force = "--force" in sys.argv
    manifest = {"retrieved": date.today().isoformat(),
                "sources": {"pwt": fetch_pwt(force), "wdi": fetch_wdi(force)}}
    MANIFEST.write_text(json.dumps(manifest, indent=2))
    print(f"\nmanifest -> {MANIFEST}")


if __name__ == "__main__":
    main()
