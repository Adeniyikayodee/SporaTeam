"""E0: one tidy sample table from GSSP air DNA, plus daily Open-Meteo weather for each site.

Usage: SPORA_ROOT=<folder containing data/gssp/occurrence.txt> python science/data/build_table.py
Writes data/science/{samples,reads,weather}.parquet under SPORA_ROOT.
"""
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "data/science"
API = "https://archive-api.open-meteo.com/v1/archive"
DAILY = ["precipitation_sum", "temperature_2m_mean", "relative_humidity_2m_mean", "vapour_pressure_deficit_max",
         "wind_speed_10m_mean", "wind_direction_10m_dominant", "shortwave_radiation_sum", "soil_moisture_0_to_7cm_mean"]
LAG_DAYS = 14
MODEL = {"models": os.environ["WEATHER_MODEL"]} if "WEATHER_MODEL" in os.environ else {}  # default blends IFS and ERA5


def build_tables():
    o = pd.read_csv(ROOT / "data/gssp/occurrence.txt", sep="\t", low_memory=False)
    o = o[o.kingdom == "Fungi"].copy()
    o["otu"] = o.id.str.split(":").str[1]
    o["date"] = pd.to_datetime(o.eventDate)
    samples = o.groupby("eventID").agg(site=("locationID", "first"), date=("date", "first"), continent=("continent", "first"),
                                       lat=("decimalLatitude", "first"), lon=("decimalLongitude", "first"),
                                       hours=("samplingEffort", "first"), reads=("organismQuantity", "sum"),
                                       n_otus=("otu", "nunique"))
    reads = o[["eventID", "otu", "organismQuantity", "scientificName", "taxonRank"]].rename(columns={"organismQuantity": "count"})
    assert samples.index.is_unique and reads.duplicated(["eventID", "otu"]).sum() == 0, "duplicate sample or OTU rows"
    assert (samples.reads > 0).all() and samples.date.notna().all()
    return samples, reads


def fetch_site(site, lat, lon, start, end, kind="daily", fields=DAILY):
    q = urllib.parse.urlencode({"latitude": lat, "longitude": lon, "start_date": start, "end_date": end,
                                kind: ",".join(fields), "timezone": "UTC", **MODEL})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(f"{API}?{q}", headers={"User-Agent": "python-urllib"}), timeout=90) as r:
                d = json.load(r)[kind]
            return pd.DataFrame(d).rename(columns={"time": "date"}).assign(site=site, date=lambda x: pd.to_datetime(x.date))
        except urllib.error.HTTPError as e:
            if e.code != 429 and e.code < 500:
                raise RuntimeError(f"{site}: HTTP {e.code} {e.read()[:200]!r}")
            time.sleep(20 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError):
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"{site}: weather download failed")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    samples, reads = build_tables()
    samples.to_parquet(OUT / "samples.parquet")
    reads.to_parquet(OUT / "reads.parquet", index=False)
    parts = OUT / "weather_sites"
    parts.mkdir(exist_ok=True)
    sites = samples.groupby("site").agg(lat=("lat", "first"), lon=("lon", "first"), a=("date", "min"), b=("date", "max"))
    for site, s in sites.iterrows():
        f = parts / f"{site}.parquet"
        if not f.exists():
            start = (s.a - pd.Timedelta(days=LAG_DAYS)).strftime("%Y-%m-%d")
            fetch_site(site, s.lat, s.lon, start, s.b.strftime("%Y-%m-%d")).to_parquet(f, index=False)
            time.sleep(1.5)
    w = pd.concat(pd.read_parquet(p) for p in sorted(parts.glob("*.parquet")))
    assert w.site.nunique() == samples.site.nunique() and not w.duplicated(["site", "date"]).any()
    w.to_parquet(OUT / "weather.parquet", index=False)
    joined = samples.reset_index().merge(w, on=["site", "date"], how="left")
    print(json.dumps({"samples": len(samples), "sites": int(samples.site.nunique()), "read_rows": len(reads),
                      "otus": int(reads.otu.nunique()), "weather_days": len(w),
                      "samples_with_weather": float(joined.precipitation_sum.notna().mean()),
                      "missing_by_var": {c: round(float(w[c].isna().mean()), 4) for c in DAILY}}, indent=1))


if __name__ == "__main__":
    main()
