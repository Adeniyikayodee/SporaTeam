"""Hourly Open-Meteo weather per site (IFS, with ERA5 boundary-layer height), reduced to daily release-physics features in local solar time.

Writes data/science/physics.parquet: one row per site and day.
"""
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from build_table import LAG_DAYS, OUT, fetch_site

HOURLY = ["boundary_layer_height", "precipitation", "relative_humidity_2m", "wind_speed_10m", "wind_gusts_10m"]


def daily(h, lon):
    h = h.assign(local=h.date + pd.to_timedelta(lon / 15, unit="h"))
    h["day"], hr = h.local.dt.normalize(), h.local.dt.hour
    h["night"] = (hr < 6) | (hr >= 18)
    g = h.groupby("day")
    out = pd.DataFrame({
        "blh_day_max": g.boundary_layer_height.max(),
        "blh_night_mean": h[h.night].groupby("day").boundary_layer_height.mean(),
        "rain_hours": g.precipitation.apply(lambda x: (x > 0.1).sum()),
        "rain_night": h[h.night].groupby("day").precipitation.sum(),
        "rain_day": h[~h.night].groupby("day").precipitation.sum(),
        "rh_min": g.relative_humidity_2m.min(),
        "rh_night_mean": h[h.night].groupby("day").relative_humidity_2m.mean(),
        "wind_max": g.wind_speed_10m.max(),
        "gust_max": g.wind_gusts_10m.max(),
    })
    return out.rename_axis("date").reset_index()


def main():
    s = pd.read_parquet(OUT / "samples.parquet")
    parts = OUT / "hourly_sites"
    parts.mkdir(exist_ok=True)
    sites = s.groupby("site").agg(lat=("lat", "first"), lon=("lon", "first"), a=("date", "min"), b=("date", "max"))
    for site, r in sites.iterrows():
        f = parts / f"{site}.parquet"
        if not f.exists():
            start = (r.a - pd.Timedelta(days=LAG_DAYS + 1)).strftime("%Y-%m-%d")
            h = fetch_site(site, r.lat, r.lon, start, (r.b + pd.Timedelta(days=1)).strftime("%Y-%m-%d"), "hourly", HOURLY)
            daily(h, r.lon).assign(site=site).to_parquet(f, index=False)
            time.sleep(1.5)
    p = pd.concat(pd.read_parquet(f) for f in sorted(parts.glob("*.parquet")))
    assert p.site.nunique() == len(sites) and not p.duplicated(["site", "date"]).any()
    p.to_parquet(OUT / "physics.parquet", index=False)
    print(len(p), "site days;", "missing:", p.drop(columns=["site", "date"]).isna().mean().round(4).to_dict())


if __name__ == "__main__":
    main()
