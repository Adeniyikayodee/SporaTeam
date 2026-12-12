"""E3d: how large is the E3 association in physical units?

Exploratory, written after E3 and E3c. No pass mark.
  Data:    E3 population, target and base model (site, season, depth).
  R2:      share of the base model's residual variance explained by the index, and by the five signals jointly.
  Effects: each signal alone, in E3's windows, as the fold change in the AW:DD ratio per physical step.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_READS
from e3_release_physics import D, DRY, MIN_GROUP, SIGNALS, WET, signals
from e3c_sampler_artefact import SIGN, boot, depth, keep_sites, partial, z

STEPS = {"rain_night": (np.log(6), "night rain, 0 to 5 mm"), "rh_night_mean": (10, "night humidity, +10 points"),
         "rh_min": (10, "minimum humidity, +10 points"), "gust_max": (18, "maximum gust, +5 m/s"),
         "blh_day_max": (500, "boundary layer, +500 m")}


def r2(s, base, X, y, draws=1000):
    M = partial(s, *base, X, y)
    k, G = len(base), np.stack([M[i].T @ M[i] for i in s.reset_index().groupby("site").indices.values()])
    w = np.random.default_rng(0).multinomial(len(G), np.full(len(G), 1 / len(G)), draws)

    def share(g):
        rss = lambda j: g[-1, -1] - g[:j, -1] @ np.linalg.solve(g[:j, :j], g[:j, -1])
        return 1 - rss(len(g) - 1) / rss(k)
    b = [share(np.tensordot(v, G, 1)) for v in w]
    return dict(est=round(float(share(G.sum(0))), 4), ci=[round(float(x), 4) for x in np.percentile(b, [2.5, 97.5])])


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = keep_sites(s[s.reads >= MIN_READS]).sort_values(["site", "date"])
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    g = pd.Series(np.where(o.genus.isin(DRY), "DD", np.where(o["class"].isin(WET), "AW", "")), index=o.index)
    r = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    c = r.assign(g=r.otu.map(g)).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0)
    c = c.reindex(s.index, fill_value=0)
    s = keep_sites(s[c.AW + c.DD >= MIN_GROUP])
    y = np.log((c.AW[s.index].values + 0.5) / (c.DD[s.index].values + 0.5))
    S = signals(s, pd.read_parquet(D / "physics.parquet"))
    Z = z(S, s)
    index, ds = (Z * SIGN).mean(1), depth(s)
    fit = boot(s, partial(s, ds, index, y))
    sd = float(pd.Series(index).groupby(s.site.values).std().mean())
    res = dict(index=fit, index_sd=round(sd, 3), fold_per_sd=[round(float(np.exp(v * sd)), 3) for v in (fit["beta"], *fit["ci"])],
               r2_index=r2(s, [ds], index, y), r2_signals=r2(s, [ds], Z, y), signals={})
    for k, (step, label) in STEPS.items():
        f = boot(s, partial(s, ds, S[k].fillna(S[k].groupby(s.site).transform("mean")).values / step, y))
        res["signals"][k] = dict(step=label, fold=[round(float(np.exp(v)), 4) for v in (f["beta"], *f["ci"])])
    (D / "e3d_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


if __name__ == "__main__":
    main()
