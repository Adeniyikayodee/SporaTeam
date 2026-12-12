"""Can error in ERA5 make the E3c primary test pass when only the sampler responds to weather?

The simulated outcome follows true weather on days 0 and +1. The model sees weather with independent daily error.
No real outcome is used. Run after the E3c spec was frozen.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[1] / "experiments"))
from e1_weather import MIN_READS
from e3_release_physics import D, DRY, MIN_GROUP, SIGNALS, WET
from e3c_sampler_artefact import SIGN, boot, depth, keep_sites, lag_design, partial

SIMS, NOISE_SD = 150, 3.36


def population():
    s = pd.read_parquet(D / "samples.parquet")
    s = keep_sites(s[(s.reads >= MIN_READS) & (s.hours <= 26)]).sort_values(["site", "date"])
    o = pd.read_parquet(D / "otus.parquet")
    r = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    r = r[r.otu.isin(o.otu[o.genus.isin(DRY) | o["class"].isin(WET)])]
    return keep_sites(s[r.groupby("eventID")["count"].sum().reindex(s.index, fill_value=0) >= MIN_GROUP])


def with_error(p, reliability, rng):
    q = p.assign(rain_night=np.log1p(p.rain_night))
    for c in SIGNALS:
        q[c] += q.groupby("site")[c].transform("std") * np.sqrt(1 / reliability - 1) * rng.standard_normal(len(q))
    return q.assign(rain_night=np.expm1(q.rain_night.clip(lower=-0.9)))


def main():
    s = population()
    p = pd.read_parquet(D / "physics.parquet").sort_values(["site", "date"]).reset_index(drop=True)
    near, _ = lag_design(s, p)
    sampler = ((near[0] + near[1]) / 2 * SIGN).mean(1)
    for reliability in (1, 0.8, 0.6):
        for effect in (0.63, 1.5):
            fits = []
            for k in range(SIMS):
                rng = np.random.default_rng(k)
                seen, lag = lag_design(s, with_error(p, reliability, rng))
                y = effect * sampler + NOISE_SD * rng.standard_normal(len(s))
                fits.append(boot(s, partial(s, depth(s), *seen, lag, y), k))
            beta, rate = np.mean([f["beta"] for f in fits]), np.mean([f["ci"][0] > 0 for f in fits])
            print(f"reliability {reliability} effect {effect} lag beta {beta:.3f} false positive rate {rate:.3f}")


if __name__ == "__main__":
    main()
