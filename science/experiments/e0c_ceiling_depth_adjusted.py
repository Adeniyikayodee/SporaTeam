"""E0c: predictability ceiling after removing sequencing depth from both the ceiling and the model.

Why it exists: in E0b the baseline used depth but the ceiling did not, so the two were not comparable.

Frozen before running:
  Data:     same samples and forward split as E0b.
  Target:   log rarefied richness minus a quadratic log-read effect. The effect is the pooled within-site fit
            on training samples only.
  Achieved: forward R2 of site + season + previous sample, with no depth input.
  Decision: headroom = near-time ceiling - achieved, 95% site-bootstrap interval.
            Lower bound >= 0.10: room for better models. Upper bound < 0.05: already at the ceiling.
            Otherwise: inconclusive.
Secondary: the same headroom using the better-sampled 4 to 10 day ceiling.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e0b_ceiling import BOOT, per_site, stats
from e1_weather import MIN_N, MIN_READS, TRAIN, rarefied
from e1b_weather_time_aware import baseline, inner_masks, tuned

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"


def depth_adjust(s, y, tr):
    x = np.log(s.reads.values)
    x = (x - x[tr].mean()) / x[tr].std()
    X = np.c_[x, x ** 2]
    t = s[tr]
    demean = lambda v: v - pd.DataFrame(v, index=t.index).groupby(t.site.values).transform("mean").values
    beta = np.linalg.lstsq(demean(X[tr]), demean(y[tr][:, None]).ravel(), rcond=None)[0]
    return y - (X - X[tr].mean(0)) @ beta, beta


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "count"])
    s["rare"] = reads[reads.eventID.isin(s.index)].groupby("eventID")["count"].apply(rarefied)
    rank = s.groupby("site").date.rank(method="first") - 1
    train_all = (rank < np.floor(s.groupby("site").site.transform("size") * TRAIN)).values
    keep = s.rare.notna().values
    s, tr = s[keep], train_all[keep]
    y, beta = depth_adjust(s, np.log(s.rare.values), tr)
    B = np.delete(baseline(s, y, tr), -2, axis=1)
    fit, val = inner_masks(s, tr)
    p, *_ = tuned(B, B, y, tr, fit, val, [0])
    err = np.zeros(len(s))
    err[~tr] = (y[~tr] - p) ** 2
    q = per_site(s, y, err, ~tr)
    point = stats(q)
    point["week_headroom"] = point["week_scale"] - point["achieved"]
    rng = np.random.default_rng(0)
    rows = []
    for _ in range(BOOT):
        r = stats(q.iloc[rng.integers(0, len(q), len(q))])
        r["week_headroom"] = r["week_scale"] - r["achieved"]
        rows.append(r)
    draws = pd.DataFrame(rows)
    ci = {k: [round(float(x), 3) for x in np.nanpercentile(draws[k], [2.5, 97.5])] for k in draws}
    low, high = ci["headroom"]
    verdict = "room_for_better_models" if low >= 0.10 else "at_ceiling" if high < 0.05 else "inconclusive"
    res = dict(samples=len(s), sites=int(s.site.nunique()), test_samples=int((~tr).sum()), near_pairs=int(q.near_n.sum()),
               week_pairs=int(q.week_n.sum()), depth_beta=[round(float(v), 4) for v in beta],
               estimates={k: round(float(v), 3) for k, v in point.items()}, ci=ci, verdict=verdict)
    (D / "e0c_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
