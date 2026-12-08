"""E0b: how much of the airborne fungal signal is predictable at all?

Frozen before running:
  Data:     samples with >=1,000 reads at sites that have >=20 samples of >=100 reads (the E1b population).
  Target:   log rarefied OTU richness at 1,000 reads.
  Variance: random-effects ANOVA gives total = between-site + within-site.
  Ceilings: site = between-site share. site+season = 1 - residual variance after site harmonics / total.
            near-time = 1 - semivariance of same-site pairs 0 to 3 days apart / total.
            week-scale = the same using pairs 4 to 10 days apart.
            No lab replicates exist, so near-time pairs include real change. The near-time ceiling is therefore
            a conservative estimate for any process that changes faster than about 3 days.
  Achieved: forward R2 of the E1b baseline (site + season + depth + previous sample), on the same total variance.
  Decision: headroom = near-time ceiling - achieved, 95% site-bootstrap interval.
            Lower bound >= 0.10: room for better models. Upper bound < 0.05: already at the ceiling.
            Otherwise: inconclusive.
Secondary: read-resampling noise, and Bray-Curtis similarity from same-sample to different-site pairs.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_N, MIN_READS, TRAIN, rarefied
from e1b_weather_time_aware import baseline, inner_masks, tuned

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
BOOT, DRAW, MAX_PAIRS = 5000, 1000, 5000


def per_site(s, y, test_error, test_mask):
    rows = []
    for site in sorted(s.site.unique()):
        i = np.flatnonzero(s.site.values == site)
        v = y[i]
        doy = s.date.dt.day_of_year.values[i]
        X = np.c_[np.sin(2 * np.pi * doy / 365.25), np.cos(2 * np.pi * doy / 365.25), np.ones(len(i))]
        fit = X @ np.linalg.lstsq(X, v, rcond=None)[0]
        t = s.date.values[i].astype("datetime64[D]").astype(int)
        a, b = np.triu_indices(len(i), 1)
        gap, semi = np.abs(t[a] - t[b]), (v[a] - v[b]) ** 2 / 2
        near, week = gap <= 3, (gap >= 4) & (gap <= 10)
        tm = test_mask[i]
        rows.append(dict(site=site, n=len(i), mean=v.mean(), ssw=((v - v.mean()) ** 2).sum(), sse=((v - fit) ** 2).sum(),
                         near_sum=semi[near].sum(), near_n=near.sum(), week_sum=semi[week].sum(), week_n=week.sum(),
                         test_sse=test_error[i][tm].sum(), test_n=tm.sum()))
    return pd.DataFrame(rows).set_index("site")


def stats(q):
    n = q.n.values
    N, S = n.sum(), len(n)
    grand = (n * q["mean"].values).sum() / N
    msb = (n * (q["mean"].values - grand) ** 2).sum() / (S - 1)
    msw = q.ssw.sum() / (N - S)
    n0 = (N - (n ** 2).sum() / N) / (S - 1)
    vb = max((msb - msw) / n0, 0)
    total = vb + msw
    near = 1 - (q.near_sum.sum() / max(q.near_n.sum(), 1)) / total if q.near_n.sum() else np.nan
    week = 1 - (q.week_sum.sum() / max(q.week_n.sum(), 1)) / total if q.week_n.sum() else np.nan
    achieved = 1 - (q.test_sse.sum() / q.test_n.sum()) / total
    return dict(site=vb / total, site_season=1 - (q.sse.sum() / (N - 3 * S)) / total, near_time=near, week_scale=week, achieved=achieved, headroom=near - achieved)


def composition(s, reads):
    rng = np.random.default_rng(0)
    eligible = s[s.reads >= 2 * DRAW]
    grouped = {k: g for k, g in reads[reads.eventID.isin(eligible.index)].groupby("eventID")}
    first, split = {}, []
    sim = lambda a, b: sum(min(v, b.get(k, 0)) for k, v in a.items()) / DRAW
    for e in eligible.index:
        g = grouped[e]
        x = rng.multivariate_hypergeometric(g["count"].values.astype(np.int64), 2 * DRAW)
        h = rng.multivariate_hypergeometric(x, DRAW)
        otu = g.otu.values
        a = {otu[i]: int(h[i]) for i in np.flatnonzero(h)}
        rest = x - h
        b = {otu[i]: int(rest[i]) for i in np.flatnonzero(rest)}
        first[e] = a
        split.append((eligible.at[e, "site"], sim(a, b)))
    ids, sites, days = eligible.index.values, eligible.site.values, eligible.date.values.astype("datetime64[D]").astype(int)
    pairs = {"same_sample_resampled": split, "same_site_0_3d": [], "same_site_4_10d": [], "same_site_31_180d": [], "different_site": []}
    a, b = np.triu_indices(len(ids), 1)
    same, gap = sites[a] == sites[b], np.abs(days[a] - days[b])
    for key, mask in (("same_site_0_3d", same & (gap <= 3)), ("same_site_4_10d", same & (gap >= 4) & (gap <= 10)),
                      ("same_site_31_180d", same & (gap >= 31) & (gap <= 180)), ("different_site", ~same)):
        w = np.flatnonzero(mask)
        if len(w) > MAX_PAIRS:
            w = rng.choice(w, MAX_PAIRS, replace=False)
        pairs[key] = [(sites[a[j]], sim(first[ids[a[j]]], first[ids[b[j]]])) for j in w]
    out = {}
    for key, values in pairs.items():
        t = pd.DataFrame(values, columns=["site", "v"]).groupby("site").v.agg(["sum", "size"]).values
        draws = [(lambda q: q[:, 0].sum() / q[:, 1].sum())(t[rng.integers(0, len(t), len(t))]) for _ in range(BOOT)]
        out[key] = dict(pairs=len(values), sites=len(t), mean_similarity=round(float(t[:, 0].sum() / t[:, 1].sum()), 3),
                        ci=[round(float(x), 3) for x in np.percentile(draws, [2.5, 97.5])])
    return out


def read_noise(s, reads, total):
    rng = np.random.default_rng(0)
    d = []
    for e, g in reads[reads.eventID.isin(s.index[s.reads >= 2 * DRAW])].groupby("eventID"):
        x = rng.multivariate_hypergeometric(g["count"].values.astype(np.int64), 2 * DRAW)
        h = rng.multivariate_hypergeometric(x, DRAW)
        d.append(np.log((h > 0).sum()) - np.log(((x - h) > 0).sum()))
    noise = float(np.mean(np.square(d)) / 2)
    return dict(samples=len(d), read_noise_variance=round(noise, 4), share_of_total_variance=round(noise / total, 4))


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    reads = reads[reads.eventID.isin(s.index)]
    s["rare"] = reads.groupby("eventID")["count"].apply(rarefied)
    rank = s.groupby("site").date.rank(method="first") - 1
    train_all = (rank < np.floor(s.groupby("site").site.transform("size") * TRAIN)).values
    keep = s.rare.notna().values
    s, tr = s[keep], train_all[keep]
    y = np.log(s.rare.values)
    B = baseline(s, y, tr)
    fit, val = inner_masks(s, tr)
    p, *_ = tuned(B, B, y, tr, fit, val, [0])
    err = np.zeros(len(s))
    err[~tr] = (y[~tr] - p) ** 2
    q = per_site(s, y, err, ~tr)
    point = stats(q)
    rng = np.random.default_rng(0)
    draws = pd.DataFrame([stats(q.iloc[rng.integers(0, len(q), len(q))]) for _ in range(BOOT)])
    ci = {k: [round(float(x), 3) for x in np.nanpercentile(draws[k], [2.5, 97.5])] for k in draws}
    low, high = ci["headroom"]
    verdict = "room_for_better_models" if low >= 0.10 else "at_ceiling" if high < 0.05 else "inconclusive"
    n = q.n.values
    N, S = n.sum(), len(n)
    grand = (n * q["mean"].values).sum() / N
    msw = q.ssw.sum() / (N - S)
    vb = max(((n * (q["mean"].values - grand) ** 2).sum() / (S - 1) - msw) / ((N - (n ** 2).sum() / N) / (S - 1)), 0)
    res = dict(samples=len(s), sites=S, test_samples=int((~tr).sum()), near_pairs=int(q.near_n.sum()), near_pair_sites=int((q.near_n > 0).sum()), week_pairs=int(q.week_n.sum()),
               estimates={k: round(float(v), 3) for k, v in point.items()}, ci=ci, verdict=verdict,
               read_noise=read_noise(s, reads, vb + msw), composition=composition(s, reads))
    (D / "e0b_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
