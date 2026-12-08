"""E1b: weather vs baseline with time-aware tuning and climate-zone effects.

Why it exists: E1 estimated its noise scale on held-back whole sites, and tuned with non-temporal validation.

Frozen before running:
  Split:    same as E1. Per site, earliest 70% train, latest 30% test. Sites with >=20 samples, >=100 reads.
  Tuning:   within training data only, each site's latest 25% is validation. Grid over ridge penalty and weather
            scale. A weather scale of 0 is allowed, so the model can switch weather off.
  Baseline: site + site-specific annual harmonics + log reads + previous sample's value.
  Primary:  log OTU richness, Gaussian ELPD, weather effects shared globally plus by zone
            (|lat| < 23.5, 23.5 to 50, > 50).
  Pass:     95% site-bootstrap interval of mean paired dELPD above 0 AND real weather beats at least 95% of
            200 shuffles within site x calendar quarter.
Secondary: rarefied richness (1,000 reads), and global-only weather effects.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import Ridge

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_N, MIN_READS, SHUFFLES, TRAIN, boot, design, lpd, rarefied, standardise, weather_features

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
ALPHAS = [0.1, 0.3, 1, 3, 10, 30, 100]
SCALES = [0, 0.03, 0.1, 0.3, 1]


def baseline(s, y, tr):
    v = pd.Series(y, index=s.index)
    prev = v.groupby(s.site.values).shift(1)
    prev = prev.fillna(s.site.map(v[tr].groupby(s.site[tr]).mean())).fillna(v[tr].mean()).values
    lr = np.log(s.reads.values)
    return np.c_[design(s).toarray(), (lr - lr[tr].mean()) / lr[tr].std(), (prev - prev[tr].mean()) / prev[tr].std()]


def inner_masks(s, tr):
    t = s[tr]
    rank = t.groupby("site").date.rank(method="first") - 1
    fit = np.zeros(len(s), bool)
    fit[np.flatnonzero(tr)] = (rank < np.floor(t.groupby("site").site.transform("size") * 0.75)).values
    return fit, tr & ~fit


def tuned(B, Z, y, tr, fit, val, scales):
    best = (np.inf, None, None)
    for scale in scales:
        X = B if scale == 0 else np.c_[B, scale * Z]
        for alpha in ALPHAS:
            m = Ridge(alpha).fit(X[fit], y[fit])
            mse = float(((y[val] - m.predict(X[val])) ** 2).mean())
            if mse < best[0]:
                best = (mse, alpha, scale)
    mse, alpha, scale = best
    X = B if scale == 0 else np.c_[B, scale * Z]
    return Ridge(alpha).fit(X[tr], y[tr]).predict(X[~tr]), np.sqrt(mse), alpha, scale


def zone_terms(Z, lat):
    a = np.abs(lat)
    zones = np.c_[a < 23.5, (a >= 23.5) & (a <= 50), a > 50].astype(float)
    return np.c_[Z, *[Z * zones[:, k:k + 1] for k in range(3)]]


def evaluate(s, W, y, tr):
    B = baseline(s, y, tr)
    Z0 = standardise(W, s, tr)
    Zz = zone_terms(Z0, s.lat.values)
    fit, val = inner_masks(s, tr)
    pb, sb, ab, _ = tuned(B, Z0, y, tr, fit, val, [0])
    yt, groups = y[~tr], s.site.values[~tr]
    base_lpd = lpd(yt, pb, sb)
    blocks = list(pd.Series(np.arange(len(s))).groupby(s.site.values + s.date.dt.quarter.astype(str).values).indices.values())

    def perm(seed):
        r, P = np.random.default_rng(seed), np.arange(len(s))
        for i in blocks:
            P[i] = r.permutation(i)
        return P

    def null(seed):
        P = perm(seed)
        Zn = zone_terms(Z0[P], s.lat.values)
        pn, sn, *_ = tuned(B, Zn, y, tr, fit, val, SCALES)
        return float((lpd(yt, pn, sn) - base_lpd).mean())

    out = {}
    for name, Z in (("zone_weather", Zz), ("global_weather", Z0)):
        p, sg, alpha, scale = tuned(B, Z, y, tr, fit, val, SCALES)
        d = lpd(yt, p, sg) - base_lpd
        out[name] = dict(delpd=round(float(d.mean()), 4), ci=boot(d, groups), chosen_alpha=alpha, chosen_weather_scale=scale,
                         mse_change_pct=round(float(100 * (((yt - p) ** 2).sum() / ((yt - pb) ** 2).sum() - 1)), 2))
    d = out["zone_weather"]["delpd"]
    nul = np.array(Parallel(n_jobs=7)(delayed(null)(i) for i in range(SHUFFLES)))
    out["zone_weather"].update(shuffle_p=round(float((1 + (nul >= d).sum()) / (len(nul) + 1)), 4), shuffle_95=round(float(np.percentile(nul, 95)), 4))
    out.update(n_test=int((~tr).sum()), baseline_alpha=ab)
    return out


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "count"])
    s["rare"] = reads[reads.eventID.isin(s.index)].groupby("eventID")["count"].apply(rarefied)
    W = weather_features(s, pd.read_parquet(D / "weather.parquet"))
    rank = s.groupby("site").date.rank(method="first") - 1
    tr = (rank < np.floor(s.groupby("site").site.transform("size") * TRAIN)).values
    res = dict(samples=len(s), sites=int(s.site.nunique()), train=int(tr.sum()), test=int((~tr).sum()))
    res["primary_log_richness"] = evaluate(s, W, np.log(s.n_otus.values.astype(float)), tr)
    z = res["primary_log_richness"]["zone_weather"]
    res["pass"] = bool(z["ci"][0] > 0 and z["shuffle_p"] <= 0.05)
    m = s.rare.notna().values
    res["rarefied_richness"] = evaluate(s[m], W[m], np.log(s.rare.values[m]), tr[m])
    (D / "e1b_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
