"""E3: do wet-discharged and dry-released fungi respond to weather in the directions release physics predicts?

Frozen before running:
  Groups:   after Elbert et al. 2007 (ACP 7:4569). Active wet discharge (AW): classes Agaricomycetes,
            Sordariomycetes, Leotiomycetes, Pezizomycetes. Dry-released conidia (DD): genera in DRY, which
            override class. All other OTUs are left out; the share of reads assigned is reported.
  Data:     E1b population, samples with >= 10 AW + DD reads.
  Target:   r = log((AW reads + 0.5) / (DD reads + 0.5)). Depth largely cancels.
  Index:    mean of five within-site standardised signals, signs fixed by physics:
            + night rain (log1p, days 0 to 2), + night humidity (days 0 to 2), + daily minimum humidity (day 0),
            - maximum gust (day 0), - daytime boundary-layer height maximum (day 0).
  Model:    OLS of r on site intercepts, site annual harmonics, standardised log reads and the index.
  Primary:  index coefficient. Pass: 95% site-bootstrap interval above 0 AND above 95% of 200 index shuffles
            within site x calendar quarter.
Secondary: the five signals jointly; index on log AW share and log DD share separately (expected + and -);
           index on log richness (expected near 0, the cancellation); forward dELPD over the E1b baseline.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import BOOT, MIN_N, MIN_READS, SHUFFLES, TRAIN, compare, design, standardise
from e1b_weather_time_aware import baseline

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
WET = {"Agaricomycetes", "Sordariomycetes", "Leotiomycetes", "Pezizomycetes"}
DRY = {"Cladosporium", "Alternaria", "Epicoccum", "Aspergillus", "Penicillium", "Stemphylium", "Pithomyces",
       "Curvularia", "Bipolaris", "Botrytis", "Ulocladium", "Torula", "Drechslera", "Nigrospora"}
SIGNALS = {"rain_night": (0, 2, 1), "rh_night_mean": (0, 2, 1), "rh_min": (0, 0, 1), "gust_max": (0, 0, -1), "blh_day_max": (0, 0, -1)}
MIN_GROUP = 10


def signals(s, p):
    p = p.assign(rain_night=np.log1p(p.rain_night))
    idx = {k: g.set_index("date") for k, g in p.groupby("site")}
    rows = [{v: idx[r.site].loc[r.date - pd.Timedelta(days=b): r.date - pd.Timedelta(days=a), v].mean()
             for v, (a, b, _) in SIGNALS.items()} for _, r in s.iterrows()]
    return pd.DataFrame(rows, index=s.index)


def ols(X, y):
    return np.linalg.lstsq(X, y, rcond=None)[0]


def site_boot(s, X, y, col, seed=0):
    rows = s.reset_index().groupby("site").indices
    keys, r = list(rows), np.random.default_rng(seed)
    out = []
    for _ in range(BOOT // 5):
        i = np.concatenate([rows[k] for k in r.choice(keys, len(keys))])
        out.append(ols(X[i], y[i])[col])
    return [round(float(x), 4) for x in np.percentile(out, [2.5, 97.5])]


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    grp = np.where(o.genus.isin(DRY), "DD", np.where(o["class"].isin(WET), "AW", ""))
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    reads = reads[reads.eventID.isin(s.index)].assign(g=lambda x: x.otu.map(pd.Series(grp, index=o.index)).fillna(""))
    c = reads.pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0).reindex(s.index, fill_value=0)
    coverage = float(c[["AW", "DD"]].values.sum() / c.values.sum())
    keep = (c.AW + c.DD >= MIN_GROUP).values
    s, c = s[keep], c[keep]
    s = s[s.groupby("site").site.transform("size") >= MIN_N]
    c = c.loc[s.index]
    S = signals(s, pd.read_parquet(D / "physics.parquet"))
    Z = standardise(S, s, np.ones(len(s), bool))
    sign = np.array([v[2] for v in SIGNALS.values()])
    index = (Z * sign).mean(1)
    lr = np.log(s.reads.values)
    B = np.c_[design(s).toarray(), (lr - lr.mean()) / lr.std()]
    X = np.c_[B, index]
    y = np.log((c.AW.values + 0.5) / (c.DD.values + 0.5))
    beta = float(ols(X, y)[-1])
    q = s.date.dt.quarter.astype(str).values
    blocks = pd.Series(s.site.values + q).groupby(s.site.values + q).indices
    def shuffled(seed):
        r, P = np.random.default_rng(seed), np.arange(len(s))
        for i in blocks.values():
            P[i] = r.permutation(i)
        return P
    perms = [shuffled(i) for i in range(SHUFFLES)]
    null = np.array([ols(np.c_[B, index[P]], y)[-1] for P in perms])
    ci = site_boot(s, X, y, -1)
    p = float((1 + (null >= beta).sum()) / (len(null) + 1))
    res = dict(samples=len(s), sites=int(s.site.nunique()), read_share_assigned=round(coverage, 4),
               primary=dict(beta=round(beta, 4), ci=ci, shuffle_p=round(p, 4), pass_=bool(ci[0] > 0 and p <= 0.05)))
    XJ = np.c_[B, Z]
    res["signals_joint"] = {k: dict(beta=round(float(ols(XJ, y)[B.shape[1] + j]), 4), ci=site_boot(s, XJ, y, B.shape[1] + j))
                            for j, k in enumerate(SIGNALS)}
    tot = c.values.sum(1)
    rich = np.log(s.n_otus.values.astype(float))
    for name, v in [("log_AW_share", np.log((c.AW.values + 0.5) / tot)), ("log_DD_share", np.log((c.DD.values + 0.5) / tot)),
                    ("log_richness", rich)]:
        res[name] = dict(beta=round(float(ols(X, v)[-1]), 4), ci=site_boot(s, X, v, -1))
    rank = s.groupby("site").date.rank(method="first") - 1
    tr = (rank < np.floor(s.groupby("site").site.transform("size") * TRAIN)).values
    Zf = standardise(S, s, tr)
    idx_f = (Zf * sign).mean(1)[:, None]
    res["forward_delpd"] = compare(sparse.csr_matrix(baseline(s, y, tr)), idx_f, y, tr, s.site.values, perms[:50])
    (D / "e3_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
