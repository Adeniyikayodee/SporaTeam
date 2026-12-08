"""E1: does weather predict future airborne fungal samples beyond site, season and sequencing depth?

Frozen before running:
  Split:    per site, earliest 70% of samples train, latest 30% test. Sites with >=20 samples, >=100 reads.
  Baseline: site + site-specific annual harmonics + log reads + previous sample's value.
  Primary:  Gaussian held-out log predictive density (ELPD) of log OTU richness; ridge with weather anomalies.
  Pass:     95% site-bootstrap interval of mean paired dELPD is above 0 AND the real weather beats
            at least 95% of weather shuffles within site x calendar quarter.
Secondary: rarefied richness (1,000 reads) and presence of the 100 most prevalent OTUs.
"""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import sparse
from scipy.special import gammaln
from sklearn.linear_model import LogisticRegression, Ridge, RidgeCV

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
VARS = ["precipitation_sum", "temperature_2m_mean", "relative_humidity_2m_mean", "vapour_pressure_deficit_max",
        "wind_speed_10m_mean", "shortwave_radiation_sum", "soil_moisture_0_to_7cm_mean"]
WINDOWS = [(0, 0), (1, 3), (4, 7), (8, 14)]
ALPHAS = np.logspace(-2, 3, 26)
TRAIN, MIN_N, MIN_READS, RARE, TOP, SHUFFLES, BOOT = 0.7, 20, 100, 1000, 100, 200, 5000


def weather_features(s, w):
    w = w.sort_values(["site", "date"]).copy()
    w["precipitation_sum"] = np.log1p(w.precipitation_sum)
    idx = {k: g.set_index("date")[VARS] for k, g in w.groupby("site")}
    rows = []
    for e, r in s.iterrows():
        g = idx[r.site]
        out = {}
        for a, b in WINDOWS:
            x = g.loc[r.date - pd.Timedelta(days=b): r.date - pd.Timedelta(days=a)].mean()
            out.update({f"{v}_{a}_{b}": x[v] for v in VARS})
        rows.append(out)
    return pd.DataFrame(rows, index=s.index)


def rarefied(counts, m=RARE):
    n = counts.values
    N = n.sum()
    if N < m:
        return np.nan
    keep = N - n >= m
    p0 = np.zeros(len(n))
    p0[keep] = np.exp(gammaln(N - n[keep] + 1) + gammaln(N - m + 1) - gammaln(N - n[keep] - m + 1) - gammaln(N + 1))
    return float((1 - p0).sum())


def design(s):
    sites = sorted(s.site.unique())
    code = s.site.map({k: i for i, k in enumerate(sites)}).values
    doy = s.date.dt.day_of_year.values
    h = np.c_[np.sin(2 * np.pi * doy / 365.25), np.cos(2 * np.pi * doy / 365.25)]
    ix = np.arange(len(s))
    one = sparse.csr_matrix((np.ones(len(s)), (ix, code)), shape=(len(s), len(sites)))
    sc = sparse.hstack([sparse.csr_matrix((h[:, j], (ix, code)), shape=(len(s), len(sites))) for j in range(2)])
    return sparse.hstack([one, sc]).tocsr()


def standardise(W, s, tr):
    """Site-level anomalies using training-period statistics only."""
    Z = W.copy()
    for _, i in s.reset_index().groupby("site").indices.items():
        t = i[tr[i]]
        mu, sd = W.iloc[t].mean(), W.iloc[t].std().replace(0, 1).fillna(1)
        Z.iloc[i] = ((W.iloc[i] - mu) / sd).values
    return Z.fillna(0).clip(-5, 5).values


def gaussian_fit(X, y, tr):
    """Noise scale comes from the last fifth of the training set, then the model is refit on all training data."""
    t = np.flatnonzero(tr)
    cut = int(len(t) * 0.8)
    a, b = t[:cut], t[cut:]
    alpha = RidgeCV(alphas=ALPHAS).fit(X[a].toarray(), y[a]).alpha_
    sig = np.sqrt(((y[b] - Ridge(alpha).fit(X[a], y[a]).predict(X[b])) ** 2).mean())
    return Ridge(alpha).fit(X[tr], y[tr]).predict(X[~tr]), sig


def lpd(y, p, sig):
    return -0.5 * np.log(2 * np.pi * sig ** 2) - (y - p) ** 2 / (2 * sig ** 2)


def boot(delta, groups, seed=0):
    k = pd.Series(delta).groupby(groups).agg(["sum", "size"]).values
    r = np.random.default_rng(seed)
    b = [(lambda q: q[:, 0].sum() / q[:, 1].sum())(k[r.integers(0, len(k), len(k))]) for _ in range(BOOT)]
    return [round(float(x), 4) for x in np.percentile(b, [2.5, 97.5])]


def compare(base, Z, y, tr, sites, shuffles):
    pb, sb = gaussian_fit(base, y, tr)
    X = sparse.hstack([base, sparse.csr_matrix(Z)]).tocsr()
    pw, sw = gaussian_fit(X, y, tr)
    yt = y[~tr]
    d = lpd(yt, pw, sw) - lpd(yt, pb, sb)
    def null(P):
        Xn = sparse.hstack([base, sparse.csr_matrix(Z[P])]).tocsr()
        pn, sn = gaussian_fit(Xn, y, tr)
        return float((lpd(yt, pn, sn) - lpd(yt, pb, sb)).mean())
    nul = np.array(Parallel(n_jobs=7)(delayed(null)(P) for P in shuffles))
    ss = lambda p: float(1 - ((yt - p) ** 2).sum() / ((yt - pb) ** 2).sum())
    return dict(n_test=int(len(yt)), delpd=round(float(d.mean()), 4), ci=boot(d, sites[~tr]), shuffle_p=round(float((1 + (nul >= d.mean()).sum()) / (len(nul) + 1)), 4),
                shuffle_95=round(float(np.percentile(nul, 95)), 4), mse_reduction_vs_baseline=round(ss(pw), 4))


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    reads = pd.read_parquet(D / "reads.parquet")
    reads = reads[reads.eventID.isin(s.index)]
    s["rare"] = reads.groupby("eventID")["count"].apply(rarefied)
    W = weather_features(s, pd.read_parquet(D / "weather.parquet"))
    rank = s.groupby("site").date.rank(method="first") - 1
    size = s.groupby("site").site.transform("size")
    tr = (rank < np.floor(size * TRAIN)).values
    Z = standardise(W, s, tr)
    q = s.date.dt.quarter.astype(str).values
    blocks = pd.Series(s.site.values + q).groupby(s.site.values + q).indices
    def perm(seed):
        r, P = np.random.default_rng(seed), np.arange(len(s))
        for i in blocks.values():
            P[i] = r.permutation(i)
        return P
    shuffles = [perm(i) for i in range(SHUFFLES)]

    def base(y, mask=None):
        prev = pd.Series(y, index=s.index).groupby(s.site.values).shift(1)
        prev = prev.fillna(pd.Series(y, index=s.index)[tr].groupby(s.site[tr]).transform("mean").reindex(s.index)).fillna(pd.Series(y)[tr].mean()).values
        lr = np.log(s.reads.values)
        extra = np.c_[(lr - lr[tr].mean()) / lr[tr].std(), (prev - prev[tr].mean()) / prev[tr].std()]
        return sparse.hstack([design(s), sparse.csr_matrix(extra)]).tocsr()

    res = dict(samples=len(s), sites=int(s.site.nunique()), train=int(tr.sum()), test=int((~tr).sum()), features=Z.shape[1])
    y = np.log(s.n_otus.values.astype(float))
    res["primary_log_richness"] = compare(base(y), Z, y, tr, s.site.values, shuffles)
    res["primary_log_richness"]["pass"] = bool(res["primary_log_richness"]["ci"][0] > 0 and res["primary_log_richness"]["shuffle_p"] <= 0.05)

    m = s.rare.notna().values
    sr = s[m]
    yr = np.log(sr.rare.values)
    trr = tr[m]
    def rare_base():
        pv = pd.Series(yr, index=sr.index).groupby(sr.site.values).shift(1)
        pv = pv.fillna(pd.Series(yr[trr]).mean()).values
        lr = np.log(sr.reads.values)
        return sparse.hstack([design(sr), sparse.csr_matrix(np.c_[(lr - lr[trr].mean()) / lr[trr].std(), (pv - pv[trr].mean()) / pv[trr].std()])]).tocsr()
    pos = pd.Series(np.arange(len(s)), index=s.index)[sr.index].values
    remap = -np.ones(len(s), int); remap[pos] = np.arange(len(pos))
    sh = [remap[P[pos]] if (remap[P[pos]] >= 0).all() else np.array([remap[j] if remap[j] >= 0 else remap[pos[i]] for i, j in enumerate(P[pos])]) for P in shuffles]
    res["rarefied_richness"] = compare(rare_base(), Z[m], yr, trr, sr.site.values, sh)

    train_ids = set(s.index[tr])
    prev = reads[reads.eventID.isin(train_ids)].groupby("otu").eventID.nunique().sort_values(ascending=False)
    top = prev.index[:TOP]
    pres = reads[reads.otu.isin(top)].assign(v=1).pivot_table(index="eventID", columns="otu", values="v", fill_value=0).reindex(index=s.index, columns=top, fill_value=0).values
    lr = np.log(s.reads.values)
    B = sparse.hstack([design(s), sparse.csr_matrix(((lr - lr[tr].mean()) / lr[tr].std())[:, None])]).tocsr()
    XW = sparse.hstack([B, sparse.csr_matrix(Z)]).tocsr()
    def ll(X, j):
        v = pres[:, j]
        if v[tr].min() == v[tr].max():
            return np.full((~tr).sum(), np.nan)
        p = LogisticRegression(C=0.1, max_iter=500).fit(X[tr], v[tr]).predict_proba(X[~tr])[:, 1].clip(1e-5, 1 - 1e-5)
        return v[~tr] * np.log(p) + (1 - v[~tr]) * np.log(1 - p)
    L0 = np.array(Parallel(n_jobs=7)(delayed(ll)(B, j) for j in range(TOP)))
    L1 = np.array(Parallel(n_jobs=7)(delayed(ll)(XW, j) for j in range(TOP)))
    d = np.nanmean(L1 - L0, axis=0)
    otu_gain = np.nanmean(L1 - L0, axis=1)
    def nl(P):
        Xn = sparse.hstack([B, sparse.csr_matrix(Z[P])]).tocsr()
        return float(np.nanmean(np.array([ll(Xn, j) for j in range(TOP)]) - L0))
    nn = np.array(Parallel(n_jobs=7)(delayed(nl)(P) for P in shuffles[:30]))
    res["top100_presence"] = dict(mean_dloglik_per_taxon_sample=round(float(d.mean()), 5), ci=boot(d, s.site.values[~tr]),
                                  shuffle_p_30=round(float((1 + (nn >= d.mean()).sum()) / 31), 4), otus_improved=int((otu_gain > 0).sum()))
    names = pd.Series(Ridge(1.0).fit(np.c_[B[tr].toarray(), Z[tr]], y[tr]).coef_[B.shape[1]:], index=W.columns)
    res["largest_weather_coefficients"] = names.reindex(names.abs().sort_values(ascending=False).index).head(8).round(4).to_dict()
    (D / "e1_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
