"""E0d: how much within-site variation is sequencing noise, persistent dynamics or fast change?

Frozen before running:
  Data:     E0b population. Target: log rarefied OTU richness at 1,000 reads.
  Sequencing noise: per sample, variance of the target over 20 multinomial read resamples at the observed depth.
            Counting noise only, so a lower bound on observation noise.
  Model:    per site, y = site harmonics + x + e. x is an Ornstein-Uhlenbeck process on the real sampling dates
            (variance s2), e is white noise (variance n2). Exact Gaussian REML per site, with one timescale tau
            shared by all sites, chosen on a 1 to 365 day grid by summed REML.
  Shares:   of within-site variance V: seasonal, persistent s2/V, white n2/V, sequencing obs/V.
  Primary:  fast share H = (n2 - obs) / V, pooled as a ratio of site sums, 95% site-bootstrap interval.
            Fast change decorrelates within a sampling interval, is not counting noise, and is invisible to
            season and history. It is the space a concurrent driver such as weather could fill.
  Decision: lower bound >= 0.05: room for weather drivers (E3). Upper bound < 0.05: fast variation is counting
            noise, so weekly weather has nothing to explain. Otherwise inconclusive.
  Checks:   recovery: simulate every site from its fitted values on its real dates, 5 times; pooled s2 and n2,
            averaged over simulations, must be recovered within 10%, otherwise the result is invalid. Negative control: dates shuffled within site
            should move persistent variance into white noise.
Secondary: timescale tau, and Taylor's law slope of per-OTU relative abundance within sites.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import BOOT, MIN_N, MIN_READS, RARE, rarefied

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
DRAWS, MIN_DET = 20, 5
TAUS, SIMS = np.geomspace(1, 365, 25), 5


def harmonics(doy):
    w = 2 * np.pi * doy / 365.25
    return np.c_[np.ones(len(doy)), np.sin(w), np.cos(w)]


def reml(theta, y, X, lag, tau):
    s2, n2 = np.exp(theta)
    L = np.linalg.cholesky(s2 * np.exp(-lag / tau) + n2 * np.eye(len(y)))
    Xw, yw = np.linalg.solve(L, X), np.linalg.solve(L, y)
    A = Xw.T @ Xw
    r = yw - Xw @ np.linalg.solve(A, Xw.T @ yw)
    return np.log(np.diag(L)).sum() + 0.5 * np.linalg.slogdet(A)[1] + 0.5 * r @ r


def fit_site(y, t, doy, tau):
    X = harmonics(doy)
    v = (y - X @ np.linalg.lstsq(X, y, rcond=None)[0]).var()
    lag = np.abs(t[:, None] - t[None, :])
    box = [(np.log(v * 1e-4), np.log(v * 10))] * 2
    o = minimize(reml, np.log([v / 2, v / 2]), args=(y, X, lag, tau), method="L-BFGS-B", bounds=box)
    s2, n2 = np.exp(o.x)
    return dict(V=y.var(), resid=v, s2=s2, tau=tau, n2=n2, nll=o.fun)


def fit_all(data):
    """data: list of (y, t, doy). One timescale shared by all sites, chosen by summed REML."""
    fits = {tau: Parallel(n_jobs=7)(delayed(fit_site)(*d, tau) for d in data) for tau in TAUS}
    best = min(fits, key=lambda k: sum(f["nll"] for f in fits[k]))
    return fits[best]


def simulate(f, t, doy, y, rng):
    X = harmonics(doy)
    season = X @ np.linalg.lstsq(X, y, rcond=None)[0]
    x = np.zeros(len(t))
    x[0] = rng.normal(0, np.sqrt(f["s2"]))
    for i in range(1, len(t)):
        a = np.exp(-(t[i] - t[i - 1]) / f["tau"])
        x[i] = a * x[i - 1] + rng.normal(0, np.sqrt(f["s2"] * (1 - a * a)))
    return season + x + rng.normal(0, np.sqrt(f["n2"]), len(t))


def seq_noise(counts, depth, rng):
    p = counts / counts.sum()
    return np.var([np.log(rarefied(pd.Series(rng.multinomial(depth, p)))) for _ in range(DRAWS)])


def pooled(q, num):
    k = q.groupby(level=0)[[num, "V"]].sum().values
    r = np.random.default_rng(0)
    b = [(lambda z: z[:, 0].sum() / z[:, 1].sum())(k[r.integers(0, len(k), len(k))]) for _ in range(BOOT)]
    return dict(est=round(float(k[:, 0].sum() / k[:, 1].sum()), 4), ci=[round(float(x), 4) for x in np.percentile(b, [2.5, 97.5])])


def taylor(s, reads):
    r = reads.assign(site=reads.eventID.map(s.site), rel=reads["count"] / reads.eventID.map(s.reads))
    rows = []
    for site, x in r.groupby("site"):
        m = x.pivot_table(index="eventID", columns="otu", values="rel", fill_value=0).reindex(s.index[s.site == site], fill_value=0)
        keep = (m > 0).sum() >= MIN_DET
        rows.append(pd.DataFrame({"site": site, "lm": np.log(m.loc[:, keep].mean()), "lv": np.log(m.loc[:, keep].var())}))
    t = pd.concat(rows)
    t[["lm", "lv"]] -= t.groupby("site")[["lm", "lv"]].transform("mean")
    slope = lambda d: float((d.lm * d.lv).sum() / (d.lm ** 2).sum())
    sites = t.site.unique()
    r = np.random.default_rng(0)
    b = [slope(pd.concat([t[t.site == k] for k in r.choice(sites, len(sites))])) for _ in range(200)]
    return dict(slope=round(slope(t), 4), ci=[round(float(x), 4) for x in np.percentile(b, [2.5, 97.5])], otu_site_pairs=len(t))


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_N]
    s = s[s.reads >= RARE].sort_values(["site", "date"])
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    reads = reads[reads.eventID.isin(s.index)]
    g = reads.groupby("eventID")["count"]
    s["y"] = np.log(g.apply(rarefied))
    rng = np.random.default_rng(1)
    s["obs"] = [seq_noise(g.get_group(e).values, int(n), rng) for e, n in zip(s.index, s.reads)]
    s = s[s.groupby("site").site.transform("size") >= MIN_N]
    groups = list(s.groupby("site"))
    days = lambda d: d.date.values.astype("datetime64[D]").astype(float)

    def run(shuffle_seed=None, sim=None):
        data = []
        for k, d in groups:
            y = d.y.values if sim is None else sim[k]
            if shuffle_seed is not None:
                y = np.random.default_rng(shuffle_seed).permutation(y)
            data.append((y, days(d), d.date.dt.day_of_year.values))
        q = pd.DataFrame(fit_all(data), index=[k for k, _ in groups]).astype(float)
        q["n"] = [len(d) for _, d in groups]
        q["obs"] = [d.obs.sum() for _, d in groups]
        for c in ("V", "resid", "s2", "n2"):
            q[c] *= q.n
        q["season"] = q.V - q.resid
        q["fast"] = q.n2 - q.obs
        return q

    q = run()
    rs = np.random.default_rng(2)
    per = lambda k: dict(s2=q.s2[k] / q.n[k], n2=q.n2[k] / q.n[k], tau=q.tau[k])
    sims = [run(sim={k: simulate(per(k), days(d), d.date.dt.day_of_year.values, d.y.values, rs) for k, d in groups})
            for _ in range(SIMS)]
    rec = {c: round(float(np.mean([x[c].sum() for x in sims]) / q[c].sum()), 4) for c in ("s2", "n2")}
    qn = run(shuffle_seed=3)
    H = pooled(q, "fast")
    res = dict(samples=len(s), sites=len(q),
               shares={c: pooled(q, c) for c in ("season", "s2", "n2", "obs")},
               primary_fast_share=H,
               decision="room for drivers" if H["ci"][0] >= 0.05 else "counting noise" if H["ci"][1] < 0.05 else "inconclusive",
               recovery_ratio=rec, recovery_ok=bool(all(abs(v - 1) <= 0.10 for v in rec.values())),
               shuffled_dates={c: pooled(qn, c) for c in ("s2", "n2")},
               tau_days=round(float(q.tau.iloc[0]), 2), tau_days_recovered=round(float(np.median([x.tau.iloc[0] for x in sims])), 2),
               taylor=taylor(s, reads))
    (D / "e0d_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
