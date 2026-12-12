"""E3c: is the E3 signal a sampler or handling artefact, or one genus?

Frozen before running. E3 was already seen on these samples; no E3c estimate was.
  Data:     E3 population and target r, samples of at most 26 h. Day 0 is eventDate.
  Lag:      E3 index built from days 2 to 3 before sampling, all five signals, same signs.
  Model:    OLS of r on site intercepts, site annual harmonics, standardised log reads, the five signals on each of
            days -1, 0 and +1 (the sampler may run across midnight), and the lag index.
  Primary:  lag coefficient. A sampler acts only while it runs, so release or airborne carry-over predicts > 0.
            Pass: 95% site-bootstrap interval above 0.
  Recovery: before real data, 500 simulations on the real design with autocorrelated noise, scaled to the residual SD
            of r after site, season and depth (no weather used). Null: a saturating sampling-day effect only.
            Valid if the null pass rate <= 0.05 and lag effects of 0.3 and 0.6 are recovered within 10%.
            Power is reported at both. A failed primary is inconclusive for effects with power below 0.8.
Secondary, E3 index and model, each interval must be above 0:
  dry_days:    under 1 mm of rain over days 0 and +1, sites with >= 10 such samples.
  temperature: adds day 0 mean temperature and its square.
  no_clado:    Cladosporium removed from the dry group, same >= 10 read rule.
Descriptive: index on log((Alternaria + 0.5) / (Cladosporium + 0.5)), large against small spores.
Usage: no argument runs recovery then real data; --sim runs recovery only.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_N, MIN_READS, design, standardise
from e3_release_physics import D, DRY, MIN_GROUP, SIGNALS, WET, signals

SIGN = np.array([v[2] for v in SIGNALS.values()])
DRAWS, SIMS, EFFECTS, TAU = 1000, 500, (0.3, 0.6), 14


def window(s, p, a, b):
    p = p.assign(rain_night=np.log1p(p.rain_night)).set_index(["site", "date"])[list(SIGNALS)]
    days = [p.reindex(pd.MultiIndex.from_arrays([s.site, s.date - pd.Timedelta(days=k)])).values for k in range(a, b + 1)]
    return pd.DataFrame(np.mean(days, 0), index=s.index, columns=list(SIGNALS))


def z(W, s):
    return standardise(W, s, np.ones(len(s), bool))


def partial(s, *cols):
    """Remove site intercepts and harmonics. Exact under whole-site resampling, as they are site-specific."""
    B, M = design(s).toarray(), np.column_stack(cols)
    return M - B @ np.linalg.lstsq(B, M, rcond=None)[0]


def boot(s, M, seed=0):
    """Last column of M on the others: estimate and site-bootstrap interval."""
    G = np.stack([M[i].T @ M[i] for i in s.reset_index().groupby("site").indices.values()])
    w = np.random.default_rng(seed).multinomial(len(G), np.full(len(G), 1 / len(G)), DRAWS)
    G = np.concatenate([G.sum(0)[None], np.einsum("bs,sij->bij", w, G)])
    b = np.linalg.solve(G[:, :-1, :-1], G[:, :-1, -1:])[:, -1, 0]
    return dict(beta=round(float(b[0]), 4), ci=[round(float(x), 4) for x in np.percentile(b[1:], [2.5, 97.5])],
                samples=len(s), sites=int(s.site.nunique()))


def depth(s):
    lr = np.log(s.reads.values)
    return (lr - lr.mean()) / lr.std()


def keep_sites(s, n=MIN_N):
    return s[s.groupby("site").site.transform("size") >= n]


def lag_design(s, p):
    near = [z(window(s, p, k, k), s) for k in (-1, 0, 1)]
    return near, (z(window(s, p, 2, 3), s) * SIGN).mean(1)


def recovery(s, near, lag, sd):
    """Noise has standard deviation sd, 30% of its variance autocorrelated over TAU days within site."""
    L = np.zeros((len(s), len(s)))
    for i in s.reset_index().groupby("site").indices.values():
        t = s.date.values[i].astype("datetime64[D]").astype(float)
        K = 0.3 * np.exp(-np.abs(t[:, None] - t) / TAU) + 0.7 * np.eye(len(i))
        L[np.ix_(i, i)] = np.linalg.cholesky(K)
    artefact = np.tanh(2 * ((near[1] + near[2]) / 2 * SIGN).mean(1))
    r, out = np.random.default_rng(1), dict(noise_sd=round(sd, 3))
    for b in (0, *EFFECTS):
        fits = []
        for k in range(SIMS):
            y = artefact + b * lag + sd * L @ r.standard_normal(len(s))
            fits.append(boot(s, partial(s, depth(s), *near, lag, y), k))
        out[str(b)] = dict(mean_beta=round(float(np.mean([f["beta"] for f in fits])), 4),
                           pass_rate=float(np.mean([f["ci"][0] > 0 for f in fits])))
    out["valid"] = bool(out["0"]["pass_rate"] <= 0.05 and all(abs(out[str(b)]["mean_beta"] / b - 1) <= 0.1 for b in EFFECTS))
    return out


def main():
    s = pd.read_parquet(D / "samples.parquet")
    s = keep_sites(s[(s.reads >= MIN_READS) & (s.hours <= 26)]).sort_values(["site", "date"])
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    p = pd.read_parquet(D / "physics.parquet")
    g = pd.Series(np.where(o.genus.isin(DRY), "DD", np.where(o["class"].isin(WET), "AW", "")), index=o.index)
    g[o.genus.isin(["Cladosporium", "Alternaria"])] = o.genus
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    c = reads.assign(g=reads.otu.map(g)).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0)
    c = c.reindex(s.index, fill_value=0)
    dry = c.DD + c.Cladosporium + c.Alternaria
    main_s = keep_sites(s[c.AW + dry >= MIN_GROUP])
    near, lag = lag_design(main_s, p)

    def ratio(a, b, s):
        return np.log((a[s.index].values + 0.5) / (b[s.index].values + 0.5))

    x, y = partial(main_s, depth(main_s), ratio(c.AW, dry, main_s)).T
    res = dict(recovery=recovery(main_s, near, lag, float((y - x * (x @ y) / (x @ x)).std())))
    print(json.dumps(res, indent=1))
    if "--sim" in sys.argv:
        return

    def e3(s, a, b, *extra):
        return boot(s, partial(s, depth(s), *extra, (z(signals(s, p), s) * SIGN).mean(1), ratio(a, b, s)))

    res["primary"] = boot(main_s, partial(main_s, depth(main_s), *near, lag, ratio(c.AW, dry, main_s)))
    rain = (p.rain_night + p.rain_day).set_axis(pd.MultiIndex.from_frame(p[["site", "date"]]))
    wet = sum(rain.reindex(pd.MultiIndex.from_arrays([main_s.site, main_s.date + pd.Timedelta(days=k)])).values for k in (0, 1))
    res["dry_days"] = e3(keep_sites(main_s[wet < 1], 10), c.AW, dry)
    w = pd.read_parquet(D / "weather.parquet").set_index(["site", "date"])[["temperature_2m_mean"]]
    T = z(w.reindex(pd.MultiIndex.from_frame(main_s[["site", "date"]])).set_axis(main_s.index), main_s)
    res["temperature"] = e3(main_s, c.AW, dry, T, T ** 2)
    rest = dry - c.Cladosporium
    res["no_clado"] = e3(keep_sites(s[c.AW + rest >= MIN_GROUP]), c.AW, rest)
    res["alternaria_vs_cladosporium"] = e3(keep_sites(s[c.Alternaria + c.Cladosporium >= MIN_GROUP]), c.Alternaria, c.Cladosporium)
    res["pass"] = {k: bool(res["recovery"]["valid"] and res[k]["ci"][0] > 0) for k in ("primary", "dry_days", "temperature", "no_clado")}
    (D / "e3c_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
