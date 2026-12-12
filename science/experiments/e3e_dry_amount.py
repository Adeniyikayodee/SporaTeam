"""E3e: does the amount of dry-released fungal DNA fall in humid, calm weather, or only its share of reads?

Frozen before running. E3 was already seen on the GBIF samples; no estimate of DNA amount against weather was.
  Data:     GSSP metadata (Zenodo 11125610) joined to the GBIF reads. Samples absent from GBIF have no fungal reads.
            Samples of at most 26 h with at least 10,000 reads in total, any spike reads, and weather on day 0.
            Runs where over half the samples have no spike reads are dropped. Sites need 20 samples.
            No rule uses the number of fungal reads, since that depends on the outcome.
  Target:   log((DD reads + 0.5) / spike reads), the amount of dry-released DNA up to a constant for each run.
            The published dna_amount is not used: it is given a value when there are no spike reads.
  Index:    the E3 index.
  Model:    OLS on site intercepts, site annual harmonics, run intercepts, standardised log total reads and the index.
  Primary:  index coefficient. Pass: 95% site-bootstrap interval below 0.
  Recovery: before real data, 500 simulations with the weather-free residuals of the target given a random sign
            for each site and month, which keeps nearby days alike and leaves no link to the index. Valid if the null pass rate <= 0.05 and effects of -0.3 and -0.6 are recovered within 10%.
Descriptive, same model: AW amount, total fungal amount, and the primary without rainwater samples, without run
            intercepts, and in the E3 samples.
Usage: no argument runs recovery then real data; --sim runs recovery only.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_READS
from e3_release_physics import D, DRY, MIN_GROUP, ROOT, WET, signals
from e3c_sampler_artefact import SIGN, keep_sites, partial, z

DRAWS, SIMS, EFFECTS, MIN_TOTAL = 1000, 500, (-0.3, -0.6), 10000


def load(p):
    m = pd.read_csv(ROOT / "data/gssp/metadata.csv", sep=";", decimal=",", index_col=0, parse_dates=["date"])
    m["total"] = m.numspikes + m.numnonspikes
    unspiked = (m.numspikes == 0).groupby(m.seqrun).transform("mean") > 0.5
    day = pd.MultiIndex.from_frame(m[["site", "date"]]).isin(pd.MultiIndex.from_frame(p[["site", "date"]]))
    s = keep_sites(m[~unspiked & (m.numspikes > 0) & (m.total >= MIN_TOTAL) & (m.duration <= 26) & day])
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    g = pd.Series(np.where(o.genus.isin(DRY), "DD", np.where(o["class"].isin(WET), "AW", "")), index=o.index)
    r = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    c = r.assign(g=r.otu.map(g)).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0)
    s = s.join(c[["AW", "DD"]]).fillna({"AW": 0, "DD": 0}).sort_values(["site", "date"])
    assert (s.AW + s.DD <= s.numnonspikes).all()
    return s


def nuisance(s, runs=True):
    lt = np.log(s.total.values)
    d = [(lt - lt.mean()) / lt.std()]
    return d + [pd.get_dummies(s.seqrun, drop_first=True).values.astype(float)] if runs else d


def boot(s, M, seed=0):
    """As in E3c, with a pseudo-inverse because a resample can miss a run."""
    G = np.stack([M[i].T @ M[i] for i in s.reset_index().groupby("site").indices.values()])
    w = np.random.default_rng(seed).multinomial(len(G), np.full(len(G), 1 / len(G)), DRAWS)
    G = np.concatenate([G.sum(0)[None], np.einsum("bs,sij->bij", w, G)])
    b = (np.linalg.pinv(G[:, :-1, :-1], hermitian=True) @ G[:, :-1, -1:])[:, -1, 0]
    return dict(beta=round(float(b[0]), 4), ci=[round(float(x), 4) for x in np.percentile(b[1:], [2.5, 97.5])],
                samples=len(s), sites=int(s.site.nunique()))


def amount(s, reads):
    return np.log((reads.values + 0.5) / s.numspikes.values)


def recovery(s, index, y):
    N = partial(s, *nuisance(s), y)
    e = N[:, -1] - N[:, :-1] @ np.linalg.lstsq(N[:, :-1], N[:, -1], rcond=None)[0]
    block, r = pd.factorize(s.site + s.date.dt.strftime("%Y%m"))[0], np.random.default_rng(1)
    out = dict(noise_sd=round(float(e.std()), 3))
    for b in (0, *EFFECTS):
        fits = []
        for k in range(SIMS):
            sign = r.choice([-1, 1], block.max() + 1)[block]
            fits.append(boot(s, partial(s, *nuisance(s), index, b * index + sign * e), k))
        out[str(b)] = dict(mean_beta=round(float(np.mean([f["beta"] for f in fits])), 4),
                           pass_rate=float(np.mean([f["ci"][1] < 0 for f in fits])))
    out["valid"] = bool(out["0"]["pass_rate"] <= 0.05 and all(abs(out[str(b)]["mean_beta"] / b - 1) <= 0.1 for b in EFFECTS))
    return out


def main():
    p = pd.read_parquet(D / "physics.parquet")
    s = load(p)
    index = lambda s: (z(signals(s, p), s) * SIGN).mean(1)
    res = dict(samples=len(s), sites=int(s.site.nunique()), runs=int(s.seqrun.nunique()),
               no_fungal_reads=int((s.numnonspikes == 0).sum()), no_dry_reads=int((s.DD == 0).sum()),
               recovery=recovery(s, index(s), amount(s, s.DD)))
    print(json.dumps(res, indent=1))
    if "--sim" in sys.argv:
        return
    fit = lambda s, reads, runs=True: boot(s, partial(s, *nuisance(s, runs), index(s), amount(s, reads)))
    res["primary"] = fit(s, s.DD)
    res["pass"] = bool(res["recovery"]["valid"] and res["primary"]["ci"][1] < 0)
    res["wet_amount"], res["total_amount"] = fit(s, s.AW), fit(s, s.numnonspikes)
    dry = keep_sites(s[s.water != "yes"])
    e3 = keep_sites(s[(s.numnonspikes >= MIN_READS) & (s.AW + s.DD >= MIN_GROUP)])
    res["no_rainwater"], res["e3_samples"] = fit(dry, dry.DD), fit(e3, e3.DD)
    res["no_run_intercepts"] = fit(s, s.DD, False)
    (D / "e3e_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
