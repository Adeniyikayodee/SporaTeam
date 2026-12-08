"""E2: does ITS DNA predict where entire unseen fungal families occur, better than higher taxonomy?

Frozen before running:
  Data:     OTUs detected in >=5 samples with a GBIF family and a sequence of >=100 bases.
            Sites with >=10 samples of >=100 reads. Target: k of n samples at a site detecting the OTU.
  Model:    logit = intercept + depth + site + climate + taxon(x_j) + psi(x_j) . phi(climate_s).
  Towers:   none, taxonomy (order, class, phylum), DNA (5-mer PCA), both, and permuted DNA (5 permutations).
  Split:    5 folds of whole families. All preprocessing is fit on training OTUs only.
  Tuning:   weight decay chosen on one inner held-out group of training families. Final prediction averages 3 seeds.
  Primary:  held-out binomial log-likelihood per sample, DNA minus taxonomy.
  Pass:     95% family-bootstrap interval above 0 AND real DNA beats all 5 permuted-DNA controls.
Secondary: unseen families at unseen regions, and the combined DNA + taxonomy tower.
"""
import itertools
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
MIN_SAMPLES, MIN_READS, MIN_SITE, K, FOLDS, PERMS, RANK, STEPS, BOOT = 5, 100, 10, 5, 5, 5, 8, 300, 5000
DECAYS, SEEDS = [1e-4, 1e-3, 1e-2], [0, 1, 2]
WEATHER = ["precipitation_sum", "temperature_2m_mean", "relative_humidity_2m_mean", "vapour_pressure_deficit_max",
           "wind_speed_10m_mean", "shortwave_radiation_sum", "soil_moisture_0_to_7cm_mean"]
REGION = {"Oceania": "Asia-Pacific", "Asia": "Asia-Pacific", "South America": "Americas", "North America": "Americas"}


def kmers(seqs):
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.zeros((len(seqs), 4 ** K), np.float32)
    for row, s in enumerate(seqs):
        v = np.fromiter((code.get(c, -1) for c in s), int, len(s))
        win = np.lib.stride_tricks.sliding_window_view(v, K)
        win = win[(win >= 0).all(1)]
        idx = win @ (4 ** np.arange(K - 1, -1, -1))
        X[row] = np.bincount(idx, minlength=4 ** K)
    return np.log1p(1000 * X / X.sum(1, keepdims=True).clip(1))


def load():
    s = pd.read_parquet(D / "samples.parquet")
    s = s[s.reads >= MIN_READS]
    s = s[s.groupby("site").site.transform("size") >= MIN_SITE]
    r = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu"])
    r = r[r.eventID.isin(s.index)].assign(site=lambda x: x.eventID.map(s.site))
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    hits = r.groupby("otu").eventID.nunique()
    o = o[o.index.isin(hits[hits >= MIN_SAMPLES].index) & o.family.notna() & (o.sequence.str.len() >= 100)]
    r = r[r.otu.isin(o.index)]
    sites = sorted(s.site.unique())
    Y = r.groupby(["otu", "site"]).eventID.nunique().unstack(fill_value=0).reindex(index=o.index, columns=sites, fill_value=0).values.astype(np.float32)
    n = s.groupby("site").size().reindex(sites).values.astype(np.float32)
    depth = np.log(s.reads).groupby(s.site).mean().reindex(sites).values
    w = pd.read_parquet(D / "weather.parquet")
    w["precipitation_sum"] = np.log1p(w.precipitation_sum)
    c = w.groupby("site")[WEATHER].agg(["mean", "std"]).reindex(sites)
    c.columns = ["_".join(x) for x in c.columns]
    c["abs_lat"] = s.groupby("site").lat.first().abs().reindex(sites)
    region = s.groupby("site").continent.first().replace(REGION).reindex(sites).values
    return o, Y, n, depth, c.values, region


def fold_ids(groups, k, seed=0):
    u = np.array(sorted(set(groups)))
    np.random.default_rng(seed).shuffle(u)
    m = {g: i % k for i, g in enumerate(u)}
    return np.array([m[g] for g in groups])


def one_hot(frame, tr):
    cols = []
    for c in ("order", "class", "phylum"):
        known = sorted(frame.loc[tr, c].dropna().unique())
        cols.append(np.stack([(frame[c] == k).values for k in known], 1).astype(np.float32) if known else np.zeros((len(frame), 0), np.float32))
    return np.hstack(cols)


def features(kind, K_mat, frame, tr, perm_seed):
    def dna(M):
        sc = StandardScaler().fit(M[tr])
        return PCA(64, random_state=0).fit(sc.transform(M[tr])).transform(sc.transform(M)).astype(np.float32)
    if kind == "none":
        return np.zeros((len(frame), 1), np.float32)
    if kind == "taxonomy":
        return one_hot(frame, tr)
    if kind == "permuted":
        return dna(K_mat[np.random.default_rng(perm_seed).permutation(len(K_mat))])
    if kind == "dna":
        return dna(K_mat)
    return np.c_[dna(K_mat), one_hot(frame, tr)]


def fit_predict(X, E, d, Y, n, otu_tr, site_tr, decay, seed):
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    x, e, dep, y, nn = map(torch.tensor, (X, E.astype(np.float32), d.astype(np.float32), Y, n))
    tower = torch.nn.Sequential(torch.nn.Linear(x.shape[1], 64), torch.nn.ReLU(), torch.nn.Linear(64, RANK + 1))
    env = torch.nn.Sequential(torch.nn.Linear(e.shape[1], 32), torch.nn.ReLU(), torch.nn.Linear(32, RANK))
    linear = torch.nn.Linear(e.shape[1], 1)
    site = torch.nn.Parameter(torch.zeros(len(n)))
    a, b = torch.nn.Parameter(torch.tensor(-3.0)), torch.nn.Parameter(torch.tensor(0.0))
    params = [*tower.parameters(), *env.parameters(), *linear.parameters(), site, a, b]
    opt = torch.optim.AdamW(params, lr=0.01, weight_decay=decay)
    mask = torch.tensor(otu_tr)[:, None] & torch.tensor(site_tr)[None, :]

    def logits():
        t = tower(x)
        offset = site * torch.tensor(site_tr, dtype=torch.float32)
        return a + (b * dep + offset + linear(e).squeeze(1))[None, :] + t[:, :1] + t[:, 1:] @ env(e).T

    weights = nn[None, :].expand_as(y)
    for _ in range(STEPS):
        opt.zero_grad()
        loss = torch.nn.functional.binary_cross_entropy_with_logits(logits()[mask], (y / weights)[mask], weight=weights[mask], reduction="sum") / weights[mask].sum()
        loss.backward()
        opt.step()
    with torch.no_grad():
        return logits().numpy()


def cell_ll(logit, Y, n):
    return Y * -np.logaddexp(0, -logit) + (n - Y) * -np.logaddexp(0, logit)


def run_fold(kind, perm_seed, K_mat, frame, E0, d0, Y, n, otu_test, site_test):
    otu_tr, site_tr = ~otu_test, ~site_test
    sc, ds = StandardScaler().fit(E0[site_tr]), d0[site_tr]
    E = sc.transform(E0)
    d = (d0 - ds.mean()) / ds.std()
    X = features(kind, K_mat, frame, otu_tr, perm_seed)
    inner = fold_ids(frame.family.values[otu_tr], 4, seed=1) == 0
    inner_test = np.zeros(len(frame), bool)
    inner_test[np.flatnonzero(otu_tr)[inner]] = True
    scores = []
    for decay in DECAYS:
        L = fit_predict(X, E, d, Y, n, otu_tr & ~inner_test, site_tr, decay, 0)
        scores.append(cell_ll(L[inner_test][:, site_tr], Y[inner_test][:, site_tr], n[site_tr]).sum())
    decay = DECAYS[int(np.argmax(scores))]
    L = np.mean([fit_predict(X, E, d, Y, n, otu_tr, site_tr, decay, sd) for sd in SEEDS], 0)
    use = site_test if site_test.any() else np.ones(len(n), bool)
    ll = cell_ll(L[otu_test][:, use], Y[otu_test][:, use], n[use]).sum(1)
    return kind, perm_seed, np.flatnonzero(otu_test), ll, float(n[use].sum()), decay


def summarise(R, frame, n_per_otu, a, b):
    get = lambda k, p=None: np.concatenate([x[3] for x in sorted((r for r in R if r[0] == k and r[1] == p), key=lambda r: r[2][0])])
    order = np.concatenate([x[2] for x in sorted((r for r in R if r[0] == a and r[1] is None), key=lambda r: r[2][0])])
    fam = frame.family.values[order]
    weight = n_per_otu[order]
    delta = get(a) - get(b)
    t = pd.DataFrame({"f": fam, "d": delta, "n": weight}).groupby("f").sum().values
    rng = np.random.default_rng(0)
    bs = [(lambda q: q[:, 0].sum() / q[:, 1].sum())(t[rng.integers(0, len(t), len(t))]) for _ in range(BOOT)]
    return dict(delta_ll_per_sample=round(float(delta.sum() / weight.sum()), 5), ci=[round(float(x), 5) for x in np.percentile(bs, [2.5, 97.5])])


def main():
    o, Y, n, depth, E, region = load()
    K_mat = kmers(o.sequence.tolist())
    fam = fold_ids(o.family.values, FOLDS)
    none_site = np.zeros(len(n), bool)
    tasks = [(k, None, f) for k, f in itertools.product(("none", "taxonomy", "dna", "both"), range(FOLDS))]
    tasks += [("permuted", p, f) for p, f in itertools.product(range(PERMS), range(FOLDS))]
    R = Parallel(n_jobs=7, verbose=1)(delayed(run_fold)(k, p, K_mat, o, E, depth, Y, n, fam == f, none_site) for k, p, f in tasks)
    per_otu = np.full(len(o), n.sum())
    res = dict(otus=len(o), families=int(o.family.nunique()), orders=int(o.order.nunique()), sites=len(n), detections=int(Y.sum()),
               mean_ll={k: round(float(np.concatenate([r[3] for r in R if r[0] == k and r[1] is None]).sum() / (len(o) * n.sum())), 5) for k in ("none", "taxonomy", "dna", "both")})
    res["dna_vs_taxonomy"] = summarise(R, o, per_otu, "dna", "taxonomy")
    res["both_vs_taxonomy"] = summarise(R, o, per_otu, "both", "taxonomy")
    res["taxonomy_vs_none"] = summarise(R, o, per_otu, "taxonomy", "none")
    res["dna_vs_none"] = summarise(R, o, per_otu, "dna", "none")
    real = res["dna_vs_taxonomy"]["delta_ll_per_sample"]
    tax = np.concatenate([x[3] for x in sorted((r for r in R if r[0] == "taxonomy"), key=lambda r: r[2][0])])
    perm = []
    for p in range(PERMS):
        q = np.concatenate([x[3] for x in sorted((r for r in R if r[0] == "permuted" and r[1] == p), key=lambda r: r[2][0])])
        perm.append(round(float((q - tax).sum() / (len(o) * n.sum())), 5))
    res["permuted_dna_vs_taxonomy"] = perm
    res["pass"] = bool(res["dna_vs_taxonomy"]["ci"][0] > 0 and real > max(perm))

    regions = sorted(set(region))
    fam2 = fold_ids(o.family.values, len(regions), seed=2)
    tasks2 = [(k, i) for k, i in itertools.product(("none", "taxonomy", "dna", "both"), range(len(regions)))]
    R2 = Parallel(n_jobs=7, verbose=1)(delayed(run_fold)(k, None, K_mat, o, E, depth, Y, n, fam2 == i, region == regions[i]) for k, i in tasks2)
    weight = np.zeros(len(o))
    for r in R2:
        if r[0] == "dna":
            weight[r[2]] = r[4]
    res["unseen_family_and_region"] = dict(regions=regions, dna_vs_taxonomy=summarise(R2, o, weight, "dna", "taxonomy"), both_vs_taxonomy=summarise(R2, o, weight, "both", "taxonomy"),
                                           taxonomy_vs_none=summarise(R2, o, weight, "taxonomy", "none"), dna_vs_none=summarise(R2, o, weight, "dna", "none"))
    (D / "e2_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
