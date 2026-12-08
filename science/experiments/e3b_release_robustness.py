"""E3b: is the E3 release-physics signal robust?

Frozen before running. Same target, index, model and site bootstrap as E3, refit under:
  regions:  leave one region out (Americas, Europe, Africa, Asia-Pacific), four refits.
  classes:  dry group by class only (Dothideomycetes, Eurotiomycetes), no genus list.
  depth:    samples with >= 1,000 reads only.
  split:    wet index (night rain, night humidity, minimum humidity) and dry index (gust, boundary layer) alone.
Pass:     every leave-one-region-out coefficient above 0, AND the classes, depth, wet and dry intervals all above 0.
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from e1_weather import MIN_N, MIN_READS, design, standardise
from e2_dark_taxa import REGION
from e3_release_physics import DRY, MIN_GROUP, SIGNALS, WET, ols, signals, site_boot

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
DRY_CLASSES = {"Dothideomycetes", "Eurotiomycetes"}


def fit(s, reads, o, P, dry_by_class=False, min_reads=MIN_READS, keys=tuple(SIGNALS)):
    s = s[s.reads >= min_reads]
    s = s[s.groupby("site").site.transform("size") >= MIN_N].sort_values(["site", "date"])
    dry = o["class"].isin(DRY_CLASSES) if dry_by_class else o.genus.isin(DRY)
    grp = pd.Series(np.where(dry, "DD", np.where(o["class"].isin(WET), "AW", "")), index=o.index)
    r = reads[reads.eventID.isin(s.index)]
    c = r.assign(g=r.otu.map(grp).fillna("")).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0)
    c = c.reindex(s.index, fill_value=0)
    s = s[(c.AW + c.DD >= MIN_GROUP).values]
    s = s[s.groupby("site").site.transform("size") >= MIN_N]
    c = c.loc[s.index]
    Z = standardise(signals(s, P)[list(keys)], s, np.ones(len(s), bool))
    index = (Z * np.array([SIGNALS[k][2] for k in keys])).mean(1)
    lr = np.log(s.reads.values)
    X = np.c_[design(s).toarray(), (lr - lr.mean()) / lr.std(), index]
    y = np.log((c.AW.values + 0.5) / (c.DD.values + 0.5))
    return dict(beta=round(float(ols(X, y)[-1]), 4), ci=site_boot(s, X, y, -1), samples=len(s), sites=int(s.site.nunique()))


def main():
    s = pd.read_parquet(D / "samples.parquet")
    o = pd.read_parquet(D / "otus.parquet").set_index("otu")
    reads = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"])
    P = pd.read_parquet(D / "physics.parquet")
    region = s.continent.replace(REGION)
    res = dict(regions={k: fit(s[region != k], reads, o, P) for k in sorted(region.unique())},
               classes=fit(s, reads, o, P, dry_by_class=True), depth=fit(s, reads, o, P, min_reads=1000),
               wet=fit(s, reads, o, P, keys=("rain_night", "rh_night_mean", "rh_min")),
               dry=fit(s, reads, o, P, keys=("gust_max", "blh_day_max")))
    res["pass"] = bool(all(v["beta"] > 0 for v in res["regions"].values())
                       and all(res[k]["ci"][0] > 0 for k in ("classes", "depth", "wet", "dry")))
    (D / "e3b_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
