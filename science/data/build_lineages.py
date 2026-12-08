"""Build one row per OTU: ITS sequence plus GBIF higher taxonomy for its assigned name."""
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "data/science"
API = "https://api.gbif.org/v1/species/match"
RANKS = ["phylum", "class", "order", "family", "genus"]


def match(name):
    q = urllib.parse.urlencode({"name": name, "kingdom": "Fungi", "strict": "true"})
    for attempt in range(6):
        try:
            request = urllib.request.Request(f"{API}?{q}", headers={"User-Agent": "python-urllib"})
            with urllib.request.urlopen(request, timeout=60) as r:
                d = json.load(r)
            if d.get("kingdom") != "Fungi":
                return name, {}
            return name, {k: d.get(k) for k in RANKS}
        except (urllib.error.URLError, TimeoutError):
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"GBIF lookup failed: {name}")


def main():
    cache = OUT / "gbif_taxonomy.json"
    known = json.loads(cache.read_text()) if cache.exists() else {}
    reads = pd.read_parquet(OUT / "reads.parquet", columns=["otu", "scientificName", "taxonRank"])
    otus = reads.drop_duplicates("otu").set_index("otu")
    assert reads.groupby("otu").scientificName.nunique().max() == 1, "OTU has several assigned names"
    todo = sorted(set(otus.scientificName) - set(known))
    with ThreadPoolExecutor(5) as ex:
        known.update(dict(ex.map(match, todo)))
    cache.write_text(json.dumps(known))

    d = pd.read_csv(ROOT / "data/gssp/dnaderiveddata.txt", sep="\t", usecols=["id", "DNA_sequence"], encoding="latin1")
    d["otu"] = d.id.str.split(":").str[1]
    assert d.groupby("otu").DNA_sequence.nunique().max() == 1, "OTU has several sequences"
    seq = d.drop_duplicates("otu").set_index("otu").DNA_sequence.str.upper()
    tax = pd.DataFrame([known[n] for n in otus.scientificName], index=otus.index, columns=RANKS)
    out = otus.join(tax).join(seq.rename("sequence"))
    assert out.sequence.notna().all(), "OTU without a sequence"
    out.reset_index().to_parquet(OUT / "otus.parquet", index=False)
    print(json.dumps({"otus": len(out), "names": int(out.scientificName.nunique()),
                      **{f"with_{k}": int(out[k].notna().sum()) for k in RANKS},
                      "families": int(out.family.nunique()), "median_length": int(out.sequence.str.len().median())}, indent=1))


if __name__ == "__main__":
    main()
