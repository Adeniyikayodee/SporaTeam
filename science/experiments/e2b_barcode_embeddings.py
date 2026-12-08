"""E2b: do frozen ITS foundation-model embeddings predict where unseen fungal families occur?

Frozen before running:
  Change:   E2 exactly, with the 5-mer matrix replaced by frozen BarcodeMAE+ CLS embeddings (UNITE+INSD
            checkpoint, SHA-256 in otu_embeddings_mae.json). Same OTUs, folds, scaler, PCA(64), towers,
            tuning, seeds and permutation controls.
  Primary:  held-out binomial log-likelihood per sample, embedding minus taxonomy.
  Pass:     95% family-bootstrap interval above 0 AND the real embedding beats all 5 permuted controls.
  Sanity:   leave-one-out 1-NN genus accuracy on GSSP OTUs must be higher for embeddings than for 5-mers,
            otherwise the embedding is treated as broken and the run is invalid.
  Caveat:   the encoder saw UNITE taxonomy in pretraining, so a pass means DNA-derived features help where only
            DNA is known, not that sequence carries ecology beyond any taxonomy.
Secondary: embedding plus taxonomy vs taxonomy.
"""
import itertools
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).parent))
from e2_dark_taxa import FOLDS, PERMS, fold_ids, kmers, load, run_fold, summarise

warnings.filterwarnings("ignore")
ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"


def knn_genus(M, genus):
    keep = genus.notna().values & genus.duplicated(keep=False).values
    X = M[keep] / np.linalg.norm(M[keep], axis=1, keepdims=True)
    S = X @ X.T
    np.fill_diagonal(S, -np.inf)
    g = genus.values[keep]
    return round(float((g[S.argmax(1)] == g).mean()), 4)


def main():
    o, Y, n, depth, E, region = load()
    M = pd.read_parquet(D / "otu_embeddings_mae.parquet").reindex(o.index).values.astype(np.float32)
    assert not np.isnan(M).any(), "OTU without embedding"
    sanity = dict(embedding=knn_genus(M, o.genus), kmer=knn_genus(kmers(o.sequence.tolist()), o.genus))
    fam = fold_ids(o.family.values, FOLDS)
    none_site = np.zeros(len(n), bool)
    tasks = [(k, None, f) for k, f in itertools.product(("taxonomy", "dna", "both"), range(FOLDS))]
    tasks += [("permuted", p, f) for p, f in itertools.product(range(PERMS), range(FOLDS))]
    R = Parallel(n_jobs=7, verbose=1)(delayed(run_fold)(k, p, M, o, E, depth, Y, n, fam == f, none_site) for k, p, f in tasks)
    per_otu = np.full(len(o), n.sum())
    res = dict(otus=len(o), checkpoint=json.loads((D / "otu_embeddings_mae.json").read_text()), knn_genus_accuracy=sanity,
               sanity_ok=bool(sanity["embedding"] > sanity["kmer"]),
               embedding_vs_taxonomy=summarise(R, o, per_otu, "dna", "taxonomy"),
               both_vs_taxonomy=summarise(R, o, per_otu, "both", "taxonomy"))
    tax = np.concatenate([x[3] for x in sorted((r for r in R if r[0] == "taxonomy"), key=lambda r: r[2][0])])
    perm = [round(float((np.concatenate([x[3] for x in sorted((r for r in R if r[0] == "permuted" and r[1] == p), key=lambda r: r[2][0])])
                         - tax).sum() / (len(o) * n.sum())), 5) for p in range(PERMS)]
    res["permuted_vs_taxonomy"] = perm
    res["pass"] = bool(res["sanity_ok"] and res["embedding_vs_taxonomy"]["ci"][0] > 0
                       and res["embedding_vs_taxonomy"]["delta_ll_per_sample"] > max(perm))
    (D / "e2b_results.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
