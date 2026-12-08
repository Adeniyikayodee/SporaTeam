"""Figure: DNA features vs taxonomy for unseen families, E2 (5-mers) and E2b (BarcodeMAE+), 95% family-bootstrap intervals."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from forest import D, forest

e2 = json.loads((D / "e2_results.json").read_text())
e2b = json.loads((D / "e2b_results.json").read_text())
k = 1000
row = lambda label, v: (label, k * v["delta_ll_per_sample"], *(k * x for x in v["ci"]))
perm = lambda label, vals: [(f"{label} {i + 1}", k * v, k * v, k * v) for i, v in enumerate(vals)]
rows = [("5-mer features (E2)",), row("DNA minus taxonomy", e2["dna_vs_taxonomy"]), *perm("Permuted", e2["permuted_dna_vs_taxonomy"]),
        ("BarcodeMAE+ embeddings (E2b)",), row("Embedding minus taxonomy", e2b["embedding_vs_taxonomy"]),
        row("Embedding plus taxonomy minus taxonomy", e2b["both_vs_taxonomy"]), *perm("Permuted", e2b["permuted_vs_taxonomy"])]
forest(rows, "Held-out log-likelihood per 1,000 samples", "fig_embeddings",
       f"Predicting where unseen fungal families occur ({e2b['otus']:,} OTUs)")
