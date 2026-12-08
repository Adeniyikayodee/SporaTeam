"""Frozen BarcodeMAE+ ITS embeddings for every OTU sequence.

Usage: MAE_REPO=<BarcodeMAE-plus clone> MAE_CKPT=<checkpoints/its/checkpoint_encoder.pt> python science/data/embed_barcodes.py
Writes data/science/otu_embeddings_mae.parquet and records the checkpoint SHA-256.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import pandas as pd
import torch

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "data/science"
REPO, CKPT = Path(os.environ["MAE_REPO"]), Path(os.environ["MAE_CKPT"])
sys.path.insert(0, str(REPO))
from barcodebert.datasets import build_kmer_tokenizer, representations_from_sequences  # noqa: E402
from barcodebert.io import load_pretrained_model  # noqa: E402


def main():
    o = pd.read_parquet(OUT / "otus.parquet").set_index("otu")
    o = o[o.sequence.notna()]
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model, ck = load_pretrained_model(str(CKPT), device=device)
    cfg = ck["config"]
    tok = build_kmer_tokenizer(cfg.k_mer, cfg.stride, cfg.max_len, use_cls_token=cfg.use_cls_token,
                               tokenize_n_nucleotide=getattr(cfg, "tokenize_n_nucleotide", False))
    with torch.no_grad():
        E = representations_from_sequences(o.sequence.str.upper().tolist(), model, tok, "cls", use_cls_token=cfg.use_cls_token)
    E = pd.DataFrame(E.cpu().numpy() if torch.is_tensor(E) else E, index=o.index).add_prefix("e")
    E.to_parquet(OUT / "otu_embeddings_mae.parquet")
    sha = hashlib.sha256(CKPT.read_bytes()).hexdigest()
    (OUT / "otu_embeddings_mae.json").write_text(json.dumps({"checkpoint_sha256": sha, "otus": len(E), "dim": E.shape[1]}))
    print(len(E), "OTUs,", E.shape[1], "dims, sha256", sha[:12])


if __name__ == "__main__":
    main()
