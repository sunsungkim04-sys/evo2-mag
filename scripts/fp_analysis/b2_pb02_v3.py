#!/usr/bin/env python3
"""B2 v3 (lean): PB-02 + 3 closest Cupriavidus refs, non-overlapping 30kb windows.
Unbuffered output + frequent progress logging.
"""
import os, sys, time, pickle
import numpy as np
import torch
from pathlib import Path
from Bio import SeqIO

sys.stdout.reconfigure(line_buffering=True)

PB02 = Path.home() / "PB-02-genome-report"
OUT = PB02 / "dnaberts_analysis"
OUT.mkdir(exist_ok=True)

from transformers import AutoTokenizer, AutoModel
MODEL = "zhihan1996/DNABERT-S"
print(f"[{time.strftime('%H:%M:%S')}] Loading {MODEL}", flush=True)
tokenizer = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
model = AutoModel.from_pretrained(MODEL, trust_remote_code=True)
model.eval()
device = torch.device("cpu")
model.to(device)
print(f"[{time.strftime('%H:%M:%S')}] Model loaded on CPU", flush=True)

def embed_seq(seq):
    """DNABERT-S on sequence (chunk if >3kb)."""
    chunk_size = 3000
    chunks = [seq[i:i+chunk_size] for i in range(0, len(seq), chunk_size)]
    embs = []
    for ch in chunks:
        if len(ch) < 50: continue
        try:
            inputs = tokenizer(ch, return_tensors="pt", truncation=True, max_length=512)
            with torch.no_grad():
                out = model(**inputs)
            # DNABERT-S returns tuple; first element is last_hidden_state
            hidden = out[0] if isinstance(out, tuple) else out.last_hidden_state
            attn = inputs.get("attention_mask")
            if attn is not None:
                mask = attn.unsqueeze(-1).float()
                pooled = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1)
            else:
                pooled = hidden.mean(dim=1)
            embs.append(pooled.squeeze(0).cpu().numpy())
        except Exception:
            continue
    if not embs: return None
    return np.mean(embs, axis=0)

def embed_genome(fa_path, window=30000, step=30000):
    t0 = time.time()
    rows = []
    n_seq = 0
    for rec in SeqIO.parse(str(fa_path), "fasta"):
        n_seq += 1
        seq = str(rec.seq).upper()
        if len(seq) < window:
            continue
        for start in range(0, len(seq) - window + 1, step):
            end = start + window
            emb = embed_seq(seq[start:end])
            if emb is None: continue
            rows.append((rec.id, start, end, emb))
    print(f"    → {len(rows)} windows from {n_seq} contigs, {time.time()-t0:.0f}s", flush=True)
    return rows

# Just PB-02 + 3 closest Cupriavidus refs (from orthoANI) + 1 outgroup
prokka_dir = PB02 / "results/prokka"
genomes = [
    "PB-02",
    "C_pinatubonensis_LMG23994",
    "C_necator_ATCC43291",
    "C_nantongensis_X1",
]
print(f"[{time.strftime('%H:%M:%S')}] Embedding {len(genomes)} genomes", flush=True)

all_rows = {}
t_start = time.time()
for g in genomes:
    fa = prokka_dir / g / f"{g}.fna"
    if not fa.exists():
        print(f"  MISSING: {fa}", flush=True)
        continue
    print(f"[{time.strftime('%H:%M:%S')}] {g} ({fa.stat().st_size/1e6:.1f} Mb)", flush=True)
    rows = embed_genome(fa)
    all_rows[g] = rows
    # save after EACH genome
    with open(OUT / "genome_embeddings_v3.pkl", "wb") as f:
        pickle.dump(all_rows, f)
    print(f"    cumulative elapsed: {(time.time()-t_start)/60:.1f} min", flush=True)

print(f"\n[{time.strftime('%H:%M:%S')}] Done. Total {sum(len(r) for r in all_rows.values())} windows", flush=True)
