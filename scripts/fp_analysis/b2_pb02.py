#!/usr/bin/env python3
"""B2 v2: PB-02 vs 18 Cupriavidus/Ralstonia references.
DNABERT-S embedding on sliding windows → find PB-02-unique regions → PBAT candidates.
"""
import os, sys, time, pickle
import numpy as np
import torch
from pathlib import Path
from Bio import SeqIO

PB02 = Path.home() / "PB-02-genome-report"
OUT = PB02 / "dnaberts_analysis"
OUT.mkdir(exist_ok=True)

# Load DNABERT-S
from transformers import AutoTokenizer, AutoModel
MODEL = "zhihan1996/DNABERT-S"
print(f"Loading {MODEL}")
tokenizer = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
model = AutoModel.from_pretrained(MODEL, trust_remote_code=True)
model.eval()
device = torch.device("cpu")
model.to(device)
print("Model loaded on CPU")

def embed_seq(seq, max_tokens=512):
    """Mean-pool DNABERT-S last-hidden-state over a sequence (chunked if needed)."""
    # DNABERT-S uses 6mer tokenization; max context 512 tokens = ~3000 bp
    chunk_size = 3000
    chunks = [seq[i:i+chunk_size] for i in range(0, len(seq), chunk_size)]
    embs = []
    for ch in chunks:
        if len(ch) < 50: continue
        try:
            inputs = tokenizer(ch, return_tensors="pt", truncation=True, max_length=max_tokens)
            inputs = {k: v.to(device) for k, v in inputs.items()}
            with torch.no_grad():
                out = model(**inputs)
            hidden = out.last_hidden_state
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

def embed_genome_windows(fa_path, window=10000, step=5000):
    """Sliding window embeddings across a whole genome/assembly."""
    t0 = time.time()
    windows = []
    contig_lens = {}
    for rec in SeqIO.parse(str(fa_path), "fasta"):
        seq = str(rec.seq).upper()
        contig_lens[rec.id] = len(seq)
        if len(seq) < window:
            emb = embed_seq(seq)
            if emb is not None:
                windows.append({"contig": rec.id, "start": 0, "end": len(seq), "emb": emb})
            continue
        for start in range(0, len(seq) - window + 1, step):
            end = start + window
            emb = embed_seq(seq[start:end])
            if emb is None: continue
            windows.append({"contig": rec.id, "start": start, "end": end, "emb": emb})
    dt = time.time() - t0
    print(f"  {Path(fa_path).name}: {len(windows)} windows, {sum(contig_lens.values())/1e6:.2f} Mbp, {dt:.0f}s")
    return windows, contig_lens

# Collect genomes
pb02_path = PB02 / "results/prokka/PB-02/PB-02.fna"
prokka_dir = PB02 / "results/prokka"
# Prioritize closer relatives first
genome_order = [
    "PB-02",
    "C_pinatubonensis_LMG23994",
    "C_necator_ATCC43291",
    "C_nantongensis_X1",
    "C_basilensis_DSM11853",
    "C_oxalaticus_Ox1",
    "C_metallidurans_CH34",
    "C_taiwanensis_LMG19424",
    "C_campinensis_LMG19282",
    "C_pauculus_CCUG12507",
]

print(f"\n=== Embedding {len(genome_order)} genomes (sliding 10kb window, 5kb step) ===")
all_results = {}
for name in genome_order:
    fa = prokka_dir / name / f"{name}.fna"
    if not fa.exists():
        print(f"  MISSING: {fa}")
        continue
    windows, contig_lens = embed_genome_windows(fa)
    all_results[name] = {"windows": windows, "contig_lens": contig_lens}

# Save
with open(OUT / "genome_embeddings.pkl", "wb") as f:
    pickle.dump(all_results, f)
print(f"\n=> Saved {OUT}/genome_embeddings.pkl (genomes: {len(all_results)})")
print(f"Total windows across all genomes: {sum(len(v['windows']) for v in all_results.values())}")
