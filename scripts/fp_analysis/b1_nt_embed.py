#!/usr/bin/env python3
"""B1: Third DNA FM - Nucleotide Transformer (InstaDeep) 50M or HyenaDNA.
CPU-friendly variant; embed 42,320 CAMI2 contigs."""
import os, sys, time
import numpy as np
import torch
from pathlib import Path
from Bio import SeqIO

RESULTS = Path.home() / "results"
OUT_DIR = RESULTS / "nucl_trans"
OUT_DIR.mkdir(exist_ok=True)

# Try Nucleotide Transformer 50M (multi-species) - smaller, CPU-feasible
# Available: InstaDeepAI/nucleotide-transformer-v2-50m-multi-species
MODEL = "InstaDeepAI/nucleotide-transformer-v2-50m-multi-species"
print(f"Model: {MODEL}")

from transformers import AutoTokenizer, AutoModelForMaskedLM, AutoModel
tokenizer = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
print("tokenizer loaded")
# Use base model for embeddings
try:
    model = AutoModel.from_pretrained(MODEL, trust_remote_code=True)
except Exception:
    model = AutoModelForMaskedLM.from_pretrained(MODEL, trust_remote_code=True)
    # Extract base
    model = model.esm if hasattr(model, "esm") else model
model.eval()
device = torch.device("cpu")
model.to(device)
print("model loaded")

# Load contig names in same order as Evo2 npz
names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
print(f"Contigs to embed: {len(names)}")

# We need FASTA per contig. Use the bin FASTAs collected
contig_seqs = {}
for sample_dir in sorted(RESULTS.glob("baseline_sample*/results/bins")):
    for fa in sample_dir.glob("*.fa"):
        for rec in SeqIO.parse(str(fa), "fasta"):
            cid = rec.id.split()[0]
            if cid not in contig_seqs:
                contig_seqs[cid] = str(rec.seq)
print(f"Sequences loaded: {len(contig_seqs)}")

# NT has context ~2048 tokens (6mer tokenization → ~12,288 bp). For longer contigs,
# chunk and mean-pool.
MAX_TOKENS = 1000  # ~6000 bp per chunk (safer for CPU)
HIDDEN_DIM = 512  # NT 50M

def embed_seq(seq, tokenizer, model, device):
    """Tokenize → encode → mean-pool last hidden state."""
    # Chunk into ~6000-bp pieces
    chunk_size = 6000
    chunks = [seq[i:i+chunk_size] for i in range(0, len(seq), chunk_size)]
    chunk_embs = []
    for ch in chunks:
        if len(ch) < 50: continue  # skip tiny
        try:
            inputs = tokenizer(ch, return_tensors="pt", truncation=True, max_length=MAX_TOKENS)
            inputs = {k: v.to(device) for k, v in inputs.items()}
            with torch.no_grad():
                out = model(**inputs, output_hidden_states=True)
            # Use last hidden state mean over tokens (excluding special tokens)
            hidden = out.last_hidden_state if hasattr(out, "last_hidden_state") else out.hidden_states[-1]
            attn = inputs.get("attention_mask")
            if attn is not None:
                mask = attn.unsqueeze(-1).float()
                pooled = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1)
            else:
                pooled = hidden.mean(dim=1)
            chunk_embs.append(pooled.squeeze(0).cpu().numpy())
        except Exception as e:
            continue
    if not chunk_embs: return None
    return np.mean(chunk_embs, axis=0)

t0 = time.time()
all_emb = np.zeros((len(names), HIDDEN_DIM), dtype=np.float32)
n_done = 0
for i, cname in enumerate(names):
    if cname not in contig_seqs:
        continue
    emb = embed_seq(contig_seqs[cname], tokenizer, model, device)
    if emb is None: continue
    if emb.shape[0] != HIDDEN_DIM:
        # Adjust if model dim differs
        HIDDEN_DIM = emb.shape[0]
        if all_emb.shape[1] != HIDDEN_DIM:
            all_emb = np.zeros((len(names), HIDDEN_DIM), dtype=np.float32)
    all_emb[i] = emb
    n_done += 1
    if (i+1) % 500 == 0:
        dt = time.time() - t0
        rate = n_done / dt
        eta = (len(names) - i - 1) / rate if rate > 0 else 0
        print(f"  [{i+1}/{len(names)}]  {dt:.0f}s elapsed  rate {rate:.1f}/s  ETA {eta/60:.1f}min")

np.savez_compressed(OUT_DIR / "nt_embeddings.npz", embeddings=all_emb)
(OUT_DIR / "nt_contig_names.txt").write_text("\n".join(names))
print(f"\nDone. Written to {OUT_DIR}/nt_embeddings.npz, shape {all_emb.shape}, non-zero rows {int((all_emb.sum(axis=1) != 0).sum())}")
