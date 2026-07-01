#!/usr/bin/env python3
"""D6331 bin contigs DNABERT-S 임베딩 (CAMI2 파이프라인 parity).
bin .fa에서 직접 읽어 (bin, contig, seq) → 768d 임베딩, chunk+length-weighted avg.
출력: d6331_dnaberts_emb.npz (embeddings, names, bins)
"""
import glob, os, time
import numpy as np
import torch
from Bio import SeqIO
from transformers import AutoTokenizer, AutoModel

BIN_DIR = os.path.expanduser("~/evo2-mag/results/D6331_mmlong2/results/bins")
OUT = os.path.expanduser("~/evo2-mag/results/D6331_label/d6331_dnaberts_emb.npz")
MODEL = "zhihan1996/DNABERT-S"
MAX_TOKENS = 500
MAX_BP = 2000

print("[1] DNABERT-S 로딩...")
tok = AutoTokenizer.from_pretrained(MODEL, trust_remote_code=True)
model = AutoModel.from_pretrained(MODEL, trust_remote_code=True)
model.eval()
dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = model.to(dev)
print(f"  device={dev}")

def embed_single(seq):
    inp = tok(seq, return_tensors="pt", padding=False, truncation=True, max_length=MAX_TOKENS)
    inp = {k: v.to(dev) for k, v in inp.items()}
    with torch.no_grad():
        out = model(**inp)
    hid = out.last_hidden_state if hasattr(out, "last_hidden_state") else out[0]
    mask = inp["attention_mask"].unsqueeze(-1).float()
    return ((hid * mask).sum(1) / mask.sum(1)).cpu().numpy()[0]

def embed_contig(seq):
    if len(seq) <= MAX_BP:
        return embed_single(seq)
    chunks = [seq[i:i+MAX_BP] for i in range(0, len(seq), MAX_BP)]
    embs = [embed_single(c) for c in chunks]
    w = np.array([len(c) for c in chunks], dtype=np.float32); w /= w.sum()
    return np.average(embs, axis=0, weights=w)

names, bins, embs = [], [], []
fa_files = sorted(glob.glob(os.path.join(BIN_DIR, "*.fa")))
print(f"[2] {len(fa_files)} bins 임베딩")
t0 = time.time()
for fa in fa_files:
    bn = os.path.basename(fa).replace(".fa", "")
    for rec in SeqIO.parse(fa, "fasta"):
        e = embed_contig(str(rec.seq))
        names.append(rec.id); bins.append(bn); embs.append(e)
    print(f"  {bn}: {sum(1 for b in bins if b==bn)} contigs ({time.time()-t0:.0f}s)")

embs = np.vstack(embs)
np.savez_compressed(OUT, embeddings=embs, names=np.array(names), bins=np.array(bins))
print(f"[3] 저장: {OUT}  shape={embs.shape}, {len(set(bins))} bins, {time.time()-t0:.0f}s")
