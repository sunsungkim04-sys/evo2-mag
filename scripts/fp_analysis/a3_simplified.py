#!/usr/bin/env python3
"""A3 simplified: per-bin linear probe with mean-only features, LogReg only."""
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import precision_recall_fscore_support

import sys
sys.stdout.reconfigure(line_buffering=True)

RESULTS = Path.home() / "results"
DNAB = RESULTS / "dnaberts"
OUT = RESULTS / "fp_analysis"

# Load
print("Loading embeddings...", flush=True)
e_emb = np.load(RESULTS / "contig_embeddings.npz")["embeddings"]
e_names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
d_emb = np.load(DNAB / "dnaberts_embeddings.npz")["embeddings"]
n2i = {n:i for i,n in enumerate(e_names)}

print("Loading bins...", flush=True)
bin_contigs = {}
for sample_dir in sorted(RESULTS.glob("baseline_sample*/results/bins")):
    for fa in sample_dir.glob("*.fa"):
        bin_contigs[fa.stem] = [r.id.split()[0] for r in SeqIO.parse(str(fa), "fasta")]

val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
gold = dict(zip(val.bin_name, val.true_chimera.astype(bool)))
bin_names = sorted(bin_contigs.keys())

# Per-bin: mean only
def bin_mean(emb, bn):
    idxs = [n2i[c] for c in bin_contigs[bn] if c in n2i]
    if not idxs: return None
    return emb[idxs].mean(axis=0)

X_e = []; X_d = []; X_cat = []; y = []
for bn in bin_names:
    me = bin_mean(e_emb, bn); md = bin_mean(d_emb, bn)
    if me is None or md is None: continue
    X_e.append(me); X_d.append(md); X_cat.append(np.concatenate([me, md]))
    y.append(gold.get(bn, False))
X_e = np.array(X_e, dtype=np.float32)
X_d = np.array(X_d, dtype=np.float32)
X_cat = np.array(X_cat, dtype=np.float32)
y = np.array(y).astype(bool)
print(f"Features: Evo2 {X_e.shape}, DNABERT {X_d.shape}, Concat {X_cat.shape}", flush=True)
print(f"Labels: {y.sum()} / {len(y)}", flush=True)

def eval_cv(X, label):
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    f1s, ps, rs = [], [], []
    for train_idx, test_idx in skf.split(X, y):
        m = LogisticRegression(max_iter=200, class_weight="balanced", C=0.1, solver="liblinear")
        m.fit(X[train_idx], y[train_idx])
        yp = m.predict(X[test_idx])
        p, r, f1, _ = precision_recall_fscore_support(y[test_idx], yp, average="binary", zero_division=0)
        f1s.append(f1); ps.append(p); rs.append(r)
    mp = np.mean(ps); mr = np.mean(rs); mf = np.mean(f1s); sf = np.std(f1s)
    print(f"  {label:<35s}  P={mp:.3f}  R={mr:.3f}  F1={mf:.3f} (std {sf:.3f})", flush=True)
    return mf

print("\n=== 5-fold CV (LogReg liblinear, mean-pooled features) ===", flush=True)
for X, name in [(X_e, "Evo2 (4096d, LR probe)"),
                 (X_d, "DNABERT-S (768d, LR probe)"),
                 (X_cat, "Concat (4864d, LR probe)")]:
    eval_cv(X, name)

print("\n=== Reference (zero-shot Method C) ===", flush=True)
print("  Evo2 CS (zero-shot):   F1 0.487", flush=True)
print("  DNABERT-S CS:          F1 0.613", flush=True)
print("  Ensemble (union):      F1 0.655", flush=True)
