#!/usr/bin/env python3
"""A3: Linear probe on Evo2 / DNABERT-S / concat embeddings.
Task: predict chimera (bin-level) or species (contig-level) from frozen embeddings.
"""
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import precision_recall_fscore_support
import re

RESULTS = Path.home() / "results"
DNAB = RESULTS / "dnaberts"

# Load embeddings
e_emb = np.load(RESULTS / "contig_embeddings.npz")["embeddings"]
e_names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
d_emb = np.load(DNAB / "dnaberts_embeddings.npz")["embeddings"]
d_names = Path(DNAB / "dnaberts_contig_names.txt").read_text().splitlines()
assert e_names == d_names, "Name mismatch between Evo2 and DNABERT-S"
n2i = {n:i for i,n in enumerate(e_names)}
print(f"Evo2: {e_emb.shape}, DNABERT-S: {d_emb.shape}")

# Bin contigs
bin_contigs = {}
for sample_dir in sorted(RESULTS.glob("baseline_sample*/results/bins")):
    for fa in sample_dir.glob("*.fa"):
        bin_contigs[fa.stem] = [r.id.split()[0] for r in SeqIO.parse(str(fa), "fasta")]

val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
gold = dict(zip(val.bin_name, val.true_chimera.astype(bool)))
bin_names = sorted(bin_contigs.keys())

# Per-bin features: mean+std pooled embeddings
def bin_features(emb_matrix, bin_name):
    idxs = [n2i[c] for c in bin_contigs[bin_name] if c in n2i]
    if not idxs: return None
    E = emb_matrix[idxs]
    feats = np.concatenate([E.mean(axis=0), E.std(axis=0), E.max(axis=0), E.min(axis=0)])
    return feats.astype(np.float32)

print("\nBuilding per-bin features (mean+std+max+min)...")
X_e = []; X_d = []; X_cat = []; y = []
for bn in bin_names:
    fe = bin_features(e_emb, bn)
    fd = bin_features(d_emb, bn)
    if fe is None or fd is None: continue
    X_e.append(fe); X_d.append(fd); X_cat.append(np.concatenate([fe, fd]))
    y.append(gold.get(bn, False))
X_e = np.array(X_e); X_d = np.array(X_d); X_cat = np.array(X_cat)
y = np.array(y).astype(bool)
print(f"Features: Evo2 {X_e.shape}, DNABERT-S {X_d.shape}, Concat {X_cat.shape}")
print(f"Labels: {y.sum()} chimeras / {len(y)} bins")

# 5-fold CV evaluation
def eval_cv(X, label, model_cls="lr"):
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    f1s, ps, rs = [], [], []
    for train_idx, test_idx in skf.split(X, y):
        if model_cls == "lr":
            model = LogisticRegression(max_iter=5000, class_weight="balanced", C=0.01)
        elif model_cls == "mlp":
            model = MLPClassifier(hidden_layer_sizes=(256,), max_iter=500, random_state=42)
        model.fit(X[train_idx], y[train_idx])
        yp = model.predict(X[test_idx])
        p, r, f1, _ = precision_recall_fscore_support(y[test_idx], yp, average="binary", zero_division=0)
        f1s.append(f1); ps.append(p); rs.append(r)
    return np.mean(ps), np.mean(rs), np.mean(f1s), np.std(f1s)

print("\n=== 5-fold CV results (probe = LR) ===")
print(f"{'Probe':<35s} {'P':>7s} {'R':>7s} {'F1':>7s} {'F1 std':>7s}")
for X, name in [(X_e, "Evo2 (16384d)"), (X_d, "DNABERT-S (3072d)"), (X_cat, "Concat (19456d)")]:
    p,r,f1,s = eval_cv(X, name, "lr")
    print(f"  LR-{name:<31s} {p:>7.3f} {r:>7.3f} {f1:>7.3f} {s:>7.3f}")

# Also try MLP
print("\n=== 5-fold CV results (probe = MLP 256h) ===")
for X, name in [(X_e, "Evo2 (16384d)"), (X_d, "DNABERT-S (3072d)"), (X_cat, "Concat (19456d)")]:
    p,r,f1,s = eval_cv(X, name, "mlp")
    print(f"  MLP-{name:<30s} {p:>7.3f} {r:>7.3f} {f1:>7.3f} {s:>7.3f}")

print("\n=== Reference (zero-shot Method C) ===")
print("  Evo2 CS (zero-shot):  F1 ≈ 0.487")
print("  DNABERT-S CS:         F1 ≈ 0.613")
print("  Ensemble (union):     F1 ≈ 0.655")
