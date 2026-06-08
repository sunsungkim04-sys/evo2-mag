#!/usr/bin/env python3
"""A4: Evo2 + DNABERT-S concat → joint PCA → Method C."""
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO
from sklearn.decomposition import PCA
from sklearn.metrics.pairwise import cosine_distances
from sklearn.preprocessing import StandardScaler, normalize
import re

RESULTS = Path.home() / "results"
DNAB = RESULTS / "dnaberts"
FP_ANA = RESULTS / "fp_analysis"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

e_emb = np.load(RESULTS / "contig_embeddings.npz")["embeddings"]
e_names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
d_emb = np.load(DNAB / "dnaberts_embeddings.npz")["embeddings"]
d_names = Path(DNAB / "dnaberts_contig_names.txt").read_text().splitlines()
assert e_names == d_names
n2i = {n:i for i,n in enumerate(e_names)}
print(f"Evo2 {e_emb.shape}, DNABERT-S {d_emb.shape}")

# L2-normalize each then concat — puts both on unit sphere before combining
e_n = normalize(e_emb, axis=1).astype(np.float32)
d_n = normalize(d_emb, axis=1).astype(np.float32)
concat = np.concatenate([e_n, d_n], axis=1)
print(f"Concat: {concat.shape}")

# Joint PCA to various dims
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
gold = dict(zip(val.bin_name, val.true_chimera.astype(bool)))
bin_contigs = {}
for sd in sorted(RESULTS.glob("baseline_sample*/results/bins")):
    for fa in sd.glob("*.fa"):
        bin_contigs[fa.stem] = [r.id.split()[0] for r in SeqIO.parse(str(fa), "fasta")]

def method_c(emb, within_sample=False):
    bin_names = sorted(bin_contigs.keys())
    bin_to_col = {b:i for i,b in enumerate(bin_names)}
    bin_emb_indices = {}
    centroids = np.zeros((len(bin_names), emb.shape[1]), dtype=np.float32)
    for b in bin_names:
        idxs = [n2i[c] for c in bin_contigs[b] if c in n2i]
        bin_emb_indices[b] = idxs
        if idxs: centroids[bin_to_col[b]] = emb[idxs].mean(axis=0)

    all_idx = sorted({i for idxs in bin_emb_indices.values() for i in idxs})
    idx_to_row = {o:r for r,o in enumerate(all_idx)}
    dist_mat = cosine_distances(emb[all_idx], centroids)

    sample_to_cols = {}
    for b in bin_names:
        sample_to_cols.setdefault(sample_of(b), []).append(bin_to_col[b])

    bin_max = {}
    for bn in bin_names:
        own_col = bin_to_col[bn]
        if within_sample:
            others = [c for c in sample_to_cols[sample_of(bn)] if c != own_col]
        else:
            others = [c for c in range(len(bin_names)) if c != own_col]
        if not others:
            bin_max[bn] = 0; continue
        max_sc = 0
        for eidx in bin_emb_indices[bn]:
            r = idx_to_row[eidx]
            d_own = dist_mat[r, own_col]
            d_other = dist_mat[r, others].min()
            sc = d_own / d_other if d_other > 1e-10 else float("inf")
            if sc > max_sc: max_sc = sc
        bin_max[bn] = max_sc
    return bin_max

def best_f1(scores_dict, label):
    names = sorted(scores_dict.keys())
    scores = np.array([scores_dict[b] for b in names])
    y = np.array([gold.get(b, False) for b in names]).astype(bool)
    best = {"f1": 0}
    for thr in sorted(set(np.round(scores, 4))):
        pred = scores > thr
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
        f1 = 2*p*r/(p+r) if p+r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "p": p, "r": r, "f1": f1}
    if "thr" not in best: best["thr"] = 0
    print(f"  {label:<40s} thr={best.get('thr',0):.3f}  TP={best.get('tp',0)} FP={best.get('fp',0)} "
          f"P={best.get('p',0):.3f} R={best.get('r',0):.3f} F1={best.get('f1',0):.4f}")

print("\n=== Joint Evo2+DNABERT-S feature-level combination ===")
# Baselines
sc_e = method_c(e_n)
best_f1(sc_e, "Evo2 alone (L2-norm, CS)")
sc_d = method_c(d_n)
best_f1(sc_d, "DNABERT-S alone (L2-norm, CS)")

# Concat (unweighted)
sc_cat = method_c(concat)
best_f1(sc_cat, "Concat (unweighted, CS)")

# Concat + PCA
for d in [100, 200, 500]:
    pca = PCA(n_components=d)
    X_p = pca.fit_transform(concat).astype(np.float32)
    sc = method_c(X_p)
    best_f1(sc, f"Concat + PCA({d}d) CS")

# Weighted: DNABERT-S x 5 (since it's the better single model)
weighted = np.concatenate([e_n, d_n*5], axis=1)
sc_w = method_c(weighted)
best_f1(sc_w, "Concat (weighted DNABERT-S×5, CS)")

# Within-sample
sc_cat_ws = method_c(concat, within_sample=True)
best_f1(sc_cat_ws, "Concat (WS)")

# PCA-whiten on concat
pca = PCA(n_components=100, whiten=True)
X_w = pca.fit_transform(concat).astype(np.float32)
sc_pw = method_c(X_w)
best_f1(sc_pw, "Concat + PCA-whiten(100d) CS")

print("\n=== Reference ===")
print("  Evo2 CS (zero-shot, 4096d): F1 0.487")
print("  DNABERT-S CS: F1 0.613")
print("  Ensemble (union, tuned): F1 0.655")
