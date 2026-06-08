#!/usr/bin/env python3
"""Try to improve Evo2 chimera detection with post-hoc embedding transformations.

Evo2 base: F1 0.486 (thr=10.19, TP=27 FP=52)
DNABERT-S: F1 0.613 (TP=19 FP=11)

Test: can PCA / Mahalanobis / medoid / etc. close the gap?"""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from Bio import SeqIO
from sklearn.metrics.pairwise import cosine_distances, euclidean_distances
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler, normalize

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

def best_f1(scores, y_dict, bin_names):
    y = np.array([y_dict.get(b, False) for b in bin_names]).astype(bool)
    best = {"f1": 0}
    for thr in sorted(set(np.round(scores, 4))):
        pred = scores > thr
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
        f1 = 2*p*r/(p+r) if p+r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "p": p, "r": r, "f1": f1}
    return best

def method_c(emb, n2i, bin_contigs, bin_names, coverage_enough, dist_fn="cosine",
             within_sample=False, use_medoid=False):
    """Compute Method C (max outlier_score per bin) with a given distance + centroid strategy."""
    bin_to_col = {b: i for i, b in enumerate(bin_names)}
    bin_emb_indices = {}
    centroids = np.zeros((len(bin_names), emb.shape[1]), dtype=np.float32)
    for b in bin_names:
        idxs = [n2i[c] for c in bin_contigs[b] if c in n2i]
        bin_emb_indices[b] = idxs
        if not idxs: continue
        E = emb[idxs]
        if use_medoid and len(E) >= 2:
            # medoid = point with minimum summed distance to other points
            if dist_fn == "cosine":
                D = cosine_distances(E, E)
            else:
                D = euclidean_distances(E, E)
            medoid_idx = D.sum(axis=1).argmin()
            centroids[bin_to_col[b]] = E[medoid_idx]
        else:
            centroids[bin_to_col[b]] = E.mean(axis=0)

    sample_to_cols = {}
    for b in bin_names:
        sample_to_cols.setdefault(sample_of(b), []).append(bin_to_col[b])

    all_idx = sorted({i for idxs in bin_emb_indices.values() for i in idxs})
    idx_to_row = {o: r for r, o in enumerate(all_idx)}
    if dist_fn == "cosine":
        dist_mat = cosine_distances(emb[all_idx], centroids)
    else:
        dist_mat = euclidean_distances(emb[all_idx], centroids)

    bin_max_score = {}
    for bn in bin_names:
        own_col = bin_to_col[bn]
        if within_sample:
            others = [c for c in sample_to_cols[sample_of(bn)] if c != own_col]
        else:
            others = [c for c in range(len(bin_names)) if c != own_col]
        if not others:
            bin_max_score[bn] = 0
            continue
        max_sc = 0
        for eidx in bin_emb_indices[bn]:
            r = idx_to_row[eidx]
            d_own = dist_mat[r, own_col]
            d_other = dist_mat[r, others].min()
            if d_other < 1e-10:
                sc = float("inf")
            else:
                sc = float(d_own / d_other)
            if sc > max_sc:
                max_sc = sc
        bin_max_score[bn] = max_sc
    return bin_max_score

def main():
    # Load Evo2 embeddings
    data = np.load(RESULTS / "contig_embeddings.npz")
    emb = data["embeddings"]
    names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
    n2i = {n: i for i, n in enumerate(names)}
    print(f"Evo2 embeddings: {emb.shape}")

    # Load bin structure + gold
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    gold = dict(zip(val.bin_name, val.true_chimera.astype(bool)))

    bin_contigs = {}
    for sample_dir in sorted(RESULTS.glob("baseline_sample*/results/bins")):
        for fa in sample_dir.glob("*.fa"):
            bn = fa.stem
            bin_contigs[bn] = [r.id.split()[0] for r in SeqIO.parse(str(fa), "fasta")]
    bin_names = sorted(bin_contigs.keys())
    print(f"Bins: {len(bin_names)}")

    experiments = []

    # ========= Baseline =========
    s = method_c(emb, n2i, bin_contigs, bin_names, None)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Baseline (4096d cosine, mean centroid)", b))

    # ========= PCA at various dims =========
    for d in [50, 100, 200, 500]:
        valid_idx = [i for i in range(len(names)) if any(names[i] in bin_contigs[b] for b in bin_names)]
        # Actually simpler: fit PCA on all embeddings
        pca = PCA(n_components=d)
        emb_pca = pca.fit_transform(emb).astype(np.float32)
        s = method_c(emb_pca, n2i, bin_contigs, bin_names, None)
        arr = np.array([s[bn] for bn in bin_names])
        b = best_f1(arr, gold, bin_names)
        experiments.append((f"PCA({d}d, cosine, mean)", b))

    # ========= L2-normalize first then mean centroid =========
    emb_n = normalize(emb, axis=1)
    s = method_c(emb_n, n2i, bin_contigs, bin_names, None)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("L2-norm + cosine + mean", b))

    # ========= PCA + L2-norm =========
    pca = PCA(n_components=100)
    emb_pca = normalize(pca.fit_transform(emb), axis=1).astype(np.float32)
    s = method_c(emb_pca, n2i, bin_contigs, bin_names, None)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("PCA(100d) + L2-norm + cosine", b))

    # ========= StandardScaler (whitening-ish) + cosine =========
    scaler = StandardScaler()
    emb_z = scaler.fit_transform(emb).astype(np.float32)
    s = method_c(emb_z, n2i, bin_contigs, bin_names, None)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Z-score + cosine + mean", b))

    # ========= Whitening via PCA (PCA + StandardScaler in reduced dim) =========
    pca = PCA(n_components=100, whiten=True)  # PCA whitening
    emb_w = pca.fit_transform(emb).astype(np.float32)
    s = method_c(emb_w, n2i, bin_contigs, bin_names, None)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("PCA-whiten(100d) + cosine + mean", b))

    # ========= Medoid centroid =========
    s = method_c(emb, n2i, bin_contigs, bin_names, None, use_medoid=True)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Medoid centroid (4096d cosine)", b))

    # ========= PCA + Medoid =========
    pca = PCA(n_components=100)
    emb_pca = pca.fit_transform(emb).astype(np.float32)
    s = method_c(emb_pca, n2i, bin_contigs, bin_names, None, use_medoid=True)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("PCA(100d) + Medoid", b))

    # ========= Euclidean (not cosine) =========
    s = method_c(emb_n, n2i, bin_contigs, bin_names, None, dist_fn="euclidean")
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("L2-norm + Euclidean", b))

    # ========= Within-sample + PCA =========
    pca = PCA(n_components=100)
    emb_pca = pca.fit_transform(emb).astype(np.float32)
    s = method_c(emb_pca, n2i, bin_contigs, bin_names, None, within_sample=True)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Within-sample + PCA(100d)", b))

    # ========= Within-sample + PCA-whiten =========
    pca = PCA(n_components=100, whiten=True)
    emb_w = pca.fit_transform(emb).astype(np.float32)
    s = method_c(emb_w, n2i, bin_contigs, bin_names, None, within_sample=True)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Within-sample + PCA-whiten(100d)", b))

    # ========= Within-sample + medoid + PCA =========
    pca = PCA(n_components=100)
    emb_pca = pca.fit_transform(emb).astype(np.float32)
    s = method_c(emb_pca, n2i, bin_contigs, bin_names, None, within_sample=True, use_medoid=True)
    arr = np.array([s[b] for b in bin_names])
    b = best_f1(arr, gold, bin_names)
    experiments.append(("Within-sample + PCA(100d) + Medoid", b))

    # Print sorted by F1
    print("\n" + "="*80)
    print(f"{'Method':<50s} {'thr':>8s} {'TP':>4s} {'FP':>4s} {'P':>6s} {'R':>6s} {'F1':>7s}")
    print("="*80)
    for name, b in sorted(experiments, key=lambda x: -x[1]["f1"]):
        print(f"{name:<50s} {b['thr']:>8.3f} {b['tp']:>4d} {b['fp']:>4d} "
              f"{b['p']:>6.3f} {b['r']:>6.3f} {b['f1']:>7.4f}")

    print("\n=== References ===")
    print(f"{'DNABERT-S CS (best)':<50s} {1.568:>8.3f} {19:>4d} {11:>4d} {0.633:>6.3f} {0.594:>6.3f} {0.6129:>7.4f}")

if __name__ == "__main__":
    main()
