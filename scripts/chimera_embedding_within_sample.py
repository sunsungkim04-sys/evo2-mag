#!/usr/bin/env python3
"""Within-sample variant of chimera_embedding_dist.py.

Key change: when computing nearest_other_bin, restrict candidates to bins
in the SAME sample only. This eliminates cross-sample same-species artifacts
(where a contig is "closer" to the same species in another sample).
"""
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import cosine_distances
from sklearn.metrics import precision_recall_fscore_support
from Bio import SeqIO

RESULTS = Path.home() / "results"
OUT = RESULTS

def sample_of(bin_name: str) -> str:
    m = re.match(r"(baseline_sample\d+)", bin_name)
    return m.group(1) if m else bin_name

def main():
    # Load embeddings
    data = np.load(RESULTS / "contig_embeddings.npz")
    emb = data["embeddings"]
    names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
    name_to_idx = {n: i for i, n in enumerate(names)}
    print(f"Embeddings: {emb.shape}, names: {len(names)}")

    # Load gold standard (for true_chimera labels)
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    gold = dict(zip(val.bin_name, val.true_chimera))
    print(f"Gold labels: {len(gold)} bins")

    # Build bin → [contig names] from baseline bin FASTAs
    bin_contigs = {}
    for sample_dir in sorted((RESULTS).glob("baseline_sample*/results/bins")):
        for fa in sample_dir.glob("*.fa"):
            bn = fa.stem
            cs = [rec.id.split()[0] for rec in SeqIO.parse(str(fa), "fasta")]
            bin_contigs[bn] = cs
    print(f"Bins loaded: {len(bin_contigs)}")

    # Build centroids
    bin_names = sorted(bin_contigs.keys())
    bin_to_col = {b: i for i, b in enumerate(bin_names)}
    bin_emb_indices = {}
    centroids = np.zeros((len(bin_names), emb.shape[1]), dtype=np.float32)
    coverage = {}
    for b in bin_names:
        idxs = [name_to_idx[c] for c in bin_contigs[b] if c in name_to_idx]
        bin_emb_indices[b] = idxs
        coverage[b] = len(idxs) / max(1, len(bin_contigs[b]))
        if idxs:
            centroids[bin_to_col[b]] = emb[idxs].mean(axis=0)

    # Group bins by sample
    sample_to_cols = {}
    for b in bin_names:
        s = sample_of(b)
        sample_to_cols.setdefault(s, []).append(bin_to_col[b])
    print(f"Samples: {len(sample_to_cols)}")
    print(f"Bins per sample (min/median/max): "
          f"{min(len(v) for v in sample_to_cols.values())}/"
          f"{int(np.median([len(v) for v in sample_to_cols.values()]))}/"
          f"{max(len(v) for v in sample_to_cols.values())}")

    # Compute distances
    all_idx = sorted({i for idxs in bin_emb_indices.values() for i in idxs})
    idx_to_row = {o: r for r, o in enumerate(all_idx)}
    print(f"Computing cosine_distances: ({len(all_idx)}, {emb.shape[1]}) × "
          f"({len(bin_names)}, {emb.shape[1]})")
    dist_mat = cosine_distances(emb[all_idx], centroids)

    # Per-contig outlier_score with within-sample restriction
    rows = []
    n_single = 0
    for bn in bin_names:
        own_col = bin_to_col[bn]
        s = sample_of(bn)
        other_cols = [c for c in sample_to_cols[s] if c != own_col]
        if not other_cols:
            n_single += 1
            continue  # only 1 bin in this sample, no "other" to compare

        for eidx in bin_emb_indices[bn]:
            row = idx_to_row[eidx]
            d_own = float(dist_mat[row, own_col])
            other_d = dist_mat[row, other_cols]
            pos = int(other_d.argmin())
            d_other = float(other_d[pos])
            other_bn = bin_names[other_cols[pos]]
            if d_other < 1e-10:
                score = float("inf")
            else:
                score = d_own / d_other
            rows.append({
                "bin_name": bn, "contig_name": names[eidx],
                "d_own": d_own, "d_nearest_other": d_other,
                "nearest_other_bin": other_bn, "outlier_score": score,
            })
    print(f"Bins skipped (only bin in sample): {n_single}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "chimera_embedding_contigs_ws.tsv", sep="\t", index=False)
    print(f"Per-contig rows: {len(df)}")

    # Per-bin aggregation
    bin_df = df.groupby("bin_name").agg(
        n_embedded_contigs=("contig_name", "count"),
        max_outlier_score=("outlier_score", "max"),
        mean_outlier_score=("outlier_score", "mean"),
    ).reset_index()
    bin_df["n_total_contigs"] = bin_df.bin_name.map(lambda b: len(bin_contigs[b]))
    bin_df["embedding_coverage"] = bin_df.bin_name.map(coverage)
    bin_df["true_chimera"] = bin_df.bin_name.map(gold).fillna(False).astype(bool)
    # Single-bin samples don't get scored — fill with False/0
    bin_df.to_csv(OUT / "chimera_embedding_bins_ws.tsv", sep="\t", index=False)

    # Method C threshold sweep
    print("\n=== Method C (max_outlier_score > threshold) sweep ===")
    print(f"{'thr':>8} {'TP':>4} {'FP':>4} {'FN':>4} {'TN':>4} {'P':>7} {'R':>7} {'F1':>7}")
    best = {"f1": 0}
    # Include all candidate thresholds based on max_outlier distribution
    for thr in sorted(set(np.round(bin_df.max_outlier_score.values, 4))):
        pred = bin_df.max_outlier_score > thr
        y = bin_df.true_chimera.values
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp / (tp + fp) if tp + fp else 0
        r = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * r / (p + r) if p + r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn,
                    "p": p, "r": r, "f1": f1}
    print(f"BEST: thr={best['thr']:.3f}  TP={best['tp']}  FP={best['fp']}  "
          f"FN={best['fn']}  TN={best['tn']}  P={best['p']:.4f}  R={best['r']:.4f}  F1={best['f1']:.4f}")

    # Also check original threshold 10.19
    thr = 10.1934
    pred = bin_df.max_outlier_score > thr
    y = bin_df.true_chimera.values
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp / (tp + fp) if tp + fp else 0
    r = tp / (tp + fn) if tp + fn else 0
    f1 = 2 * p * r / (p + r) if p + r else 0
    print(f"\n@original threshold 10.19: TP={tp} FP={fp} FN={fn} TN={tn} "
          f"P={p:.4f} R={r:.4f} F1={f1:.4f}")

    # Save best predictions
    bin_df["pred_method_c_ws"] = (bin_df.max_outlier_score > best["thr"])
    bin_df.to_csv(OUT / "chimera_embedding_bins_ws.tsv", sep="\t", index=False)
    print(f"\n=> chimera_embedding_bins_ws.tsv, chimera_embedding_contigs_ws.tsv written to {OUT}")

    # Summary comparison vs original Method C
    print("\n=== Comparison vs original cross-sample Method C ===")
    print(f"Original: TP=27 FP=52 P=0.3418 R=0.8438 F1=0.4865 (thr=10.19)")
    print(f"Within-sample (best): TP={best['tp']} FP={best['fp']} "
          f"P={best['p']:.4f} R={best['r']:.4f} F1={best['f1']:.4f} (thr={best['thr']:.3f})")

if __name__ == "__main__":
    main()
