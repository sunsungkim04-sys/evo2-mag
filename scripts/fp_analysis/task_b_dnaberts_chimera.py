#!/usr/bin/env python3
"""Task B: Run Method C (cross-sample and within-sample) on DNABERT-S embeddings.
Check if same multi-factor FP bias appears."""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from Bio import SeqIO
from sklearn.metrics.pairwise import cosine_distances

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

def main():
    # Load DNABERT-S embeddings
    data = np.load(DNAB / "dnaberts_embeddings.npz")
    emb = data["embeddings"]
    names = Path(DNAB / "dnaberts_contig_names.txt").read_text().splitlines()
    n2i = {n: i for i, n in enumerate(names)}
    print(f"DNABERT-S embeddings: {emb.shape}  (Evo2 was 42320×4096)")

    # Load gold
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    gold = dict(zip(val.bin_name, val.true_chimera))

    # Build bin → contigs
    bin_contigs = {}
    for sample_dir in sorted(RESULTS.glob("baseline_sample*/results/bins")):
        for fa in sample_dir.glob("*.fa"):
            bn = fa.stem
            cs = [r.id.split()[0] for r in SeqIO.parse(str(fa), "fasta")]
            bin_contigs[bn] = cs

    bin_names = sorted(bin_contigs.keys())
    bin_to_col = {b: i for i, b in enumerate(bin_names)}
    bin_emb_indices = {}
    centroids = np.zeros((len(bin_names), emb.shape[1]), dtype=np.float32)
    coverage = {}
    for b in bin_names:
        idxs = [n2i[c] for c in bin_contigs[b] if c in n2i]
        bin_emb_indices[b] = idxs
        coverage[b] = len(idxs) / max(1, len(bin_contigs[b]))
        if idxs:
            centroids[bin_to_col[b]] = emb[idxs].mean(axis=0)

    sample_to_cols = {}
    for b in bin_names:
        sample_to_cols.setdefault(sample_of(b), []).append(bin_to_col[b])

    # Compute distances to all centroids
    all_idx = sorted({i for idxs in bin_emb_indices.values() for i in idxs})
    idx_to_row = {o: r for r, o in enumerate(all_idx)}
    print(f"Computing cosine_distances: ({len(all_idx)}, {emb.shape[1]}) × ({len(bin_names)}, {emb.shape[1]})")
    dist_mat = cosine_distances(emb[all_idx], centroids)

    # CS + WS simultaneously
    cs_rows, ws_rows = [], []
    for bn in bin_names:
        own_col = bin_to_col[bn]
        s = sample_of(bn)
        cs_others = [c for c in range(len(bin_names)) if c != own_col]
        ws_others = [c for c in sample_to_cols[s] if c != own_col]

        for eidx in bin_emb_indices[bn]:
            r = idx_to_row[eidx]
            d_own = float(dist_mat[r, own_col])

            # CS
            od_cs = dist_mat[r, cs_others]
            pos = int(od_cs.argmin())
            d_cs = float(od_cs[pos])
            other_cs = bin_names[cs_others[pos]]
            sc_cs = d_own / d_cs if d_cs > 1e-10 else float("inf")
            cs_rows.append({"bin_name": bn, "contig_name": names[eidx],
                             "d_own": d_own, "d_other": d_cs,
                             "nearest_other_bin": other_cs, "outlier_score": sc_cs})

            # WS
            if not ws_others:
                continue
            od_ws = dist_mat[r, ws_others]
            pos = int(od_ws.argmin())
            d_ws = float(od_ws[pos])
            other_ws = bin_names[ws_others[pos]]
            sc_ws = d_own / d_ws if d_ws > 1e-10 else float("inf")
            ws_rows.append({"bin_name": bn, "contig_name": names[eidx],
                             "d_own": d_own, "d_other": d_ws,
                             "nearest_other_bin": other_ws, "outlier_score": sc_ws})

    cs_df = pd.DataFrame(cs_rows)
    ws_df = pd.DataFrame(ws_rows)
    cs_df.to_csv(DNAB / "dnaberts_chimera_cs_contigs.tsv", sep="\t", index=False)
    ws_df.to_csv(DNAB / "dnaberts_chimera_ws_contigs.tsv", sep="\t", index=False)

    # Per-bin aggregate
    def bin_agg(df, name):
        b = df.groupby("bin_name").agg(
            max_outlier_score=("outlier_score", "max"),
            mean_outlier_score=("outlier_score", "mean"),
            n_contigs=("contig_name", "count"),
        ).reset_index()
        b["true_chimera"] = b.bin_name.map(gold).fillna(False).astype(bool)
        b.to_csv(DNAB / f"dnaberts_chimera_{name}_bins.tsv", sep="\t", index=False)
        return b

    cs_bins = bin_agg(cs_df, "cs")
    ws_bins = bin_agg(ws_df, "ws")

    def sweep(b, label):
        best = {"f1": 0}
        for thr in sorted(set(np.round(b.max_outlier_score.values, 4))):
            pred = b.max_outlier_score > thr
            y = b.true_chimera
            tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
            fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
            p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
            f1 = 2*p*r/(p+r) if p+r else 0
            if f1 > best["f1"]:
                best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn,
                        "p": p, "r": r, "f1": f1}
        print(f"  {label:<25}: thr={best['thr']:.3f}  TP={best['tp']:>2} FP={best['fp']:>2} "
              f"P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")
        return best

    print("\n=== DNABERT-S Method C sweep ===")
    sweep(cs_bins, "Cross-sample (DNABERT-S)")
    sweep(ws_bins, "Within-sample (DNABERT-S)")

    # Compare to Evo2
    evo2_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    evo2_ws = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")
    evo2_cs["true_chimera"] = evo2_cs.bin_name.map(gold).fillna(False).astype(bool)
    print("\n=== Evo2 (for comparison) ===")
    sweep(evo2_cs.rename(columns={"true_chimera": "true_chimera"}), "Cross-sample (Evo2)")
    sweep(evo2_ws[["bin_name", "max_outlier_score"]].assign(true_chimera=evo2_ws.bin_name.map(gold).fillna(False).astype(bool)), "Within-sample (Evo2)")

    # FP breakdown: same multi-factor bias for DNABERT-S?
    print("\n=== DNABERT-S FP diagnostic (at CS best threshold) ===")
    best_cs = sweep(cs_bins, "(dup)")  # reuse
    thr = best_cs["thr"]
    cs_bins["pred"] = cs_bins.max_outlier_score > thr
    fp_dnab = cs_bins[(~cs_bins.true_chimera) & cs_bins.pred]
    print(f"DNABERT-S FP bins: {len(fp_dnab)}")

    meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")
    fp_dnab = fp_dnab.merge(meta[["bin_name", "cov", "gc", "genus"]], on="bin_name", how="left")
    print(f"\nDNABERT-S FP — coverage quartiles:")
    nonchim = cs_bins[~cs_bins.true_chimera].merge(meta[["bin_name", "cov", "gc", "genus"]], on="bin_name")
    nonchim["cov_q"] = pd.qcut(nonchim["cov"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    for q in nonchim.cov_q.cat.categories:
        sub = nonchim[nonchim.cov_q == q]
        fp = sub.pred.sum()
        print(f"  {q}: FP={fp}/{len(sub)} ({100*fp/len(sub):.1f}%)  cov range: {sub['cov'].min():.1f}-{sub['cov'].max():.1f}")
    print(f"\nDNABERT-S FP — GC quartiles:")
    nonchim["gc_q"] = pd.qcut(nonchim["gc"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    for q in nonchim.gc_q.cat.categories:
        sub = nonchim[nonchim.gc_q == q]
        fp = sub.pred.sum()
        print(f"  {q}: FP={fp}/{len(sub)} ({100*fp/len(sub):.1f}%)  GC range: {sub['gc'].min():.2f}-{sub['gc'].max():.2f}")

    print(f"\nDNABERT-S FP top genera:")
    print(fp_dnab.genus.value_counts().head(10))

if __name__ == "__main__":
    main()
