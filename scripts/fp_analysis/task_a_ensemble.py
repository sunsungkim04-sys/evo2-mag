#!/usr/bin/env python3
"""Task A: Grid search over within-sample + cov-threshold + GC-threshold + score
to find optimal combination. Reports top-10 configurations by F1."""
import pandas as pd
import numpy as np
from pathlib import Path
from itertools import product

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def main():
    # Load all inputs
    bins_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    bins_ws = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")
    meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")

    # Join: bin_name → (Method C score CS, Method C score WS, cov, gc, true_chimera)
    df = meta[["bin_name", "cov", "gc", "true_chimera"]].copy()
    df = df.merge(bins_cs[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "score_cs"}), on="bin_name")
    df = df.merge(bins_ws[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "score_ws"}), on="bin_name", how="left")
    df["score_ws"] = df["score_ws"].fillna(0)
    df["y"] = df.true_chimera.astype(bool)
    print(f"Bins: {len(df)}  TP: {df.y.sum()}  FP set: {(~df.y).sum()}")

    # Threshold grids
    score_thrs = [2, 3, 5, 7, 10, 10.19, 15, 20, 30]
    cov_thrs = [0, 11, 15, 20, 30, 1e9]  # 0 = no filter
    gc_thrs_hi = [0.0, 0.61, 0.65]        # only flag if GC >= thr (filter out low-GC)
    gc_thrs_lo = [0.0, 0.50, 0.55]

    results = []
    for sc_col in ["score_cs", "score_ws"]:
        for sth, cmin, gcmin in product(score_thrs, cov_thrs, gc_thrs_hi):
            # Rules: flag if score > sth AND cov >= cmin AND gc >= gcmin
            pred = (df[sc_col] > sth) & (df["cov"] >= cmin) & (df["gc"] >= gcmin)
            tp = int((pred & df.y).sum())
            fp = int((pred & ~df.y).sum())
            fn = int((~pred & df.y).sum())
            tn = int((~pred & ~df.y).sum())
            p = tp / (tp + fp) if tp + fp else 0
            r = tp / (tp + fn) if tp + fn else 0
            f1 = 2 * p * r / (p + r) if p + r else 0
            results.append({
                "score_col": sc_col, "score_thr": sth, "cov_min": cmin,
                "gc_min": gcmin, "tp": tp, "fp": fp, "fn": fn, "tn": tn,
                "p": p, "r": r, "f1": f1,
            })

    # Also: score OR (dispersion-only)
    disp = pd.read_csv(FP_ANA / "bin_dispersion.tsv", sep="\t")
    df2 = df.merge(disp[["bin_name", "mean_pairwise"]], on="bin_name", how="left")
    for sth, cmin, gcmin in product(score_thrs, cov_thrs, gc_thrs_hi):
        pred = (df2["score_ws"] > sth) & (df2["cov"] >= cmin) & (df2["gc"] >= gcmin) & (df2["mean_pairwise"] > 0.015)
        tp = int((pred & df2.y).sum())
        fp = int((pred & ~df2.y).sum())
        fn = int((~pred & df2.y).sum())
        tn = int((~pred & ~df2.y).sum())
        p = tp / (tp + fp) if tp + fp else 0
        r = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * r / (p + r) if p + r else 0
        results.append({
            "score_col": "score_ws+disp>0.015", "score_thr": sth, "cov_min": cmin,
            "gc_min": gcmin, "tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "p": p, "r": r, "f1": f1,
        })

    rdf = pd.DataFrame(results)
    rdf.to_csv(FP_ANA / "ensemble_sweep.tsv", sep="\t", index=False)

    print(f"\n=== Top-15 configurations by F1 ===")
    print(rdf.sort_values("f1", ascending=False).head(15).to_string(index=False))

    print(f"\n=== Top-5 by F1 for score_cs (baseline) ===")
    print(rdf[rdf.score_col == "score_cs"].sort_values("f1", ascending=False).head(5).to_string(index=False))

    print(f"\n=== Top-5 by F1 for score_ws (within-sample) ===")
    print(rdf[rdf.score_col == "score_ws"].sort_values("f1", ascending=False).head(5).to_string(index=False))

    # Baselines for comparison
    print("\n=== Reference points ===")
    # Cross-sample Method C at threshold 10.19
    pred = df.score_cs > 10.1934
    tp, fp, fn, tn = int((pred & df.y).sum()), int((pred & ~df.y).sum()), int((~pred & df.y).sum()), int((~pred & ~df.y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0; f1 = 2*p*r/(p+r) if p+r else 0
    print(f"Baseline CS Method C (thr 10.19):  TP={tp} FP={fp} P={p:.3f} R={r:.3f} F1={f1:.3f}")

    # Within-sample Method C at threshold 7.49
    pred = df.score_ws > 7.489
    tp, fp, fn, tn = int((pred & df.y).sum()), int((pred & ~df.y).sum()), int((~pred & df.y).sum()), int((~pred & ~df.y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0; f1 = 2*p*r/(p+r) if p+r else 0
    print(f"Within-sample only (thr 7.49):      TP={tp} FP={fp} P={p:.3f} R={r:.3f} F1={f1:.3f}")

    # CheckM2
    pred = val.checkm2_contamination > 5
    tp, fp, fn, tn = int((pred & val.true_chimera).sum()), int((pred & ~val.true_chimera).sum()), int((~pred & val.true_chimera).sum()), int((~pred & ~val.true_chimera).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0; f1 = 2*p*r/(p+r) if p+r else 0
    print(f"CheckM2 (>5% contam):               TP={tp} FP={fp} P={p:.3f} R={r:.3f} F1={f1:.3f}")

if __name__ == "__main__":
    main()
