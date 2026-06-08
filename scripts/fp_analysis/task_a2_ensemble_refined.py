#!/usr/bin/env python3
"""Task A v2: More sophisticated combinations using multiple Evo2 signals."""
import pandas as pd
import numpy as np
from pathlib import Path
from itertools import product

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def main():
    bins_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    bins_ws = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")
    meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")
    disp = pd.read_csv(FP_ANA / "bin_dispersion.tsv", sep="\t")
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")

    # Mash distance per bin: for each bin, the mean Mash distance to its outlier contigs' nearest_other_bin
    mash = pd.read_csv(FP_ANA / "mash" / "pairwise.tsv", sep="\t", header=None,
                        names=["ref", "qry", "dist", "pvalue", "shared"])
    mash["ref_bin"] = mash["ref"].map(lambda p: Path(p).stem)
    mash["query_bin"] = mash["qry"].map(lambda p: Path(p).stem)
    md = {(r.ref_bin, r.query_bin): r.dist for _, r in mash.iterrows()}
    contigs["mash"] = contigs.apply(lambda r: md.get((r.bin_name, r.nearest_other_bin),
                                                       md.get((r.nearest_other_bin, r.bin_name), np.nan)), axis=1)
    # For each bin, fraction of outliers where nearest_other is DISTANT (Mash > 0.05)
    bin_distant_frac = contigs[contigs.is_outlier].groupby("bin_name").apply(
        lambda d: (d.mash > 0.05).mean() if len(d) else 0, include_groups=False
    ).reset_index()
    bin_distant_frac.columns = ["bin_name", "distant_frac"]
    # Mean Mash distance of outlier contigs
    bin_mean_mash = contigs[contigs.is_outlier].groupby("bin_name")["mash"].mean().reset_index()
    bin_mean_mash.columns = ["bin_name", "mean_mash"]

    # Assemble feature table
    df = meta[["bin_name", "cov", "gc", "true_chimera"]].copy()
    df = df.merge(bins_cs[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "score_cs"}), on="bin_name")
    df = df.merge(bins_ws[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "score_ws"}), on="bin_name", how="left")
    df["score_ws"] = df["score_ws"].fillna(0)
    df = df.merge(disp[["bin_name", "mean_pairwise"]], on="bin_name", how="left")
    df = df.merge(bin_distant_frac, on="bin_name", how="left")
    df = df.merge(bin_mean_mash, on="bin_name", how="left")
    df["distant_frac"] = df["distant_frac"].fillna(0)
    df["mean_mash"] = df["mean_mash"].fillna(0)
    df["y"] = df.true_chimera.astype(bool)

    print(f"Bins: {len(df)}  TP={df.y.sum()}  Non-chim={(~df.y).sum()}")

    def eval_pred(pred, label):
        y = df.y
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
        f1 = 2*p*r/(p+r) if p+r else 0
        print(f"  {label:<55}  TP={tp:>2} FP={fp:>2} FN={fn:>2} TN={tn:>2}  P={p:.3f} R={r:.3f} F1={f1:.4f}")
        return f1

    print("\n=== Baselines ===")
    eval_pred(df.score_cs > 10.1934, "CS Method C (thr=10.19)")
    eval_pred(df.score_ws > 7.489, "WS Method C (thr=7.49)")

    print("\n=== Combined rule: score AND distant_frac ===")
    # A bin is chimera only if its outliers point to distant (>0.05) bins enough
    for score_thr, dist_thr in product([5, 7, 10, 10.19, 12, 15], [0.1, 0.2, 0.3, 0.4, 0.5]):
        pred = (df.score_cs > score_thr) & (df.distant_frac >= dist_thr)
        eval_pred(pred, f"score_cs>{score_thr} AND distant_frac>={dist_thr}")

    print("\n=== Combined rule: score AND mean_mash ===")
    for score_thr, m_thr in product([5, 7, 10, 10.19, 15], [0.05, 0.1, 0.15]):
        pred = (df.score_cs > score_thr) & (df.mean_mash >= m_thr)
        eval_pred(pred, f"score_cs>{score_thr} AND mean_mash>={m_thr}")

    print("\n=== Combined rule: WS score AND dispersion ===")
    for score_thr, d_thr in product([3, 5, 7, 7.49, 10, 15], [0.01, 0.015, 0.02, 0.025]):
        pred = (df.score_ws > score_thr) & (df.mean_pairwise > d_thr)
        eval_pred(pred, f"score_ws>{score_thr} AND mean_pairwise>{d_thr}")

    print("\n=== OR ensemble: CS strong OR (WS weak AND distant) ===")
    for cs_thr, ws_thr, d_thr in [
        (20, 3, 0.2), (15, 5, 0.2), (10.19, 5, 0.3),
        (15, 3, 0.3), (20, 5, 0.2),
    ]:
        pred = (df.score_cs > cs_thr) | ((df.score_ws > ws_thr) & (df.distant_frac > d_thr))
        eval_pred(pred, f"score_cs>{cs_thr} OR (score_ws>{ws_thr} AND distant>{d_thr})")

    print("\n=== Logistic regression (4 features) ===")
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import LeaveOneOut
    feats = ["score_cs", "score_ws", "distant_frac", "mean_mash", "mean_pairwise"]
    X = df[feats].fillna(0).values
    y = df.y.values.astype(int)
    # 5-fold or LOO
    scores = []
    for i in range(len(df)):
        mask = np.arange(len(df)) != i
        m = LogisticRegression(max_iter=1000, class_weight="balanced").fit(X[mask], y[mask])
        scores.append(m.predict_proba(X[i:i+1])[0, 1])
    df["lr_prob"] = scores
    best_f1 = 0; best_thr = 0
    for thr in np.arange(0.1, 0.9, 0.05):
        pred = df.lr_prob > thr
        y_arr = df.y
        tp = int((pred & y_arr).sum()); fp = int((pred & ~y_arr).sum())
        fn = int((~pred & y_arr).sum()); tn = int((~pred & ~y_arr).sum())
        p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
        f1 = 2*p*r/(p+r) if p+r else 0
        if f1 > best_f1:
            best_f1 = f1; best_thr = thr
    pred = df.lr_prob > best_thr
    eval_pred(pred, f"LogReg LOO (thr={best_thr:.2f})")
    # Also show coefficients
    m = LogisticRegression(max_iter=1000, class_weight="balanced").fit(X, y)
    for f, c in zip(feats, m.coef_[0]):
        print(f"    coef[{f}] = {c:+.4f}")
    print(f"    intercept = {m.intercept_[0]:+.4f}")

    df.to_csv(FP_ANA / "ensemble_features.tsv", sep="\t", index=False)
    print("\n=> ensemble_features.tsv written")

if __name__ == "__main__":
    main()
