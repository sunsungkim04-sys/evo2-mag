#!/usr/bin/env python3
"""Train/test split re-experiment to address overfitting concern.
Split 21 samples into 14 train (samples 0-13) and 7 test (samples 14-20).
Find best thresholds on train, then evaluate on held-out test.
"""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from itertools import product

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"
np.random.seed(42)

def sample_of(b): return int(re.search(r"baseline_sample(\d+)", b).group(1))

def m(pred, y):
    y = np.asarray(y).astype(bool); pred = np.asarray(pred).astype(bool)
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}

def load():
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    ecs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"e_cs"})
    ews = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"e_ws"})
    dcs = pd.read_csv(DNAB / "dnaberts_chimera_cs_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"d_cs"})
    dws = pd.read_csv(DNAB / "dnaberts_chimera_ws_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"d_ws"})
    df = val[["bin_name","true_chimera","checkm2_contamination"]].merge(ecs, on="bin_name", how="left") \
            .merge(ews, on="bin_name", how="left").merge(dcs, on="bin_name", how="left").merge(dws, on="bin_name", how="left")
    df = df.fillna({"e_cs":0,"e_ws":0,"d_cs":0,"d_ws":0})
    df["true_chimera"] = df.true_chimera.astype(bool)
    df["sample"] = df.bin_name.apply(sample_of)
    return df

def sweep_single(df, col, y):
    best = {"f1": 0}
    for thr in sorted(set(np.round(df[col].values, 4))):
        r = m(df[col] > thr, y)
        if r["f1"] > best["f1"]:
            best = {**r, "thr": thr}
    return best if "thr" in best else {"thr": 0, **m(df[col] > 0, y)}

def sweep_union(df, a, b, y):
    ats = sorted(set(np.round(df[a].values, 4)))
    bts = sorted(set(np.round(df[b].values, 4)))
    best = {"f1": 0}
    for at, bt in product(ats, bts):
        r = m((df[a] > at) | (df[b] > bt), y)
        if r["f1"] > best["f1"]:
            best = {**r, "a_thr": at, "b_thr": bt}
    return best if "f1" in best and best["f1"] > 0 else {"a_thr": 0, "b_thr": 0, **m((df[a]>0)|(df[b]>0), y)}

def sweep_inter(df, a, b, y):
    ats = sorted(set(np.round(df[a].values, 4)))
    bts = sorted(set(np.round(df[b].values, 4)))
    best = {"f1": 0}
    for at, bt in product(ats, bts):
        r = m((df[a] > at) & (df[b] > bt), y)
        if r["f1"] > best["f1"]:
            best = {**r, "a_thr": at, "b_thr": bt}
    return best if "f1" in best and best["f1"] > 0 else {"a_thr": 0, "b_thr": 0, **m((df[a]>0)&(df[b]>0), y)}

def main():
    df = load()
    print(f"Total: {len(df)} bins, TP={df.true_chimera.sum()}")

    # Split: 14 train (samples 0-13), 7 test (samples 14-20)
    train = df[df["sample"] <= 13].reset_index(drop=True)
    test = df[df["sample"] >= 14].reset_index(drop=True)
    print(f"Train: {len(train)} bins (samples 0-13), TP={train.true_chimera.sum()}")
    print(f"Test: {len(test)} bins (samples 14-20), TP={test.true_chimera.sum()}")

    # ------ Single-model thresholds ------
    print("\n" + "="*80)
    print("Single-model: fit threshold on train, evaluate on test")
    print("="*80)
    for col, label in [("e_cs","Evo2 CS"), ("e_ws","Evo2 WS"),
                        ("d_cs","DNABERT-S CS"), ("d_ws","DNABERT-S WS")]:
        b_tr = sweep_single(train, col, train.true_chimera)
        thr = b_tr["thr"]
        r_te = m(test[col] > thr, test.true_chimera)
        print(f"  {label:<18}  train: thr={thr:.3f} F1={b_tr['f1']:.4f}  "
              f"→ test: TP={r_te['tp']:>2} FP={r_te['fp']:>2} "
              f"P={r_te['p']:.3f} R={r_te['r']:.3f} F1={r_te['f1']:.4f}")

    # CheckM2
    b_tr = m(train.checkm2_contamination > 5, train.true_chimera)
    r_te = m(test.checkm2_contamination > 5, test.true_chimera)
    print(f"  {'CheckM2 (>5%)':<18}  train: F1={b_tr['f1']:.4f}  → test: "
          f"TP={r_te['tp']} FP={r_te['fp']} P={r_te['p']:.3f} R={r_te['r']:.3f} F1={r_te['f1']:.4f}")

    # ------ Ensemble: fit thresholds on train, eval on test ------
    print("\n" + "="*80)
    print("Ensemble: fit on train, evaluate on test")
    print("="*80)

    # Union E_CS ∪ D_CS (our champion)
    b_tr = sweep_union(train, "e_cs", "d_cs", train.true_chimera)
    r_te = m((test.e_cs > b_tr["a_thr"]) | (test.d_cs > b_tr["b_thr"]), test.true_chimera)
    print(f"  E_CS ∪ D_CS (tuned):  train: E>{b_tr['a_thr']:.3f} D>{b_tr['b_thr']:.3f} F1={b_tr['f1']:.4f}")
    print(f"                         → test: TP={r_te['tp']} FP={r_te['fp']} "
          f"P={r_te['p']:.3f} R={r_te['r']:.3f} F1={r_te['f1']:.4f}")

    # Intersection E_CS ∩ D_CS
    b_tr = sweep_inter(train, "e_cs", "d_cs", train.true_chimera)
    r_te = m((test.e_cs > b_tr["a_thr"]) & (test.d_cs > b_tr["b_thr"]), test.true_chimera)
    print(f"  E_CS ∩ D_CS (tuned):  train: E>{b_tr['a_thr']:.3f} D>{b_tr['b_thr']:.3f} F1={b_tr['f1']:.4f}")
    print(f"                         → test: TP={r_te['tp']} FP={r_te['fp']} "
          f"P={r_te['p']:.3f} R={r_te['r']:.3f} F1={r_te['f1']:.4f}")

    # WS variants
    b_tr = sweep_union(train, "e_ws", "d_cs", train.true_chimera)
    r_te = m((test.e_ws > b_tr["a_thr"]) | (test.d_cs > b_tr["b_thr"]), test.true_chimera)
    print(f"  E_WS ∪ D_CS (tuned):  train: E>{b_tr['a_thr']:.3f} D>{b_tr['b_thr']:.3f} F1={b_tr['f1']:.4f}")
    print(f"                         → test: TP={r_te['tp']} FP={r_te['fp']} "
          f"P={r_te['p']:.3f} R={r_te['r']:.3f} F1={r_te['f1']:.4f}")

    # ------ Reverse split: train 14-20, test 0-13 ------
    print("\n" + "="*80)
    print("Reverse split (train=14-20, test=0-13) — confirm robustness")
    print("="*80)
    train2 = df[df["sample"] >= 14].reset_index(drop=True)
    test2 = df[df["sample"] <= 13].reset_index(drop=True)
    for col, label in [("e_cs","Evo2 CS"), ("d_cs","DNABERT-S CS")]:
        b_tr = sweep_single(train2, col, train2.true_chimera)
        r_te = m(test2[col] > b_tr["thr"], test2.true_chimera)
        print(f"  {label:<18}  train: thr={b_tr['thr']:.3f} F1={b_tr['f1']:.4f}  "
              f"→ test: TP={r_te['tp']} FP={r_te['fp']} F1={r_te['f1']:.4f}")

    # Union
    b_tr = sweep_union(train2, "e_cs", "d_cs", train2.true_chimera)
    r_te = m((test2.e_cs > b_tr["a_thr"]) | (test2.d_cs > b_tr["b_thr"]), test2.true_chimera)
    print(f"  E_CS ∪ D_CS (tuned):  train: E>{b_tr['a_thr']:.3f} D>{b_tr['b_thr']:.3f} F1={b_tr['f1']:.4f}")
    print(f"                         → test: TP={r_te['tp']} FP={r_te['fp']} F1={r_te['f1']:.4f}")

    # ------ 5-fold CV on samples (not bins) ------
    print("\n" + "="*80)
    print("5-fold CV (by sample) — full train/test cycle")
    print("="*80)
    sample_ids = sorted(df["sample"].unique())
    np.random.shuffle(sample_ids)
    folds = np.array_split(sample_ids, 5)

    results_union = []
    results_evo2 = []
    results_dnab = []
    for i, fold in enumerate(folds):
        test_mask = df["sample"].isin(fold)
        train_df = df[~test_mask].reset_index(drop=True)
        test_df = df[test_mask].reset_index(drop=True)
        if test_df.true_chimera.sum() == 0:
            continue

        # Union ensemble
        b_tr = sweep_union(train_df, "e_cs", "d_cs", train_df.true_chimera)
        r_te = m((test_df.e_cs > b_tr["a_thr"]) | (test_df.d_cs > b_tr["b_thr"]), test_df.true_chimera)
        results_union.append(r_te["f1"])

        # Evo2 CS
        b_tr = sweep_single(train_df, "e_cs", train_df.true_chimera)
        r_te = m(test_df.e_cs > b_tr["thr"], test_df.true_chimera)
        results_evo2.append(r_te["f1"])

        # DNABERT-S CS
        b_tr = sweep_single(train_df, "d_cs", train_df.true_chimera)
        r_te = m(test_df.d_cs > b_tr["thr"], test_df.true_chimera)
        results_dnab.append(r_te["f1"])

    print(f"  Evo2 CS 5-fold F1:       mean={np.mean(results_evo2):.3f} ± {np.std(results_evo2):.3f}  (folds: {[f'{f:.3f}' for f in results_evo2]})")
    print(f"  DNABERT-S CS 5-fold F1:  mean={np.mean(results_dnab):.3f} ± {np.std(results_dnab):.3f}  (folds: {[f'{f:.3f}' for f in results_dnab]})")
    print(f"  Union ensemble 5-fold F1: mean={np.mean(results_union):.3f} ± {np.std(results_union):.3f}  (folds: {[f'{f:.3f}' for f in results_union]})")

    # Save
    pd.DataFrame({
        "fold": range(len(results_union)),
        "evo2_cs_f1": results_evo2,
        "dnab_cs_f1": results_dnab,
        "union_f1": results_union,
    }).to_csv(FP_ANA / "cv_results.tsv", sep="\t", index=False)
    print(f"\n=> cv_results.tsv written")

if __name__ == "__main__":
    main()
