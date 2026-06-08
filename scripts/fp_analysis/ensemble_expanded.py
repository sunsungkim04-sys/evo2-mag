#!/usr/bin/env python3
"""2D threshold grid + LogReg + RankSum ensemble: push the F1 ceiling."""
import pandas as pd
import numpy as np
from pathlib import Path
from itertools import product
from sklearn.linear_model import LogisticRegression

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"

def m(pred, y):
    y = np.asarray(y).astype(bool); pred = np.asarray(pred).astype(bool)
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}

# Load
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
e_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "e_cs"})
e_ws = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "e_ws"})
d_cs = pd.read_csv(DNAB / "dnaberts_chimera_cs_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "d_cs"})
d_ws = pd.read_csv(DNAB / "dnaberts_chimera_ws_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]].rename(columns={"max_outlier_score": "d_ws"})
df = val[["bin_name", "true_chimera"]].merge(e_cs, on="bin_name", how="left").merge(e_ws, on="bin_name", how="left").merge(d_cs, on="bin_name", how="left").merge(d_ws, on="bin_name", how="left")
df = df.fillna({"e_cs": 0, "e_ws": 0, "d_cs": 0, "d_ws": 0})
df["true_chimera"] = df.true_chimera.astype(bool)
y = df.true_chimera.values
print(f"Bins: {len(df)}  TP: {y.sum()}  Non: {(~y).sum()}")

# =========== 1. 2D threshold grid — intersection ===========
print("\n=== 2D grid search: Evo2_CS ∩ DNABERT-S_CS (intersection) ===")
e_thrs = sorted(set(np.round(df.e_cs.values, 4)))[1:]
d_thrs = sorted(set(np.round(df.d_cs.values, 4)))[1:]
best = {"f1": 0}
for et, dt in product(e_thrs, d_thrs):
    pred = (df.e_cs > et) & (df.d_cs > dt)
    r = m(pred, y)
    if r["f1"] > best["f1"]:
        best = {**r, "e_thr": et, "d_thr": dt, "rule": "E_CS ∩ D_CS"}
print(f"  best: E_CS>{best['e_thr']:.3f} AND D_CS>{best['d_thr']:.3f}  TP={best['tp']} FP={best['fp']} P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")

# Grid intersection with WS variants
for e_col, d_col, lab in [("e_cs", "d_cs", "E_CS ∩ D_CS"),
                            ("e_cs", "d_ws", "E_CS ∩ D_WS"),
                            ("e_ws", "d_cs", "E_WS ∩ D_CS"),
                            ("e_ws", "d_ws", "E_WS ∩ D_WS")]:
    ets = sorted(set(np.round(df[e_col].values, 4)))[1:]
    dts = sorted(set(np.round(df[d_col].values, 4)))[1:]
    best_r = {"f1": 0}
    for et, dt in product(ets, dts):
        pred = (df[e_col] > et) & (df[d_col] > dt)
        r = m(pred, y)
        if r["f1"] > best_r["f1"]:
            best_r = {**r, "e_thr": et, "d_thr": dt}
    print(f"  {lab:<20s} best: E>{best_r['e_thr']:.3f} D>{best_r['d_thr']:.3f}  "
          f"TP={best_r['tp']} FP={best_r['fp']} P={best_r['p']:.3f} R={best_r['r']:.3f} F1={best_r['f1']:.4f}")

print("\n=== 2D grid: UNION variants ===")
for e_col, d_col, lab in [("e_cs", "d_cs", "E_CS ∪ D_CS"),
                            ("e_cs", "d_ws", "E_CS ∪ D_WS"),
                            ("e_ws", "d_cs", "E_WS ∪ D_CS"),
                            ("e_ws", "d_ws", "E_WS ∪ D_WS")]:
    ets = sorted(set(np.round(df[e_col].values, 4)))[1:]
    dts = sorted(set(np.round(df[d_col].values, 4)))[1:]
    best_r = {"f1": 0}
    for et, dt in product(ets, dts):
        pred = (df[e_col] > et) | (df[d_col] > dt)
        r = m(pred, y)
        if r["f1"] > best_r["f1"]:
            best_r = {**r, "e_thr": et, "d_thr": dt}
    print(f"  {lab:<20s} best: E>{best_r['e_thr']:.3f} D>{best_r['d_thr']:.3f}  "
          f"TP={best_r['tp']} FP={best_r['fp']} P={best_r['p']:.3f} R={best_r['r']:.3f} F1={best_r['f1']:.4f}")

# =========== 2. LogReg with all 4 features, LOO CV ===========
print("\n=== Logistic regression (4 features, LOO) ===")
X = df[["e_cs", "e_ws", "d_cs", "d_ws"]].values
probs = np.zeros(len(df))
for i in range(len(df)):
    mask = np.arange(len(df)) != i
    lr = LogisticRegression(max_iter=1000, class_weight="balanced").fit(X[mask], y[mask])
    probs[i] = lr.predict_proba(X[i:i+1])[0, 1]
best_r = {"f1": 0}
for thr in np.arange(0.1, 0.95, 0.025):
    r = m(probs > thr, y)
    if r["f1"] > best_r["f1"]:
        best_r = {**r, "thr": thr}
print(f"  LogReg LOO (thr={best_r['thr']:.3f}): TP={best_r['tp']} FP={best_r['fp']} "
      f"P={best_r['p']:.3f} R={best_r['r']:.3f} F1={best_r['f1']:.4f}")
# Coefficients (fit on all)
lr = LogisticRegression(max_iter=1000, class_weight="balanced").fit(X, y)
for f, c in zip(["e_cs", "e_ws", "d_cs", "d_ws"], lr.coef_[0]):
    print(f"    coef[{f}] = {c:+.4f}")
df["lr_prob"] = probs

# =========== 3. Rank-sum ensemble ===========
print("\n=== Rank-sum ensembles ===")
df["rank_e_cs"] = df.e_cs.rank(pct=True)
df["rank_e_ws"] = df.e_ws.rank(pct=True)
df["rank_d_cs"] = df.d_cs.rank(pct=True)
df["rank_d_ws"] = df.d_ws.rank(pct=True)
combos = [
    ("rank_e_cs+rank_d_cs", df.rank_e_cs + df.rank_d_cs),
    ("rank_e_ws+rank_d_cs", df.rank_e_ws + df.rank_d_cs),
    ("rank_all4 sum",      df.rank_e_cs + df.rank_e_ws + df.rank_d_cs + df.rank_d_ws),
    ("rank_e_cs × rank_d_cs", df.rank_e_cs * df.rank_d_cs),  # both high required (product)
]
for lab, score in combos:
    best_r = {"f1": 0}
    for thr in sorted(set(np.round(score, 3))):
        r = m(score > thr, y)
        if r["f1"] > best_r["f1"]:
            best_r = {**r, "thr": thr}
    print(f"  {lab:<35s} best thr={best_r['thr']:.3f}  "
          f"TP={best_r['tp']} FP={best_r['fp']} P={best_r['p']:.3f} R={best_r['r']:.3f} F1={best_r['f1']:.4f}")

# =========== 4. Highest-precision operating points (precision-optimal) ===========
print("\n=== High-precision operating points (for 'confirmation' role) ===")
# Find smallest threshold that gives P >= 0.8
for e_col, d_col, lab in [("e_cs", "d_cs", "E_CS ∩ D_CS"),
                            ("e_ws", "d_cs", "E_WS ∩ D_CS")]:
    ets = sorted(set(np.round(df[e_col].values, 4)))[1:]
    dts = sorted(set(np.round(df[d_col].values, 4)))[1:]
    results_at_p = []
    for et, dt in product(ets, dts):
        pred = (df[e_col] > et) & (df[d_col] > dt)
        r = m(pred, y)
        if r["p"] >= 0.8 and r["r"] > 0:
            results_at_p.append({"e": et, "d": dt, **r})
    if results_at_p:
        rdf = pd.DataFrame(results_at_p)
        best_rec = rdf.sort_values("r", ascending=False).iloc[0]
        print(f"  {lab} @ P>=0.8: E>{best_rec.e:.3f} D>{best_rec.d:.3f}  "
              f"TP={int(best_rec.tp)} FP={int(best_rec.fp)} P={best_rec.p:.3f} R={best_rec.r:.3f} F1={best_rec.f1:.4f}")

# Save merged
df.to_csv(FP_ANA / "ensemble_expanded.tsv", sep="\t", index=False)
print("\n=> ensemble_expanded.tsv written")
