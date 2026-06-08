#!/usr/bin/env python3
"""Ensemble Evo2 + DNABERT-S: test union/intersection/majority strategies."""
import pandas as pd
import numpy as np
from pathlib import Path

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"

def metrics(pred, y, label):
    y = np.asarray(y).astype(bool); pred = np.asarray(pred).astype(bool)
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    print(f"  {label:<50s}  TP={tp:>2} FP={fp:>2} FN={fn:>2} TN={tn:>2}  "
          f"P={p:.3f} R={r:.3f} F1={f1:.4f}")
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}

# Load per-bin scores
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
evo2_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]]
evo2_cs.columns = ["bin_name", "evo2_cs"]
evo2_ws = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")[["bin_name", "max_outlier_score"]]
evo2_ws.columns = ["bin_name", "evo2_ws"]
dnab_cs = pd.read_csv(DNAB / "dnaberts_chimera_cs_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]]
dnab_cs.columns = ["bin_name", "dnab_cs"]
dnab_ws = pd.read_csv(DNAB / "dnaberts_chimera_ws_bins.tsv", sep="\t")[["bin_name", "max_outlier_score"]]
dnab_ws.columns = ["bin_name", "dnab_ws"]

df = val[["bin_name", "true_chimera", "checkm2_contamination"]].merge(evo2_cs, on="bin_name", how="left") \
       .merge(evo2_ws, on="bin_name", how="left") \
       .merge(dnab_cs, on="bin_name", how="left") \
       .merge(dnab_ws, on="bin_name", how="left").fillna(0)
df["true_chimera"] = df.true_chimera.astype(bool)

y = df.true_chimera

# Individual operating points
print("\n=== Individual methods (reported best thresholds) ===")
EVO2_CS_THR = 10.1934
EVO2_WS_THR = 7.489
# Sweep DNABERT to find its best threshold
def sweep(col):
    best = {"f1": 0}
    for thr in sorted(set(np.round(df[col].values, 4))):
        pred = df[col] > thr
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
        f1 = 2*p*r/(p+r) if p+r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "p": p, "r": r, "f1": f1}
    return best
DNAB_CS_BEST = sweep("dnab_cs")
DNAB_WS_BEST = sweep("dnab_ws")
print(f"DNABERT-S CS best thr: {DNAB_CS_BEST['thr']}")
print(f"DNABERT-S WS best thr: {DNAB_WS_BEST['thr']}")

metrics(df.evo2_cs > EVO2_CS_THR, y, "Evo2 CS (thr=10.19)")
metrics(df.evo2_ws > EVO2_WS_THR, y, "Evo2 WS (thr=7.49)")
metrics(df.dnab_cs > DNAB_CS_BEST["thr"], y, f"DNABERT-S CS (thr={DNAB_CS_BEST['thr']:.3f})")
metrics(df.dnab_ws > DNAB_WS_BEST["thr"], y, f"DNABERT-S WS (thr={DNAB_WS_BEST['thr']:.3f})")
metrics(df.checkm2_contamination > 5, y, "CheckM2 (>5%)")

print("\n=== 2-model ensembles: UNION (recall boost) ===")
p_evo2 = df.evo2_cs > EVO2_CS_THR
p_dnab = df.dnab_cs > DNAB_CS_BEST["thr"]
p_evo2w = df.evo2_ws > EVO2_WS_THR
p_dnabw = df.dnab_ws > DNAB_WS_BEST["thr"]
metrics(p_evo2 | p_dnab, y, "Evo2_CS ∪ DNABERT-S_CS")
metrics(p_evo2 | p_dnabw, y, "Evo2_CS ∪ DNABERT-S_WS")
metrics(p_evo2w | p_dnab, y, "Evo2_WS ∪ DNABERT-S_CS")

print("\n=== 2-model ensembles: INTERSECTION (precision boost) ===")
metrics(p_evo2 & p_dnab, y, "Evo2_CS ∩ DNABERT-S_CS")
metrics(p_evo2 & p_dnabw, y, "Evo2_CS ∩ DNABERT-S_WS")
metrics(p_evo2w & p_dnab, y, "Evo2_WS ∩ DNABERT-S_CS")
metrics(p_evo2w & p_dnabw, y, "Evo2_WS ∩ DNABERT-S_WS")

print("\n=== Additional with CheckM2 ===")
p_c2 = df.checkm2_contamination > 5
metrics(p_evo2 & p_dnab & p_c2, y, "Evo2_CS ∩ DNABERT-S ∩ CheckM2 (triple)")
metrics((p_evo2 & p_dnab) | p_c2, y, "(Evo2_CS ∩ DNABERT-S) ∪ CheckM2")

print("\n=== Asymmetric: Evo2 screens, DNABERT-S confirms ===")
# 2-stage: if Evo2 flags, then check DNABERT-S score (not necessarily above its best thr)
# Relax DNABERT thr to various levels
for dthr in [0.5, 0.8, 1.0, 1.2, 1.5, 1.568, 2.0]:
    metrics(p_evo2 & (df.dnab_cs > dthr), y, f"Evo2_CS flag AND DNABERT-S>{dthr}")

print("\n=== Score-sum / mean ensemble ===")
# Z-score each then sum
def z(x): return (x - x.mean()) / (x.std() + 1e-9)
df["evo2_cs_z"] = z(df.evo2_cs)
df["dnab_cs_z"] = z(df.dnab_cs)
df["sum_z"] = df.evo2_cs_z + df.dnab_cs_z
# Sweep
best = {"f1": 0}
for thr in sorted(set(np.round(df.sum_z.values, 3))):
    pred = df.sum_z > thr
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    if f1 > best["f1"]:
        best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}
print(f"  Sum-z ensemble (best thr={best['thr']:.2f}): TP={best['tp']} FP={best['fp']} FN={best['fn']} TN={best['tn']} P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")

# Save merged table
df.to_csv(FP_ANA / "ensemble_two_models.tsv", sep="\t", index=False)
print(f"\n=> ensemble_two_models.tsv written")
