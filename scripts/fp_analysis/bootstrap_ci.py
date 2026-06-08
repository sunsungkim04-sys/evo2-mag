#!/usr/bin/env python3
"""Bootstrap confidence intervals for F1/Precision/Recall given small N."""
import pandas as pd
import numpy as np
from pathlib import Path
from itertools import product

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"
np.random.seed(42)

def metrics_arr(pred, y):
    y = np.asarray(y).astype(bool); pred = np.asarray(pred).astype(bool)
    tp = (pred & y).sum(); fp = (pred & ~y).sum()
    fn = (~pred & y).sum()
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    return p, r, f1

def bootstrap_ci(df, pred_fn, n_boot=1000, seed=42):
    """1000x resample bins, compute P/R/F1, return mean + 95% CI."""
    np.random.seed(seed)
    y = df.true_chimera.values
    pred = pred_fn(df)
    n = len(df)
    P, R, F = [], [], []
    for _ in range(n_boot):
        idx = np.random.choice(n, size=n, replace=True)
        yy = y[idx]; pp = pred[idx]
        p, r, f1 = metrics_arr(pp, yy)
        P.append(p); R.append(r); F.append(f1)
    def summ(a):
        return np.mean(a), np.percentile(a, 2.5), np.percentile(a, 97.5)
    return summ(P), summ(R), summ(F)

# Load
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
ecs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"e_cs"})
ews = pd.read_csv(RESULTS / "chimera_embedding_bins_ws.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"e_ws"})
dcs = pd.read_csv(DNAB / "dnaberts_chimera_cs_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"d_cs"})
dws = pd.read_csv(DNAB / "dnaberts_chimera_ws_bins.tsv", sep="\t")[["bin_name","max_outlier_score"]].rename(columns={"max_outlier_score":"d_ws"})
df = val[["bin_name","true_chimera","checkm2_contamination"]].merge(ecs, on="bin_name", how="left") \
        .merge(ews, on="bin_name", how="left").merge(dcs, on="bin_name", how="left").merge(dws, on="bin_name", how="left")
df = df.fillna({"e_cs":0,"e_ws":0,"d_cs":0,"d_ws":0})
df["true_chimera"] = df.true_chimera.astype(bool)

print(f"Bootstrap 95% CIs (N={len(df)} bins, 1000 replicates)")
print(f"{'Method':<40s} {'P (mean [95% CI])':<25s} {'R (mean [95% CI])':<25s} {'F1 (mean [95% CI])':<25s}")
print("-"*130)

methods = [
    ("CheckM2 (>5%)", lambda d: d.checkm2_contamination.values > 5),
    ("Evo2 CS (thr=10.19)", lambda d: d.e_cs.values > 10.1934),
    ("Evo2 WS (thr=7.49)", lambda d: d.e_ws.values > 7.489),
    ("DNABERT-S CS (thr=1.57)", lambda d: d.d_cs.values > 1.5683),
    ("DNABERT-S WS (thr=0.62)", lambda d: d.d_ws.values > 0.6216),
    ("Evo2_CS ∩ DNABERT-S_CS", lambda d: (d.e_cs.values > 10.1934) & (d.d_cs.values > 1.5683)),
    ("Evo2_CS ∪ DNABERT-S_CS (tuned)", lambda d: (d.e_cs.values > 43.956) | (d.d_cs.values > 1.799)),
    ("Evo2_WS ∩ DNABERT-S_CS", lambda d: (d.e_ws.values > 7.489) & (d.d_cs.values > 1.5683)),
]

for label, pred_fn in methods:
    Pm, Pl, Pu = bootstrap_ci(df, pred_fn)[0]
    Rm, Rl, Ru = bootstrap_ci(df, pred_fn)[1]
    Fm, Fl, Fu = bootstrap_ci(df, pred_fn)[2]
    print(f"  {label:<38s} {Pm:.3f} [{Pl:.3f},{Pu:.3f}]  "
          f"{Rm:.3f} [{Rl:.3f},{Ru:.3f}]  "
          f"{Fm:.3f} [{Fl:.3f},{Fu:.3f}]")

# Save
rows = []
for label, pred_fn in methods:
    (Pm, Pl, Pu), (Rm, Rl, Ru), (Fm, Fl, Fu) = bootstrap_ci(df, pred_fn)
    rows.append({"method": label, "P_mean": Pm, "P_lo": Pl, "P_hi": Pu,
                  "R_mean": Rm, "R_lo": Rl, "R_hi": Ru,
                  "F1_mean": Fm, "F1_lo": Fl, "F1_hi": Fu})
pd.DataFrame(rows).to_csv(FP_ANA / "bootstrap_ci.tsv", sep="\t", index=False)
print(f"\n=> bootstrap_ci.tsv written")
