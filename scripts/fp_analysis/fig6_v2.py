#!/usr/bin/env python3
"""Fig 6 v2: Method comparison bar with bootstrap 95% CI error bars."""
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
FIG_DIR = FP_ANA / "figures"

plt.rcParams.update({"figure.dpi": 120, "savefig.dpi": 200, "font.size": 10,
                      "axes.spines.top": False, "axes.spines.right": False})

ci = pd.read_csv(FP_ANA / "bootstrap_ci.tsv", sep="\t")
# select core methods to show
sel = ["CheckM2 (>5%)", "Evo2 CS (thr=10.19)", "Evo2 WS (thr=7.49)",
       "DNABERT-S CS (thr=1.57)", "Evo2_CS ∩ DNABERT-S_CS",
       "Evo2_CS ∪ DNABERT-S_CS (tuned)", "Evo2_WS ∩ DNABERT-S_CS"]
label_map = {
    "CheckM2 (>5%)": "CheckM2",
    "Evo2 CS (thr=10.19)": "Evo2 CS",
    "Evo2 WS (thr=7.49)": "Evo2 WS",
    "DNABERT-S CS (thr=1.57)": "DNABERT-S CS",
    "Evo2_CS ∩ DNABERT-S_CS": "E∩D (baseline thr)",
    "Evo2_CS ∪ DNABERT-S_CS (tuned)": "E∪D (tuned)",
    "Evo2_WS ∩ DNABERT-S_CS": "E_WS∩D_CS (high-P)",
}
ci_sel = ci[ci.method.isin(sel)].copy()
ci_sel["short"] = ci_sel.method.map(label_map)
ci_sel = ci_sel.set_index("method").loc[sel].reset_index()

x = np.arange(len(ci_sel))
w = 0.27
fig, ax = plt.subplots(figsize=(11, 5))
Pm = ci_sel.P_mean.values; Perr = np.array([ci_sel.P_mean - ci_sel.P_lo, ci_sel.P_hi - ci_sel.P_mean])
Rm = ci_sel.R_mean.values; Rerr = np.array([ci_sel.R_mean - ci_sel.R_lo, ci_sel.R_hi - ci_sel.R_mean])
Fm = ci_sel.F1_mean.values; Ferr = np.array([ci_sel.F1_mean - ci_sel.F1_lo, ci_sel.F1_hi - ci_sel.F1_mean])
ax.bar(x - w, Pm, w, yerr=Perr, label="Precision", color="#1f77b4", capsize=3)
ax.bar(x, Rm, w, yerr=Rerr, label="Recall", color="#ff7f0e", capsize=3)
ax.bar(x + w, Fm, w, yerr=Ferr, label="F1", color="#2ca02c", capsize=3)
ax.set_xticks(x); ax.set_xticklabels(ci_sel["short"].values, rotation=15, ha="right", fontsize=9)
ax.set_ylabel("Score (bootstrap 95% CI)")
ax.set_title("Chimera detection methods — 1000-replicate bootstrap CIs")
ax.legend(loc="upper left")
ax.set_ylim(0, 1.0)
# Shade ensemble region
ax.axvspan(3.5, 6.5, alpha=0.08, color="purple")
plt.tight_layout()
fig.savefig(FIG_DIR / "fig6_ensemble_comparison.png", bbox_inches="tight")
plt.close(fig)
print("Fig 6 v2 (with CIs) done")
