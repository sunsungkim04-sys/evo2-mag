#!/usr/bin/env python3
"""Fig 6: Method comparison bar including ensembles.
Fig 7: Evo2 vs DNABERT-S score scatter plot, color by true_chimera."""
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
FIG_DIR = FP_ANA / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({"figure.dpi": 120, "savefig.dpi": 200, "font.size": 10,
                      "axes.spines.top": False, "axes.spines.right": False})

df = pd.read_csv(FP_ANA / "ensemble_expanded.tsv", sep="\t")

# =========== Fig 6: method comparison bar ===========
methods = [
    ("CheckM2", 0.33, 0.06, 0.105, 2, 4),
    ("Evo2 CS", 0.342, 0.844, 0.4865, 27, 52),
    ("Evo2 WS", 0.432, 0.594, 0.5000, 19, 25),
    ("DNABERT-S CS", 0.633, 0.594, 0.6129, 19, 11),
    ("Evo2 ∩ DNABERT-S", 0.679, 0.594, 0.6333, 19, 9),
    ("Evo2 ∪ DNABERT-S\n(tuned)", 0.731, 0.594, 0.6552, 19, 7),
    ("E ∩ D @P≥0.8", 0.812, 0.406, 0.5417, 13, 3),
]
labs = [m[0] for m in methods]
P = [m[1] for m in methods]; R = [m[2] for m in methods]; F = [m[3] for m in methods]
colors_set = ["#7f7f7f", "#ff7f0e", "#ff7f0e", "#2ca02c", "#9467bd", "#9467bd", "#9467bd"]

x = np.arange(len(methods))
w = 0.27
fig, ax = plt.subplots(figsize=(11, 4.5))
ax.bar(x - w, P, w, label="Precision", color="#1f77b4")
ax.bar(x, R, w, label="Recall", color="#ff7f0e")
ax.bar(x + w, F, w, label="F1", color="#2ca02c")
ax.set_xticks(x); ax.set_xticklabels(labs, rotation=15, ha="right", fontsize=9)
ax.set_ylabel("Score")
ax.set_title("Chimera detection methods — ensemble boosts F1 to 0.66")
ax.legend(loc="upper left")
ax.set_ylim(0, 1.0)
for i, m in enumerate(methods):
    ax.text(i, 0.93, f"TP={m[4]}\nFP={m[5]}", ha="center", fontsize=8,
             bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
# highlight ensemble region
ax.axvspan(3.5, 6.5, alpha=0.08, color="purple")
plt.tight_layout()
fig.savefig(FIG_DIR / "fig6_ensemble_comparison.png", bbox_inches="tight")
plt.close(fig)
print("Fig 6 done")

# =========== Fig 7: Evo2 vs DNABERT-S score scatter ===========
fig, ax = plt.subplots(figsize=(7, 6))
chim = df[df.true_chimera]
non = df[~df.true_chimera]
ax.scatter(non.e_cs, non.d_cs, c="lightgray", s=50, alpha=0.6, label=f"Non-chimera (n={len(non)})", edgecolors="gray", linewidths=0.3)
ax.scatter(chim.e_cs, chim.d_cs, c="#d62728", s=60, alpha=0.85, label=f"True chimera (n={len(chim)})", edgecolors="darkred", linewidths=0.5)
# Mark the UNION decision boundary (E>43.96 OR D>1.80)
ax.axvline(43.96, color="purple", ls="--", lw=1, alpha=0.6)
ax.axhline(1.80, color="purple", ls="--", lw=1, alpha=0.6)
ax.text(45, 0.2, "Union threshold\n(E_CS > 43.96 OR D_CS > 1.80)",
         fontsize=9, color="purple")
ax.set_xlabel("Evo2 CS outlier_score (log scale)")
ax.set_ylabel("DNABERT-S CS outlier_score (log scale)")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_title("Evo2 vs DNABERT-S outlier score\n(non-overlapping detection zones → union helps)")
ax.legend(loc="lower right")
ax.grid(alpha=0.3)
plt.tight_layout()
fig.savefig(FIG_DIR / "fig7_evo2_dnaberts_scatter.png", bbox_inches="tight")
plt.close(fig)
print("Fig 7 done")

print(f"\nFigures in {FIG_DIR}")
