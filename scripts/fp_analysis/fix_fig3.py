#!/usr/bin/env python3
"""Fix Fig 3: GC × coverage heatmap."""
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

meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")
fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)

nonchim = meta[meta.true_chimera == False].copy()
nonchim["flagged"] = nonchim.bin_name.isin(fp_bins).astype(int)

# Bin with explicit bin edges and compute matrix by indexing
gc_edges = [33, 62, 65, 67, 73]
cov_edges = [7, 11.3, 18.1, 32.3, 200]
gc_labels = ["<0.62", "0.62-0.65", "0.65-0.67", ">0.67"]
cov_labels = ["<11.3x", "11.3-18.1x", "18.1-32.3x", ">32.3x"]

mat_rate = np.zeros((len(gc_labels), len(cov_labels)))
mat_count = np.zeros((len(gc_labels), len(cov_labels)), dtype=int)
for i, (glo, ghi) in enumerate(zip(gc_edges[:-1], gc_edges[1:])):
    for j, (clo, chi) in enumerate(zip(cov_edges[:-1], cov_edges[1:])):
        mask = ((nonchim['gc'] >= glo) & (nonchim['gc'] < ghi) &
                (nonchim['cov'] >= clo) & (nonchim['cov'] < chi))
        sub = nonchim[mask]
        mat_count[i, j] = len(sub)
        if len(sub) > 0:
            mat_rate[i, j] = sub.flagged.mean()

fig, ax = plt.subplots(figsize=(6.5, 4.5))
im = ax.imshow(mat_rate, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1, origin="lower")
ax.set_xticks(range(len(cov_labels)))
ax.set_xticklabels(cov_labels)
ax.set_yticks(range(len(gc_labels)))
ax.set_yticklabels(gc_labels)
for i in range(mat_rate.shape[0]):
    for j in range(mat_rate.shape[1]):
        c = mat_count[i, j]
        if c == 0:
            ax.text(j, i, "n/a", ha="center", va="center", color="#666", fontsize=9)
        else:
            ax.text(j, i, f"{100*mat_rate[i,j]:.0f}%\n(n={c})",
                     ha="center", va="center",
                     color="white" if mat_rate[i, j] > 0.5 else "black", fontsize=9)
ax.set_xlabel("Coverage (quartile)")
ax.set_ylabel("GC content (quartile)")
ax.set_title("Evo2 FP rate on non-chimeric bins by GC × Coverage")
plt.colorbar(im, ax=ax, label="FP rate")
plt.tight_layout()
fig.savefig(FIG_DIR / "fig3_gc_cov_heatmap.png", bbox_inches="tight")
plt.close(fig)

print("Fig 3 regenerated. Matrix:")
print(pd.DataFrame(mat_rate, index=gc_labels, columns=cov_labels))
print("\nCounts:")
print(pd.DataFrame(mat_count, index=gc_labels, columns=cov_labels))
