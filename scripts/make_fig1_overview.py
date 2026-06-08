#!/usr/bin/env python3
"""Fig 1 — study overview + multi-factor FP diagnosis + cross-architecture ensemble.
Draft schematic (matplotlib). Polish in BioRender before submission if desired.
Numbers locked to manuscript/AUDIT-canonical-numbers.md.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})

fig = plt.figure(figsize=(11, 9))
gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.15, 1.0], hspace=0.45, wspace=0.25)

def box(ax, x, y, w, h, text, fc, ec="#333333", fs=9, bold=False):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02",
                       fc=fc, ec=ec, lw=1.2)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center",
            fontsize=fs, fontweight="bold" if bold else "normal", wrap=True)

def arrow(ax, x1, y1, x2, y2, color="#333333"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                 mutation_scale=14, lw=1.4, color=color))

# ---------- Panel A: pipeline ----------
axA = fig.add_subplot(gs[0, :]); axA.set_xlim(0, 10); axA.set_ylim(0, 2.2); axA.axis("off")
axA.text(0.05, 2.05, "A  Benchmark pipeline", fontsize=12, fontweight="bold")
box(axA, 0.1, 0.7, 1.55, 0.8, "CAMI2 Nanopore\n21 samples\n356 genomes", "#e8f0fe")
box(axA, 1.95, 0.7, 1.55, 0.8, "mmlong2 binning\n131 MAGs\n(HQ 52 / MQ 79)", "#e8f0fe")
box(axA, 3.8, 1.15, 1.7, 0.55, "Evo2  4096d\n(7B, autoregressive)", "#fde8e8")
box(axA, 3.8, 0.45, 1.7, 0.55, "DNABERT-S  768d\n(117M, contrastive)", "#e8f6e8")
box(axA, 5.85, 0.7, 1.7, 0.8, "Method C\nembedding-distance\nchimera scoring", "#fff4e0")
box(axA, 7.9, 0.7, 1.95, 0.8, "Per-bin labels\n32 true chimeras\n(read-map majority)", "#ede8fe")
arrow(axA, 1.65, 1.1, 1.95, 1.1)
arrow(axA, 3.5, 1.1, 3.8, 1.42); arrow(axA, 3.5, 1.1, 3.8, 0.72)
arrow(axA, 5.5, 1.42, 5.85, 1.2); arrow(axA, 5.5, 0.72, 5.85, 1.0)
arrow(axA, 7.55, 1.1, 7.9, 1.1)

# ---------- Panel B: multi-factor FP diagnosis ----------
axB = fig.add_subplot(gs[1, :]); axB.set_xlim(0, 10); axB.set_ylim(0, 2.6); axB.axis("off")
axB.text(0.05, 2.45, "B  Multi-factor false-positive diagnosis (Evo2, 52 FP bins)",
         fontsize=12, fontweight="bold")
box(axB, 0.1, 1.0, 1.5, 0.7, "52 Evo2\nfalse positives", "#fde8e8", bold=True)
factors = [
    ("Cross-sample\nsame-species\n50%", "#fff4e0", 2.0),
    ("Low coverage\n76% FP @ <11x", "#fff4e0", 2.0),
    ("AT-rich GC\n95% FP @ <0.62", "#fff4e0", 2.0),
    ("Pseudomonas_E /\nRhizobium\n50% of FP", "#fff4e0", 2.0),
]
x = 2.0
for txt, fc, _ in factors:
    box(axB, x, 1.55, 1.85, 0.85, txt, fc)
    arrow(axB, 1.6, 1.45, x + 0.92, 1.55)
    x += 2.0
box(axB, 2.0, 0.15, 7.7, 0.7,
    "Converge → one failure mode:  large bins of closely-related mid-GC Proteobacteria at low coverage",
    "#ffe0e0", bold=True)
for xc in (2.92, 4.92, 6.92, 8.85):
    arrow(axB, xc, 1.55, 5.85, 0.85, color="#999999")
box(axB, 8.05, 1.0, 1.7, 0.7, "MGE hypothesis\nREJECTED\n(Fisher, 2/52)", "#eeeeee")

# ---------- Panel C: ensemble ----------
axC = fig.add_subplot(gs[2, :]); axC.set_xlim(0, 10); axC.set_ylim(0, 2.2); axC.axis("off")
axC.text(0.05, 2.05, "C  Cross-architecture ensemble", fontsize=12, fontweight="bold")
box(axC, 0.4, 1.15, 2.4, 0.7, "Evo2 (sensitive)\nF1 0.487 · P 0.34 · R 0.84", "#fde8e8")
box(axC, 0.4, 0.3, 2.4, 0.7, "DNABERT-S (specific)\nF1 0.613 · P 0.63 · R 0.59", "#e8f6e8")
box(axC, 3.5, 0.72, 2.3, 0.8,
    "Union @ tuned thr\nEvo2>43.96 OR\nDNABERT-S>1.80", "#fff4e0", bold=True)
box(axC, 6.5, 0.72, 3.1, 0.8,
    "F1 0.655 · P 0.73 · R 0.59\n7 FP (-86% vs Evo2)\nlow CV variance (stability)",
    "#eef0ff", bold=True)
arrow(axC, 2.8, 1.5, 3.5, 1.25); arrow(axC, 2.8, 0.65, 3.5, 1.0)
arrow(axC, 5.8, 1.12, 6.5, 1.12)

fig.suptitle("Cross-architecture ensembling of DNA foundation models for chimera detection",
             fontsize=13, fontweight="bold", y=0.985)
out = "/Users/minseokim/Documents/Obsidian Vault/03_Projects/Evo2-MAG/manuscript/figures/fig1_overview.png"
fig.savefig(out, dpi=300, bbox_inches="tight")
print("saved", out)
