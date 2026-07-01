#!/usr/bin/env python3
"""D6331 real-data validation figure (2-panel).
A: DNABERT-S within-sample max_outlier_score per bin vs CAMI2-tuned thresholds
   -> 0 FP on clean bins + strain-chimera (bin.1.47) undetected (detection floor).
B: bin.1.47 contig composition by best-matching E. coli strain
   -> it IS a genuine 3-strain chimera (confident vs ambiguous).
"""
import os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

LAB = os.path.expanduser("~/evo2-mag/results/D6331_label")
EMB = os.path.join(LAB, "d6331_dnaberts_emb.npz")
PAF = os.path.join(LAB, "bin147_strain.paf")
OUT = os.path.join(LAB, "fig8_d6331.png")
POS = "D6331_mmlong2.bin.1.47"
THR_SINGLE, THR_UNION = 1.57, 1.80

# ---------- Panel A data: recompute within-sample Method C (numpy cosine) ----------
d = np.load(EMB, allow_pickle=True)
E, names, bins = d["embeddings"], d["names"].astype(str), d["bins"].astype(str)
En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-12)
ubins = sorted(set(bins))
cent = np.vstack([En[bins == b].mean(0) for b in ubins])
cent = cent / (np.linalg.norm(cent, axis=1, keepdims=True) + 1e-12)
col = {b: i for i, b in enumerate(ubins)}

def cos_d(a, B):  # cosine distance row a to each row of B
    return 1.0 - B @ a

bin_max, bin_nctg = {}, {}
for b in ubins:
    idx = np.where(bins == b)[0]
    bin_nctg[b] = len(idx)
    scores = []
    for i in idx:
        dC = cos_d(En[i], cent)
        d_own = dC[col[b]]
        d_oth = min(dC[j] for j, bb in enumerate(ubins) if bb != b)
        scores.append(d_own / d_oth if d_oth > 1e-10 else 0.0)
    bin_max[b] = max(scores)

# ---------- Panel B data: bin.1.47 best-strain per contig + confidence ----------
sm = defaultdict(dict)
for line in open(PAF):
    c, s, nm, al = line.split()
    sm[c][s] = sm[c].get(s, 0) + int(nm)
strain_conf = defaultdict(int)   # strain -> confident count
strain_amb = defaultdict(int)    # strain -> ambiguous count
for c, sd in sm.items():
    it = sorted(sd.items(), key=lambda x: -x[1])
    best = it[0]; second = it[1] if len(it) > 1 else (None, 0)
    margin = (best[1] - second[1]) / best[1] * 100 if best[1] > 0 else 0
    if margin >= 0.5:
        strain_conf[best[0]] += 1
    else:
        strain_amb[best[0]] += 1

# ---------- Plot ----------
plt.rcParams.update({"font.size": 11, "axes.spysize": 11} if False else {"font.size": 11})
fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1.25, 1]})

# Panel A
rng = np.random.RandomState(0)
for b in ubins:
    y = bin_max[b]
    if b == POS:
        c, m, s, lab = "#d62728", "D", 130, "strain chimera (bin.1.47)"
    elif bin_nctg[b] > 1:
        c, m, s, lab = "#1f77b4", "o", 90, "clean, multi-contig"
    else:
        c, m, s, lab = "#9aa0a6", "o", 55, "clean, single-contig (score=0 by construction)"
    x = 1 + rng.uniform(-0.12, 0.12)
    axA.scatter(x, y, c=c, marker=m, s=s, edgecolor="k", linewidth=0.5, zorder=3)
axA.axhline(THR_UNION, ls="--", c="#d62728", lw=1.4)
axA.axhline(THR_SINGLE, ls=":", c="#888", lw=1.2)
axA.text(1.43, THR_UNION + 0.03, f"union threshold = {THR_UNION}", color="#d62728", fontsize=8.6, ha="right")
axA.text(1.43, THR_SINGLE + 0.03, f"DNABERT-S F1-opt = {THR_SINGLE}", color="#666", fontsize=8.6, ha="right")
axA.annotate("bin.1.47 = 0.139\n(undetected)", xy=(1.0, 0.139), xytext=(0.60, 0.52),
             fontsize=9, color="#d62728",
             arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2))
axA.text(1.22, 1.02, "0 / 11 clean bins flagged\n(specificity holds)", fontsize=9.3, ha="center",
         color="#1f77b4", bbox=dict(boxstyle="round", fc="#eaf2fb", ec="#1f77b4", alpha=0.95))
axA.set_xlim(0.45, 1.45); axA.set_ylim(-0.08, 2.05)
axA.set_xticks([]); axA.set_ylabel("DNABERT-S within-sample\nmax outlier score")
axA.set_title("A  Threshold transfer to real D6331 MAGs", loc="left", fontweight="bold")
handles = [Patch(fc="#d62728", ec="k", label="strain chimera (bin.1.47)"),
           Patch(fc="#1f77b4", ec="k", label="clean, multi-contig"),
           Patch(fc="#9aa0a6", ec="k", label="clean, single-contig")]
axA.legend(handles=handles, fontsize=8.2, loc="upper left", framealpha=0.9)

# Panel B
strains = ["JM109", "B1109", "B3008"]
conf = [strain_conf.get(s, 0) for s in strains]
amb = [strain_amb.get(s, 0) for s in strains]
xb = np.arange(len(strains))
axB.bar(xb, conf, color="#2ca02c", edgecolor="k", label="confident (margin >0.5%)")
axB.bar(xb, amb, bottom=conf, color="#c7e9c0", edgecolor="k", label="ambiguous (~99% identical)")
for i, s in enumerate(strains):
    tot = conf[i] + amb[i]
    axB.text(i, tot + 0.3, str(tot), ha="center", fontsize=10, fontweight="bold")
axB.set_xticks(xb); axB.set_xticklabels([f"E. coli\n{s}" for s in strains])
axB.set_ylabel("contigs in bin.1.47 (n=26)")
axB.set_ylim(0, max(c + a for c, a in zip(conf, amb)) + 2.5)
axB.set_title("B  bin.1.47 is a genuine multi-strain chimera", loc="left", fontweight="bold")
axB.legend(fontsize=8.2, loc="upper right", framealpha=0.9)

fig.suptitle("Real-data validation (ZymoBIOMICS D6331): specificity holds, but strain-level chimeras fall below the embedding detection floor",
             fontsize=10.5, y=1.01)
fig.tight_layout()
fig.savefig(OUT, dpi=300, bbox_inches="tight")
print("saved", OUT)
print("bin scores:", {b: round(bin_max[b], 3) for b in ubins})
print("strain conf:", dict(strain_conf), "amb:", dict(strain_amb))
