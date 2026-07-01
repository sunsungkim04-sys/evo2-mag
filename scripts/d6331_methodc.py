#!/usr/bin/env python3
"""D6331 within-sample Method C 채점 + CAMI2 임계값 transfer.
outlier_score = d_own / d_nearest_other (cosine). bin flag = max_outlier_score > thr.
CAMI2 튜닝 임계값: DNABERT-S 단독 F1-opt=1.57, union 성분=1.80.
D6331 라벨: bin.1.47=strain-chimera(positive), 나머지=clean(negative).
"""
import os
import numpy as np
from sklearn.metrics.pairwise import cosine_distances

EMB = os.path.expanduser("~/evo2-mag/results/D6331_label/d6331_dnaberts_emb.npz")
THRS = {"single_F1opt_1.57": 1.57, "union_1.80": 1.80}
POSITIVE_BIN = "D6331_mmlong2.bin.1.47"  # strain-chimera

d = np.load(EMB, allow_pickle=True)
embs, names, bins = d["embeddings"], d["names"].astype(str), d["bins"].astype(str)
print(f"로딩: {embs.shape}, {len(set(bins))} bins, {len(names)} contigs")

uniq_bins = sorted(set(bins))
# bin centroid
cent = {b: embs[bins == b].mean(axis=0) for b in uniq_bins}
cent_mat = np.vstack([cent[b] for b in uniq_bins])
b2col = {b: i for i, b in enumerate(uniq_bins)}

# per-contig outlier_score
rows = []
for i, (nm, bn) in enumerate(zip(names, bins)):
    dC = cosine_distances(embs[i:i+1], cent_mat)[0]  # dist to all bin centroids
    d_own = dC[b2col[bn]]
    others = [dC[j] for j, b in enumerate(uniq_bins) if b != bn]
    d_other = min(others) if others else np.nan
    score = (d_own / d_other) if (d_other and d_other > 1e-10) else 0.0
    rows.append((bn, nm, d_own, d_other, score))

# per-bin aggregate
print(f"\n{'bin':28s} {'n':>3s} {'max_outlier':>11s} {'mean':>7s}  {'label':8s} flags")
bin_max = {}
for b in uniq_bins:
    sc = [r[4] for r in rows if r[0] == b]
    mx = max(sc); mn = float(np.mean(sc))
    bin_max[b] = mx
    label = "CHIMERA" if b == POSITIVE_BIN else "clean"
    fl = ",".join(k for k, t in THRS.items() if mx > t) or "-"
    print(f"{b:28s} {len(sc):3d} {mx:11.3f} {mn:7.3f}  {label:8s} {fl}")

# specificity / sensitivity summary
print("\n=== CAMI2 임계값 transfer 결과 ===")
clean = [b for b in uniq_bins if b != POSITIVE_BIN]
for name, thr in THRS.items():
    fp = sum(1 for b in clean if bin_max[b] > thr)
    pos_flag = bin_max.get(POSITIVE_BIN, 0) > thr
    print(f"  thr={name:18s} ({thr}): clean bin 오탐(FP)={fp}/{len(clean)}, "
          f"bin.1.47(strain-chimera) 검출={'YES' if pos_flag else 'NO'} (score={bin_max.get(POSITIVE_BIN,0):.3f})")
print(f"\n참고: 단일-contig bin {sum(1 for b in uniq_bins if (bins==b).sum()==1)}개는 d_own=0 → 구조적으로 flag 불가(자명 음성).")
print(f"실질 판별 대상 multi-contig bin: {[b for b in uniq_bins if (bins==b).sum()>1]}")
