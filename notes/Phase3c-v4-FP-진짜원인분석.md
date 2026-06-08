---
tags:
  - Evo2
  - MAG
  - CAMI2
  - chimera-detection
  - FP-diagnosis
  - 결과
created: 2026-04-17
parent: "[[Phase3c-v3-FP-MGE-해부]]"
status: 결과 확정
---

# Phase 3c-v4: FP 52개의 진짜 원인 다중요인 분석

> [!abstract] 요약
> Phase 3c-v3에서 MGE 가설이 기각된 후, **7개 추가 가설을 전수 검증**.
> 결론: FP는 단일 원인이 아니라 **5개 factor의 수렴** —
> (1) cross-sample 근연종(50%), (2) low-cov(76% in Q1), (3) GC bias(95% in Q1),
> (4) 특정 taxa(Pseudomonas_E/Rhizobium), (5) centroid 대표성.
> Within-sample fix만으로 **FP -52% (52→25), Precision +26% (0.34→0.43)** 달성.

---

## 전수 검증 결과 테이블

| 가설 ID | 내용 | 결과 | 핵심 수치 |
|---------|------|------|----------|
| H-A | Phylogenetic confusion level | ✅ 강 | FP nearest_other Mash median 0.026 (same species) vs TP 0.150 (genus) |
| H-B | rRNA/tRNA/CDS density (within-genome heterogeneity) | ✅ 중 | FP bakta_16s 0.88 vs OTHER 1.88 — FP는 fragmented assembly |
| H-C | 대안 스코어링 (log-ratio, d_own abs) | ⚠️ 미미 | d_own(max) F1 0.468 vs ratio 0.462 |
| H-D | Centroid 대표성 | ✅ 부분 | FP/TP 분산 0.02 vs OTHER 0.01 (p=1.3e-8) |
| H-E | Coverage | ✅ **강** | **cov Q1(7-11x): 76% FP**, Q4(>32x): 32% FP |
| H-F | Strain variation | ❌ | Gold standard이 strain 변이 정상 처리 |
| H-G | GC bias | ✅ **강** | **GC Q1(<61%): 95% FP**, Q4(>67%): 40% FP |

---

## 1. Cross-sample 근연종 비교 artifact (H-A)

Method C outlier_score = d_own / d_nearest_other. CAMI2는 같은 species가 여러 샘플에 반복되므로 **"자기 bin centroid보다 같은 species의 다른 샘플 bin centroid에 더 가까움"** 현상이 일상적.

### FP outlier 분해

```
49.3% — cross-sample, SAME species (Mash ≤ 0.05)
49.2% — cross-sample, DIFF species (but often close)
 1.4% — same-sample
```

### Mash distance 분포

| Phylo distance | FP outliers | TP outliers |
|----------------|-------------|-------------|
| same-strain (≤0.01) | **33.9%** | 11.2% |
| same-species (0.01-0.05) | 16.5% | 29.8% |
| same-genus (0.05-0.15) | 4.3% | 9.4% |
| same-family (0.15-0.25) | 9.9% | 15.6% |
| distant (>0.25) | 35.5% | 34.0% |
| **median Mash** | **0.026** | **0.150** |

**결정적**: TP의 nearest_other는 median 0.15 (genus level), FP는 0.026 (same species) — **6배 phylogenetically 더 가까움**.

### 상위 cross-flag 쌍

- Otu3.0 ↔ Otu14.0: 164회 (양방향)
- Otu3.0 ↔ Otu18.1: 98회
- Otu3.0 ↔ Otu21.0: 51회

Otu3을 중심으로 근연종 클러스터.

### Fix: within-sample constraint

```
Cross-sample (original): TP=27 FP=52 P=0.342 R=0.844 F1=0.487
Within-sample:           TP=19 FP=25 P=0.432 R=0.594 F1=0.500
                         FP -52%, P +26%, F1 +2.8%, R -30%
```

Precision 개선 / Recall 희생의 trade-off.

---

## 2. Low-coverage assembly 노이즈 (H-E)

Low-coverage contig은 long-read assembly에서 error-rich → composition 왜곡 → noisy embedding.

| Cov quartile | 범위 | FP 비율 |
|--------------|------|---------|
| Q1 (low) | 7.2 - 11.3x | **76% (19/25)** |
| Q2 | 11.3 - 18.1x | 44% (11/25) |
| Q3 | 18.9 - 32.2x | 58% (14/24) |
| Q4 (high) | 32.4 - 162x | 32% (8/25) |

FP bins: cov median **15.5x** (bimodal, 7-163 range)
TP bins: cov median **10.4x** (일관된 low — 진짜 chimera는 assembly 어려운 low-cov에서 발생)
OTHER: cov median 20.8x (high)

**Fix 후보**: cov-stratified threshold — low-cov bin에 더 엄격한 score threshold 적용.

---

## 3. GC bias: Evo2 embedding의 맹점 (H-G)

| GC quartile | 범위 | FP 비율 |
|-------------|------|---------|
| Q1 (low) | 0.34 - 0.61 | **95% (20/21)** |
| Q2 | 0.62 - 0.65 | 69% (18/26) |
| Q3 | 0.65 - 0.67 | 33% (6/18) |
| Q4 (high) | 0.67 - 0.73 | 40% (8/20) |

**Low-GC non-chimeric bin은 95% FP로 flag!**

Evo2 pre-training data 분포가 균형적이라고 알려져 있으나, mid/low-GC Proteobacteria (AT-favoring Rhizobiaceae, 일부 Pseudomonadaceae)에 대한 embedding 해상도 약함 가능성.

---

## 4. Taxa-specific 편향 (Pseudomonas_E, Rhizobium)

| 속 (genus) | FP | TP | OTHER | FP 비율 |
|-----------|-----|-----|-------|---------|
| **Pseudomonas_E** | **15** | 4 | 3 | **68%** |
| **Rhizobium** | **11** | 5 | 0 | **69%** (100% flagged) |
| Mesorhizobium | 6 | 2 | 1 | 67% |
| Duganella | 4 | 0 | 2 | 67% |
| Acidovorax | 3 | 8 | 1 | 25% |
| Cupriavidus | 2 | 1 | 14 | 12% |
| Streptomyces | 4 | 3 | 14 | 19% |

**FP의 30% (15/52)가 Pseudomonas_E 속, 21% (11/52)가 Rhizobium**. 두 속은 CAMI2에서 여러 샘플 반복 등장 + 근연종 동시 존재.
Streptomyces/Cupriavidus (다른 계통)는 OTHER가 다수 — Evo2가 잘 다룸.

---

## 5. Fragmentation 신호 (H-B)

| 지표 | FP | TP | OTHER |
|------|----|----|----|
| bakta_16s (rRNA 개수) | **0.88** | 0.78 | **1.88** |
| bakta_23s | 0.83 | 0.74 | 1.85 |
| bakta_cds_hyp (hypothetical CDS) | **1,474** | 2,381 | 852 |
| bakta_cds_dens | 81.9 | 78.2 | 86.0 |

FP bin은:
- **rRNA operon 수가 OTHER의 절반** → assembly fragmented로 rRNA 영역 분리되거나 마진에 위치
- **hypothetical CDS가 OTHER의 1.7배** → 덜 특징적인 서열
- CDS density도 소폭 낮음

TP와의 비교는 애매. 주로 FP vs OTHER (TN/FN) 비교에서 차이 선명.

---

## 통합 진단: 왜 이 52개 bin이 FP가 되었나

```
┌─────────────────────────────────────────────┐
│  FP는 단일 원인이 아니라 다중 요인 수렴      │
│                                             │
│  ┌────────────────────────┐                │
│  │ Pseudomonas_E/Rhizobium│  여러 샘플에   │
│  │ 등 근연종 계열 bin     │─ 반복 등장     │
│  └────────────────────────┘                │
│           ↓                                │
│  ┌────────────────────────┐                │
│  │ Cross-sample comparison│ nearest_other  │
│  │                        │= 같은 species  │
│  └────────────────────────┘                │
│           ↓                                │
│  ┌────────────────────────┐                │
│  │ Low-cov assembly       │ 노이즈가 많은  │
│  │ (7-11x 영역)          │ composition    │
│  └────────────────────────┘                │
│           ↓                                │
│  ┌────────────────────────┐                │
│  │ Mid/low GC             │ Evo2 embedding │
│  │ (Proteobacteria)       │ 해상도 약함    │
│  └────────────────────────┘                │
│           ↓                                │
│  ┌────────────────────────┐                │
│  │ Fragmented assembly    │ rRNA 부족,    │
│  │ (large bin, many CDS)  │ 많은 hyp CDS   │
│  └────────────────────────┘                │
│           ↓                                │
│  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━             │
│  Method C가 max_outlier > 10.19로 flag    │
│  → 52 FP                                   │
└─────────────────────────────────────────────┘
```

---

## 논문 각도 (확정적으로 풍부해짐)

### 메인 스토리
*"Foundation model embedding distance for metagenomic chimera detection fails under a multi-factor regime: cross-sample phylogenetic redundancy, low-coverage noise, GC bias, and taxa-specific embedding weakness. Within-sample constraint resolves 50% of FPs; combined cov-GC-stratified thresholds can further improve precision."*

### Figures (생성됨)

**Fig 2 — Phylogenetic distance of nearest-other bin** (Mash histogram)

![[fig2_mash_histogram.png]]

> FP outliers (n=2070)의 nearest-other bin은 Mash distance <0.05 (same species/strain)에 극적으로 집중. TP outliers (n=1119)는 genus-family 수준(0.15-0.22)으로 훨씬 distant. → **Evo2는 species-level 정체성은 잘 인코딩하나, 같은 species의 다른 sample bin을 "남의 bin"으로 잘못 감지**하여 FP 발생.

**Fig 3 — Evo2 FP rate on non-chimeric bins by GC × Coverage**

![[fig3_gc_cov_heatmap.png]]

> 4×4 heatmap. **Low GC (<0.62) × 모든 coverage에서 50-100% FP**. High GC (>0.67) × high-cov(>18x)에선 0% FP. 대각선 패턴 — **low-cov는 모든 GC에서 불리** (<11.3x에서 전반적으로 50-100% FP). Evo2는 AT-rich + 저커버리지 공간에서 특히 약함.

**Fig 4 — Bin classification by genus (top 8 FP contributors)**

![[fig4_taxa_breakdown.png]]

> Stacked bar. Pseudomonas_E (n=22, 68% FP), Rhizobium (n=16, 69% FP), Mesorhizobium (67% FP)가 FP 대부분 차지. 반면 Streptomyces (n=21, 19% FP)와 Cupriavidus (n=17, 12% FP)는 주로 OTHER. → **Evo2는 Pseudomonadaceae / Rhizobiaceae 구분에 시스템적 실패**.

**Fig 5 — Chimera detection methods compared**

![[fig5_method_comparison.png]]

> Precision/Recall/F1 전 method. **DNABERT-S CS (117M params)가 F1 0.613으로 Evo2 CS 0.506 (7B params)를 능가**. FP: Evo2 CS 52 → DNABERT-S CS 11 (-79%). 파라미터 수가 task 성능 보장 아님. CheckM2는 Recall 0.06로 크게 밑.

### Actionable contributions
1. Within-sample centroid constraint
2. Cov-stratified score threshold
3. GC-aware interpretation guide
4. Taxa-wise caveat ("Evo2 struggles with closely-related Proteobacteria community")

---

## 출력 파일 (lab101:~/results/fp_analysis/)

- `fp_classification.tsv` — MGE classification (기각된 H3)
- `contig_characterization.tsv` — per-contig length/GC/mapping
- `fp_nearest_other_analysis.tsv` — cross-sample breakdown
- `bin_dispersion.tsv` — within-bin pairwise dispersion
- `bin_metadata_merged.tsv` — 131 bins × mmlong2 metadata (cov/gc/taxa/rRNA)
- `chimera_embedding_bins_ws.tsv` — within-sample Method C 결과
- `mash/pairwise.tsv` — 131×131 Mash distance matrix
- `genomad/` — geNomad end-to-end (plasmid/virus)

## 실행 스크립트 (~/evo2-mag/scripts/fp_analysis/)

- `00_make_fp_list.py` — FP/TP bin 리스트
- `01_classify_fps.py` — MGE Fisher enrichment (H3 기각 단계)
- `02_characterize_outliers.py` — length/GC/unmapped per contig
- `03_why_fp.py` — cross-sample nearest_other 분석
- `04_fp_deeper.py` — bin dispersion + absolute distance
- `05_mash_sketch.sh` — Mash pairwise
- `06_all_hypotheses.py` — H-A/C/D/G 통합
- `07_hb_he_integrate.py` — H-B/H-E + taxa

---

## 관련 노트

- [[Phase3c-v2-키메라-탐지-개선계획]] — Method C (F1 0.487) 유래
- [[Phase3c-v3-FP-MGE-해부]] — MGE 가설 기각 과정
- [[03_Projects/Cucurbit-박과류 과제/00_STATUS]] (03_Projects/Evo2-MAG/) — 대시보드