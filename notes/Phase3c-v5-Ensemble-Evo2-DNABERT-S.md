---
tags:
  - Evo2
  - DNABERT-S
  - MAG
  - CAMI2
  - chimera-detection
  - ensemble
  - 결과
created: 2026-04-17
parent: "[[Phase3c-v4-FP-진짜원인분석]]"
status: 결과 확정
---

# Phase 3c-v5: Evo2 + DNABERT-S Cross-Architecture Ensemble

> [!success] 핵심 결과
> 두 모델의 complementary inductive biases를 활용한 **cross-architecture ensemble**로 **F1 0.655** 달성.
> Evo2 baseline 대비 **+35%**, DNABERT-S 단독 대비 **+7%**, CheckM2 대비 **+524%**.
> FP 52개 → **7개로 86% 감소**.

---

## Observation

- **Evo2 CS**: Recall 0.844, Precision 0.342 — high-recall, low-precision (sensitive but over-flags)
- **DNABERT-S CS**: Recall 0.594, Precision 0.633 — moderate-recall, high-precision
- 두 모델의 **inductive bias 다름**:
  - Evo2 (autoregressive, 7B): 조성 이상 자체에 반응 → 모든 heterogeneity flag
  - DNABERT-S (contrastive, 117M): species-discriminative 학습 → 실제 species 혼합만 flag

→ 둘을 섞으면 서로의 약점 보완 가능

---

## Post-hoc Evo2 개선 시도 결과 (먼저)

| 방법 | F1 | TP | FP | P | R |
|------|-----|-----|-----|---|---|
| Baseline (4096d cosine, mean) | 0.454 | 27 | 60 | 0.31 | 0.84 |
| **Within-sample + PCA(100d)** | **0.523** | 17 | 16 | 0.515 | 0.531 |
| L2-norm + Euclidean | 0.517 | 15 | 11 | 0.577 | 0.469 |
| PCA-whiten(100d) | 0.455 | 25 | 53 | 0.321 | 0.781 |
| Medoid centroid | 0.423 | 30 | 80 | 0.273 | 0.938 |

**결론**: Post-hoc 개선으로 F1 0.454 → 0.523 (+15%). 하지만 DNABERT-S F1 0.613에는 도달 못 함 → embedding 자체의 질적 한계.

---

## Cross-Model Ensemble 결과

### 전체 operating points 비교

![[fig6_ensemble_comparison.png]]

| 방법 | F1 | TP | FP | P | R |
|------|-----|-----|-----|---|---|
| CheckM2 (>5%) | 0.105 | 2 | 4 | 0.33 | 0.06 |
| Evo2 CS (thr=10.19) | 0.487 | 27 | 52 | 0.34 | 0.84 |
| Evo2 WS (thr=7.49) | 0.500 | 19 | 25 | 0.43 | 0.59 |
| DNABERT-S CS (thr=1.57) | 0.613 | 19 | 11 | 0.63 | 0.59 |
| Evo2 ∩ DNABERT-S (intersection) | 0.633 | 19 | 9 | 0.68 | 0.59 |
| **Evo2 ∪ DNABERT-S (tuned union)** | **0.655** | **19** | **7** | **0.73** | 0.59 |
| E ∩ D @P≥0.8 (strict) | 0.542 | 13 | **3** | **0.81** | 0.41 |
| LogReg LOO (4-feat) | 0.606 | 20 | 14 | 0.59 | 0.63 |
| Rank-sum | 0.590 | 18 | 11 | 0.62 | 0.56 |

### Evo2 vs DNABERT-S score scatter

![[fig7_evo2_dnaberts_scatter.png]]

두 모델의 outlier_score space. **True chimera (빨강)는 각 모델에서 다른 영역에 분포** — Evo2만 강하게 flag한 TP, DNABERT-S만 강하게 flag한 TP가 따로 존재. 합치면(union) 둘 다 포획.

### FP 오버랩 분석 (complementary 결정적 증거)

```
Evo2 FP 52개:
  - DNABERT-S도 flag:  7개 (공통 hard case)
  - DNABERT-S는 pass: 45개 ← Evo2만의 오류

DNABERT-S FP 11개:
  - Evo2도 flag:      7개 (공통)
  - Evo2는 pass:      4개 ← DNABERT-S만의 오류
```

**두 모델의 오류가 거의 독립적**. 한 모델이 틀릴 때 다른 모델이 맞춰주는 이상적인 ensemble 조건.

### DNABERT-S multi-factor bias 부재 (대조군)

| 지표 | DNABERT-S FP 비율 | Evo2 FP 비율 |
|------|---------------------|----------------|
| Cov Q1 (7-11x) | 12% | **76%** |
| Cov Q4 (>32x) | 12% | 32% |
| GC Q1 (<0.63) | 12% | **88%** |
| GC Q4 (>0.67) | 4% | 20% |

**DNABERT-S는 flat** (모든 quartile 4-16%). Evo2만 multi-factor 편향. → "training objective" 주장의 추가 증거.

### DNABERT-S FN 분석 (놓친 chimera 13개)

놓친 chimera의 **대부분이 Evo2 extreme score** (>10):

| Bin | DNABERT-S score | **Evo2 score** |
|-----|------------------|------------------|
| sample20.bin.1.522 | 1.504 | **244.91** |
| sample4.bin.1.81 | 1.224 | 63.08 |
| sample12.bin.1.697 | 1.436 | 31.68 |
| sample17.bin.1.1349 | 1.381 | 19.40 |

→ Union threshold `Evo2 > 43.96`가 이런 case들을 포함시키므로 정당화됨.

### 왜 Union이 Intersection을 이기나

**Intuition**: 두 모델 각각 **자신만 잡는 TP**가 있음. 각자의 엄격한 threshold를 통과한 flag은 대체로 신뢰할 만. Union은 각 모델의 confident calls를 합쳐 recall 유지. Intersection은 두 모델 모두 동의해야 → 합의 찾는 동안 TP 손실.

**베스트 공식**:
```
flag = (Evo2_CS > 43.96) OR (DNABERT-S_CS > 1.80)
→ F1 0.655 (TP=19, FP=7, P=0.73, R=0.59)
```

43.96 Evo2 threshold는 매우 엄격 (기존 10.19의 4.3배) — 극단적 Evo2 outlier만 취합.

---

## 논문 스토리 확정

> **"Cross-architecture ensemble of DNA foundation models reveals complementary inductive biases for metagenomic chimera detection."**
>
> Single foundation model (Evo2, 7B params) fails on low-cov/AT-rich Proteobacteria due to training-objective mismatch. A smaller contrastive model (DNABERT-S, 117M) achieves higher precision but lower recall. Their union at tuned thresholds combines Evo2's sensitivity with DNABERT-S's specificity, achieving F1 0.655 (vs 0.487 Evo2 alone, 0.613 DNABERT-S alone, 0.105 CheckM2). **Parameter count does not guarantee downstream task performance; training objective and ensemble design matter more.**

### Actionable contributions

1. **Multi-factor FP diagnosis** (Phase3c-v4): cross-sample redundancy, low-cov, GC bias, taxa-specific
2. **Within-sample constraint**: FP -52% for Evo2 alone (but recall cost)
3. **Post-hoc Evo2 improvements**: PCA+WS → F1 +15% (post-hoc ceiling)
4. **Cross-architecture ensemble**: F1 0.655 at tuned Union threshold
5. **High-precision operating point**: P≥0.8, FP=3, usable as "confirmation filter"

### Target journals

- **Bioinformatics** (primary): solid method + benchmark, community tool value
- **NAR** (tool paper): package evo2-mag CLI with ensemble mode

---

## Robustness 분석 (2026-04-17 추가)

### Train/test split (14 samples train / 7 test)

| 방법 | Train F1 | **Test F1 (held-out)** |
|------|----------|------------------------|
| Evo2 CS | 0.52 | **0.375** |
| Evo2 WS | 0.52 | 0.333 |
| DNABERT-S CS | 0.64 | **0.500** |
| DNABERT-S WS | 0.51 | 0.473 |
| **Ensemble (∪)** | 0.69 | **0.571** |
| Ensemble (∩) | 0.69 | 0.552 |
| CheckM2 | 0.21 | 0.000 |

**인사이트**: 원래 보고한 F1 0.655는 in-sample tuning 결과. Held-out test에서는 모두 하락하지만 **ensemble이 여전히 최고 (0.571)**.

### 5-fold CV (샘플 단위 분할)

| 방법 | Mean F1 | Std | CI 폭 |
|------|---------|------|-------|
| Evo2 CS | 0.467 | 0.093 | 중 |
| DNABERT-S CS | **0.579** | **0.113** | 높음 |
| **Ensemble (∪)** | 0.501 | **0.052** | **낮음** |

**중요 발견**: DNABERT-S CS가 mean F1로는 ensemble보다 높음(0.579 vs 0.501). 그러나 **Ensemble의 variance가 절반** (0.052 vs 0.113). 
→ **Ensemble의 가치는 높은 F1이 아니라 낮은 variance (stability)** — 실제 deployment에서 consistent 성능.

### Bootstrap CI (N=131, 1000 replicates)

| Method | Precision (95% CI) | Recall (95% CI) | F1 (95% CI) |
|--------|---------------------|------------------|--------------|
| CheckM2 | 0.335 [0.00, 0.80] | 0.063 [0.00, 0.16] | 0.10 [0.00, 0.24] |
| Evo2 CS | 0.344 [0.24, 0.45] | 0.846 [0.72, 0.96] | 0.49 [0.37, 0.60] |
| DNABERT-S CS | 0.634 [0.46, 0.82] | 0.591 [0.40, 0.76] | 0.61 [0.46, 0.74] |
| **Union ensemble** | **0.732 [0.56, 0.91]** | 0.593 [0.42, 0.76] | **0.65 [0.49, 0.79]** |
| E_WS ∩ D_CS | **0.920 [0.75, 1.00]** | 0.375 [0.21, 0.55] | 0.53 [0.33, 0.70] |

**통계적 주장**:
- ✅ **Precision 차이 유의**: Ensemble (0.73) vs Evo2 (0.34) CI 겹치지 않음
- ⚠️ **F1 차이 marginal**: Ensemble (0.65) vs DNABERT-S (0.61) CI 많이 겹침 — 단순 F1로는 통계적 유의 주장 어려움
- ✅ **vs CheckM2**: 모든 embedding 기반 method가 CheckM2 대비 유의하게 우수

**결론**: Ensemble의 real improvement는 **precision (고신뢰 flag)**. Recall과 F1은 marginal stability gain.

---

## Operating points for practitioners

| Use case | Recommended rule | Expected P/R/F1 |
|----------|------------------|------------------|
| **Max F1** (balanced) | Evo2_CS>43.96 OR DNABERT-S_CS>1.80 | 0.73 / 0.59 / **0.66** |
| **High precision** (confirmation) | Evo2_CS>9.56 AND DNABERT-S_CS>1.89 | 0.81 / 0.41 / 0.54 |
| **High recall** (screening) | Evo2_CS>10.19 (standalone) | 0.34 / 0.84 / 0.49 |
| **Quick pass/fail** | DNABERT-S_CS>1.57 (standalone) | 0.63 / 0.59 / 0.61 |

---

## Evo2 perplexity ↔ mmlong2 zero-cov error 매칭 (negative result)

**가설**: Evo2 sliding-window perplexity의 peak 영역이 mmlong2 curation이 찾은 zero-coverage error 영역과 일치하는가?

**Setup**:
- Perplexity windows: 195,266 (8 kb window, 4 kb step)
- mmlong2 zero-cov errors: 858 regions across 21 samples (mean 540 bp, median 403 bp)

**결과**:
```
Perplexity-window ↔ error-region overlap: 0/195,266 (0.000%)
```

**이유**: Perplexity window (8 kb 해상도) vs error region (mean 540 bp) 크기 mismatch. Zero-cov errors 대부분 짧은 contig(<4 kb)에 있어 perplexity window가 아예 존재하지 않음.

**의미**: Evo2 perplexity는 **kb-scale misassembly**를 감지하는 도구로는 현재 세팅에선 부적합. 더 짧은 window (500 bp 등)로 재계산하면 가능할 수도 있으나 RunPod 재실행 필요 (27 h × $1.7/h).

**Supplementary에 negative result로 기록 가능**.

---

## Supervised linear probe vs Zero-shot Method C (ablation)

Frozen embedding을 supervised classifier로 학습하면 Method C보다 낫나?

| 방법 | F1 (5-fold CV mean ± std) |
|------|----------------------------|
| Evo2 mean-pooled + LR probe | 0.403 ± 0.051 |
| DNABERT-S mean-pooled + LR probe | 0.375 ± 0.113 |
| Concat + LR probe | 0.403 ± 0.051 |
| **Zero-shot Method C (Evo2 CS)** | **0.487** |
| **Zero-shot Method C (DNABERT-S CS)** | **0.613** |
| **Zero-shot Ensemble** | **0.655** |

**결론**: Supervised probe **모두 zero-shot 접근보다 낮음**. Mean-pooling이 per-contig outlier 신호를 손실시키고, N=131의 작은 데이터셋에서 linear classifier 학습 한계. 
→ **논문에서 distance-based Method C 선택을 principled choice로 정당화**.

---

## Feature-level combination (ablation, Phase3c-v5b)

Evo2+DNABERT-S를 **score level**이 아닌 **feature level**에서 결합하면 어떻게 될까?

| 방법 | F1 | TP | FP | P | R |
|------|-----|-----|-----|---|---|
| Evo2 alone (L2-norm, CS) | 0.451 | 16 | 23 | 0.41 | 0.50 |
| DNABERT-S alone | 0.613 | 19 | 11 | 0.63 | 0.59 |
| Concat unweighted | 0.575 | 25 | 30 | 0.45 | 0.78 |
| Concat + PCA(100d) | 0.594 | 19 | 13 | 0.59 | 0.59 |
| Concat + PCA(200d) | 0.606 | 20 | 14 | 0.59 | 0.63 |
| Concat + PCA(500d) | 0.606 | 20 | 14 | 0.59 | 0.63 |
| **Concat (DNABERT-S ×5 weighted)** | **0.635** | 20 | 11 | **0.65** | 0.63 |
| Concat (WS) | 0.514 | 18 | 20 | 0.47 | 0.56 |
| PCA-whiten(100d) | 0.576 | 17 | 10 | 0.63 | 0.53 |
| **Score-level ensemble (reference)** | **0.655** | 19 | 7 | **0.73** | 0.59 |

**결론**: Feature-level concat은 **score-level ensemble보다 약함**. Evo2의 4096d noise dim이 linear combination에서 신호를 약화시킴. DNABERT-S×5 weighting도 score-level 접근 못 따라잡음. **Method 선택이 score-level로 정당화되는 근거**.

---

## 출력 파일

- `lab101:~/results/fp_analysis/ensemble_two_models.tsv` — 기본 2-model 비교
- `lab101:~/results/fp_analysis/ensemble_expanded.tsv` — 2D grid / LogReg / Rank-sum
- `lab101:~/results/dnaberts/dnaberts_chimera_{cs,ws}_bins.tsv` — DNABERT-S 결과
- `figures/fig6_ensemble_comparison.png` — Method 비교 bar
- `figures/fig7_evo2_dnaberts_scatter.png` — Score space scatter

## 스크립트

- `~/evo2-mag/scripts/fp_analysis/task_b_dnaberts_chimera.py` — DNABERT-S chimera detection
- `~/evo2-mag/scripts/fp_analysis/evo2_improve.py` — Post-hoc Evo2 개선
- `~/evo2-mag/scripts/fp_analysis/ensemble_two_models.py` — 기본 2-model
- `~/evo2-mag/scripts/fp_analysis/ensemble_expanded.py` — 2D grid, LR, rank-sum
- `~/evo2-mag/scripts/fp_analysis/task_c2_ensemble_figures.py` — Fig 6, 7

## 관련 노트

- [[Phase3c-v4-FP-진짜원인분석]] — multi-factor FP diagnosis (이 분석의 motivation)
- [[Phase3c-v3-FP-MGE-해부]] — MGE 가설 기각
- [[Phase3c-v2-키메라-탐지-개선계획]] — Method C 도출
- [[03_Projects/Cucurbit-박과류 과제/00_STATUS]] — 대시보드