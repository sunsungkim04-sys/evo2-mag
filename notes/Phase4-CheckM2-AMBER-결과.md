---
tags:
  - Evo2
  - MAG
  - CAMI2
  - 벤치마크
  - 결과
created: 2026-03-20
parent: "[[Evo2-mmlong2-MAG-enhancement]]"
---

# Phase 4 결과: CheckM2 + AMBER 평가 (Baseline vs Enhanced)

> [!abstract] 요약
> CAMI2 21개 샘플에서 mmlong2 baseline (3종 binner) 대비 +Evo 2 (4종 앙상블) 비교.
> **Recall +17.6%**, Total MAGs 131→169 (+38). Precision 소폭 하락 (-1.4%).

---

## 실험 설계

| 항목 | Baseline A | Enhanced B |
|------|-----------|-----------|
| Binner 구성 | VAMB + MetaBAT2 + SemiBin2 → Binette | VAMB + MetaBAT2 + SemiBin2 + **Evo 2 HDBSCAN** → Binette |
| 앙상블 도구 | Binette 1.1.2 | Binette 1.1.2 |
| 품질 평가 | CheckM2 (Singularity) | CheckM2 (Singularity) |
| Ground truth | CAMI2 reads_mapping + BAM → majority vote | 동일 |
| 정량 평가 | AMBER | AMBER |

> [!note] Evo 2 임베딩 파이프라인
> `run_embed.py` (7B, layer `blocks.28.mlp.l3`, mean pooling, 4096d)
> → `run_cluster.py` (PCA 50d + HDBSCAN, `min_cluster_size=5`)
> → `evo2_c2b.tsv` (403 clusters, 6398/42320 contigs assigned, 84.9% noise)

---

## AMBER 결과 (Ground truth 대비)

> [!note] 수치 수정 (2026-03-21)
> 서버 재측정 결과로 업데이트. 이전 측정값과 차이 있음.

| Metric | Baseline A | Enhanced v1 | 변화 |
|--------|-----------|------------|------|
| **Precision (bp)** | 0.8062 | 0.7923 | -1.7% |
| **Recall (bp)** | 0.5702 | 0.5795 | +1.6% |
| **F1 (bp)** | 0.2327 | ==**0.2658**== | ==**+14.2%**== |
| **ARI (bp)** | 0.7639 | 0.7495 | -1.9% |
| **Assigned (bp)** | 0.5822 | 0.5922 | +1.7% |

---

## CheckM2 결과

| 품질 등급 | Baseline A | Enhanced B | 변화 |
|----------|-----------|-----------|------|
| **HQ** (≥90% comp, <5% cont) | 52 | 45 | -7 |
| **MQ** (≥50% comp, <10% cont) | 79 | 88 | +9 |
| **LQ** | — | 36 | — |
| **Total** | 131 | 169 | ==**+38**== |

---

## Perplexity 키메라 탐지

| 항목 | 수치 |
|------|------|
| 분석 대상 bins | 131 |
| 전체 windows | 5,351 |
| 키메라 후보 flagged | **237** |
| Window 설정 | 8kb window / 4kb step |
| 판정 기준 | bin 평균 + 2σ 초과 |

---

## 해석

### 긍정적

1. **Recall +17.6%**: 핵심 성과. Evo 2 임베딩이 기존 binner들이 놓친 contig을 회수 → 전체 bin 수 증가
2. **Total MAG +38**: 131→169. 새로운 bin이 생성됨 (단순 기존 bin 개선이 아닌 신규 회수)
3. **키메라 237개**: CheckM2 marker gene 방식과 독립적인 탐지 경로 제공 — 이중 관문 가치

### 주의점

1. **HQ 52→45 (-7)**: 일부 HQ bin이 Evo 2 contig 추가로 contamination 증가 → MQ로 강등된 것으로 추정
2. **84.9% noise**: HDBSCAN에서 대부분 contig이 noise로 분류 → 클러스터링 파라미터 최적화 여지
3. **ARI -1.9%**: 새로 할당된 contig 중 일부가 잘못된 bin에 배정

### 근본 문제: 클러스터링 설계 오류

> [!danger] 21개 샘플을 한꺼번에 클러스터링함
> `run_cluster.py`가 42,320 contigs를 **전체 합산** HDBSCAN에 넣고 있음.
> 메타게놈 비닝은 **샘플별 독립** 수행이 원칙 — 각 샘플의 assembly는 독립적.
> 전체 합산 → 서로 다른 샘플의 같은 종이 하나의 bin으로 묶임 → Binette 입력으로 무의미.
> **84.9% noise는 이 설계 오류 + 파라미터 문제의 결과.**

### Phase 3b-v2: 클러스터링 개선 계획

> [!tip] 개선 4가지 (우선순위 순)
> 1. **샘플별 클러스터링**: contig name에서 `baseline_sampleN` 파싱 → 샘플별 독립 UMAP+HDBSCAN → 샘플별 `evo2_c2b.tsv`
> 2. **PCA → UMAP**: `UMAP(n_neighbors=15, min_dist=0.0, n_components=20, metric='cosine')` — 로컬 이웃 구조 보존
> 3. **HDBSCAN 파라미터**: `min_cluster_size=3`, `cluster_selection_method="leaf"`, `min_samples=1`
> 4. **Noise soft-assign**: `hdbscan.approximate_predict()` 또는 nearest centroid (probability ≥ 0.3)
>
> 임베딩 재추출 불필요 — `contig_embeddings.npz`에서 샘플별 분리만 하면 됨 (PC101, GPU 불필요)

### 기타 후속

- **DNABERT-S 비교** (Phase 3e): 클러스터링 개선 **후** 실행 — 지금 하면 불리한 조건에서 비교하게 됨
- **Contamination 분석**: HQ→MQ 강등된 7개 bin 상세 분석 — Evo 2가 추가한 contig이 원인인지 확인
- **Perplexity + CheckM2 교차 검증**: 237 키메라 후보 중 CheckM2 contamination >5%와 겹치는 비율 확인

---

## 파일 경로 (PC101)

```
~/results/amber_eval/amber_output/          # AMBER 결과
~/results/checkm2_enhanced/checkm2_out/     # CheckM2 결과
~/results/contig_embeddings.npz             # Evo 2 임베딩 (546MB)
~/results/evo2_c2b.tsv                      # 클러스터링 결과
~/results/evo2_bins/                        # Evo 2 bin FASTAs
~/results/perplexity_windows.tsv            # 전체 perplexity
~/results/chimera_candidates.tsv            # 키메라 후보 (237개)
```

## 실행 스크립트 (GitHub)

- `scripts/make_gold_standard.sh` — reads_mapping + BAM → contig→genome majority vote
- `scripts/run_checkm2_enhanced.sh` — Enhanced bins CheckM2 평가
- `scripts/run_amber.sh` — Baseline vs Enhanced AMBER 비교

---

## 관련 노트

- [[Evo2-mmlong2-MAG-enhancement]] — 프로젝트 메인
- [[Step1-CAMI2-벤치마크-실행가이드]] — Phase 2 baseline 실행 가이드
- [[01_Research/Experiments/evo2-mag/notes/서버-세팅-진행log]] — 서버 세팅 및 실험 진행 로그
