---
tags:
  - Evo2
  - MAG
  - CAMI2
  - clustering
  - HDBSCAN
  - UMAP
created: 2026-03-20
parent: "[[Evo2-mmlong2-MAG-enhancement]]"
---

# Phase 3b-v2: 샘플별 UMAP + HDBSCAN 클러스터링 개선

> [!abstract] 요약
> v1의 근본 문제(21개 샘플 합산 클러스터링, 84.9% noise)를 수정.
> 샘플별 독립 클러스터링 + PCA→UMAP + HDBSCAN 파라미터 공격적 튜닝 + 1kb 필터링.

---

## v1 문제점 (Phase 4에서 확인)

> [!danger] 근본 오류: 전체 합산 클러스터링
> `run_cluster.py`가 21개 샘플 42,320 contigs를 한꺼번에 HDBSCAN에 넣음.
> - 메타게놈 비닝은 **샘플별 독립**이 원칙
> - 서로 다른 샘플의 같은 종이 하나의 bin으로 묶임 → Binette 입력으로 무의미
> - 결과: 84.9% noise, HQ 감소, ARI 하락

상세: [[Phase4-CheckM2-AMBER-결과]]

---

## v1 → v2 변경사항

| 항목 | v1 (`run_cluster.py`) | v2 (`run_cluster_v2.py`) |
|------|----------------------|--------------------------|
| 클러스터링 단위 | 전체 42,320 합산 | **샘플별 독립** |
| 차원 축소 | PCA 4096→50d | **UMAP** (n_neighbors=15, min_dist=0.0, n_components=50) |
| UMAP metric | — | euclidean (z-score 정규화 후) |
| min_cluster_size | 5 | **3** |
| min_samples | 3 | **1** |
| cluster_selection_method | eom | **leaf** |
| Contig 필터 | 없음 | **1kb 미만 제거** |
| Noise soft-assign | 없음 | 미구현 (추후) |

### 변경 근거

1. **샘플별 분리**: 각 assembly는 독립적 커뮤니티. 합산하면 inter-sample 거리가 intra-sample 거리를 지배 → HDBSCAN이 대부분 noise 처리
2. **UMAP**: PCA는 글로벌 분산 보존, UMAP은 로컬 이웃 구조 보존 → 같은 종끼리 뭉치는 관계를 살림 → HDBSCAN 궁합 좋음
3. **leaf + min_cluster_size=3**: 더 세분화된 클러스터 생성 → Binette가 다른 binner와 합의해서 합침. 과분할은 Binette가 해결
4. **1kb 필터**: 짧은 contig은 임베딩 정보량 부족 → noise 유발

---

## 실행 방법

```bash
# PC101, GPU 불필요 (임베딩은 이미 있음)
conda activate mmlong2
pip install umap-learn

# 1) 클러스터링
python ~/evo2-mag/scripts/run_cluster_v2.py

# 2) Binette 앙상블 (4종: VAMB+MB2+SB2+Evo2_v2)
nohup bash ~/evo2-mag/scripts/run_binette_enhanced_v2.sh > ~/binette_v2.log 2>&1 &

# 3) CheckM2 평가
bash ~/evo2-mag/scripts/run_checkm2_enhanced_v2.sh

# 4) AMBER 3-way 비교 (Baseline vs v1 vs v2)
bash ~/evo2-mag/scripts/run_amber_v2.sh
```

---

## 결과

### 클러스터링 통계

| 항목 | v1 | v1-1 (cos) | v2 | v3 | v4 (cov) | v2_1 (v2+cos) | v4_1 (v4+cos) |
|------|----|----|----|----|----------|----|----|
| 할당 contigs | 6,398 (15.1%) | 7,564 (17.9%) | 31,030 (73.3%) | 29,324 (69.3%) | 31,089 (73.5%) | ~77% | ==~78%== |
| Clusters | 403 | 351 | 6,439 | 6,439 | 6,338 | 6,623 | 6,656 |

### CheckM2

| 품질              | Baseline   | v1  | v1-1 (cos) | v2  | v3  | v4 (cov)    | v2_1 (cos) | v4_1 (cov+cos) |
| --------------- | ---------- | --- | ---------- | --- | --- | ----------- | ---------- | -------------- |
| HQ (≥90%, <5%)  | ==**52**== | 45  | 47         | 45  | 45  | 41          | 47         | 47             |
| MQ (≥50%, <10%) | 79         | 88  | 88         | 94  | 90  | ==**99**==  | 87         | 85             |
| LQ              | 0          | 36  | 32         | 26  | 29  | 39          | 32         | 31             |
| Total           | 131        | 169 | 167        | 165 | 164 | ==**179**== | 166        | 163            |

### AMBER (ground truth 비교)

| Metric    | Baseline       | v1     | v1-1 (cos)     | v2     | v3     | v4 (cov)       | v2_1 (cos) | v4_1 (cov+cos) |
| --------- | -------------- | ------ | -------------- | ------ | ------ | -------------- | ---------- | -------------- |
| Precision | ==**0.8062**== | 0.7923 | 0.7619         | 0.7762 | 0.7868 | 0.7696         | 0.7803     | 0.7855         |
| Recall    | 0.5702         | 0.5795 | 0.5811         | 0.5746 | 0.5689 | ==**0.5836**== | 0.5724     | 0.5622         |
| F1        | 0.2327         | 0.2658 | ==**0.2820**== | 0.2636 | 0.2570 | 0.2696         | 0.2576     | 0.2634         |
| ARI       | ==**0.7639**== | 0.7495 | 0.6927         | 0.7189 | 0.7371 | 0.6896         | 0.7227     | 0.7334         |
| Assigned  | 0.5822         | 0.5922 | 0.5978         | 0.5892 | 0.5828 | ==**0.6087**== | 0.5887     | 0.5783         |

### 해석

> [!important] 버전별 최고 지표 정리 (8-way 비교, 2026-03-22)
> - **F1 최고: v1-1 cosine (0.2820)** — 여전히 전체 최고. v2_1/v4_1은 이를 넘지 못함
> - **MQ/Recall/Assigned 최고: v4 coverage** — bin 발견 극대화
> - **ARI/Precision 최고: Baseline** — Evo2 추가 시 항상 소폭 하락
> - **HQ enhanced 최고: v1-1/v2_1/v4_1 (47)** — ==cosine이 HQ를 47로 일관되게 끌어올림==
> - **ARI enhanced 최고: v4_1 (0.7334)** — v4 대비 ARI +0.04 개선, Precision도 회복

**cosine의 효과 — 일관된 패턴 발견:**
- cosine 적용 시 **HQ가 일관되게 47로 상승**: v1→v1-1 (45→47), v2→v2_1 (45→47), v4→v4_1 (41→47)
- cosine 적용 시 **LQ 감소**: v1→v1-1 (36→32), v4→v4_1 (39→31)
- Evo2 임베딩은 cosine distance가 확실히 더 적합 (방향이 종 정보를 담고 있음)

**v2_1 (v2+cosine):**
- HQ 47, ARI 0.7227 — v2(45, 0.7189) 대비 소폭 개선
- 그러나 MQ 87로 v2(94) 대비 감소 — cosine이 MQ에는 불리

**v4_1 (v4+cosine) — 새로운 절충안:**
- HQ 47, LQ 31 (==전 버전 중 LQ 최소==), ARI 0.7334
- v4의 MQ 99/Recall 강점은 잃지만, Precision/ARI가 크게 회복
- "질 좋은 MAG"을 원하면 v4_1이 v4보다 나음

**논문에서 쓸 조합 (수정):**
- **메인 결과**: v1-1 (F1 최고)
- **보조 결과 1**: v4 (MAG 회수 최대화) vs v4_1 (질 중심)
- **발견**: "cosine metric이 HQ를 일관되게 개선" — 모델 특성에 대한 insight
- **비교군**: Baseline

---

## 추후 시도

- [x] ~~Noise soft-assign~~ → v2에서 noise 26.7%로 충분히 감소
- [x] ~~Coverage 정보 결합~~ → v4 완료 (MQ 99, Recall/Assigned 최고)
- [x] ~~UMAP metric cosine vs euclidean~~ → v1-1 완료 (F1 0.2820 최고)
- [x] ~~v2 + cosine~~ → v2_1 완료 (HQ 47, ARI 0.7227)
- [x] ~~v4 + cosine~~ → v4_1 완료 (HQ 47, LQ 31 최소, ARI 0.7334)
- [x] ~~키메라 탐지 정량 검증~~ → ✅ 완료. **Recall 100%, F1 0.3926** — 상세: [[Phase3c-키메라-탐지-결과]]
- [ ] DNABERT-S head-to-head: v1-1 파이프라인에서 임베딩만 교체
- [ ] 키메라 판정 re-flag: enhanced bins(v1-1 등)에 대해 bin 구성별 재계산

---

## 파일 경로 (PC101)

```
~/results/evo2_c2b_v2.tsv                              # 클러스터링 결과
~/results/evo2_bins_v2/                                 # bin FASTAs (샘플별)
~/results/baseline_sampleN/.../binette_enhanced_v2/     # Binette 결과
~/results/checkm2_enhanced_v2/                          # CheckM2 결과
~/results/amber_eval_v2/amber_output/                   # AMBER 3-way
```

---

## 관련 노트

- [[Phase4-CheckM2-AMBER-결과]] — v1 결과 및 문제점 분석
- [[Evo2-mmlong2-MAG-enhancement]] — 프로젝트 메인
- [[Step1-CAMI2-벤치마크-실행가이드]] — Phase 1~4 가이드
