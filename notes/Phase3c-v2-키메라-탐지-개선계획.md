---
tags:
  - Evo2
  - MAG
  - CAMI2
  - chimera-detection
  - perplexity
  - 결과
created: 2026-03-23
parent: "[[Phase3c-키메라-탐지-결과]]"
---

# Phase 3c-v2: 키메라 탐지 개선 결과

> [!abstract] 요약
> 현재 any-flag 방식 (Precision 24.4%, F1 0.3926)을 2개 방향으로 개선.
> ==**Embedding Method C (F1 0.4865)**==가 best — 기존 대비 F1 **+24%**, FP **47% 감소**.
> 두 방향 병렬 실행 완료 (PC101, GPU 불필요).

---

## 배경: 왜 개선이 필요했나

```
v1: bin 내 mean + 2σ → threshold
→ 모든 bin에서 어딘가는 2σ 초과 → 131개 bin 전부 flagged → Precision 24.4%
```

**핵심 문제**: "어디서든 높다"를 탐지하는 게 아니라 "뭔가 바뀐다"를 탐지해야 함.

---

## 개선 방향 2가지 (병렬 실행)

### 방향 1: Junction 탐지 (`chimera_junction.py`)

진짜 키메라는 perplexity가 **갑자기 튀는 junction**이 있어야 함.

```
정상 contig:  낮음 ─────────────────── 낮음
키메라 contig: 낮음 ──────┬─────────── 높음
                         ↑ junction (genome A → genome B 경계)
```

- 인접 window 간 |delta| (1차 미분) 최댓값으로 step-change 탐지
- every-other window 선택 → 비중첩화 (8kb window 4kb step → 독립 delta)
- bin별 집계: max/mean/p75/p90_junction → threshold sweep
- 입력: `perplexity_windows.tsv` (195,266 windows)

### 방향 2: Bin 간 embedding 거리 (`chimera_embedding_dist.py`)

키메라 bin의 contig은 **자기 bin centroid보다 다른 bin에 더 가까울** 것.

```python
outlier_score = d_own / d_nearest_other  # cosine distance
# > 1.0이면 다른 bin에 더 가까움 = 키메라 의심
```

- 131 bin centroid 계산 → `cosine_distances` 벡터화 연산
- Method A (any outlier), B (fraction sweep), C (max_score sweep)
- Embedding coverage 평균 96%, <50% bin 0개 (신뢰도 높음)
- 입력: `contig_embeddings.npz` (42320×4096d) + baseline bin FASTAs

### 방향 3: 청크 간 일관성 — 보류

> [!warning] 실행 불가
> `run_embed.py`가 청크 평균을 내서 contig당 벡터 1개만 저장 (`contig_embeddings.npz`).
> 청크별 개별 embedding이 없음 → RunPod 재실행 필요 (~27시간, ~$46).

---

## 결과

### 개별 방법 비교 (CAMI2 gold standard, 131 bins, 32 true chimeras)

| Method                                   | Precision      | Recall | F1             | TP  | FP  | FN  | Best threshold |
| ---------------------------------------- | -------------- | ------ | -------------- | --- | --- | --- | -------------- |
| CheckM2 (>5%)                            | 0.3333         | 0.0625 | 0.1053         | 2   | 4   | 30  | N/A            |
| Evo2 perplexity (any, v1)                | 0.2443         | 1.0000 | 0.3926         | 32  | 99  | 0   | N/A            |
| **Junction max_delta**                   | 0.2788         | 0.9062 | **0.4265**     | 29  | 75  | 3   | 1.44           |
| ==**Embedding Method C (max_outlier)**== | ==**0.3418**== | 0.8438 | ==**0.4865**== | 27  | 52  | 5   | 10.19          |

> [!success] Embedding Method C가 F1 0.4865로 전체 최고
> - 기존 any-flag (0.3926) 대비 **+24% 개선**
> - FP 99 → 52 (**47% 감소**), Precision 0.24 → 0.34
> - CheckM2 못 잡는 chimera 25개 추가 탐지

### 결합 분석 (`chimera_combine.py`)

놓치는 chimera가 서로 다름 (Junction: 3개, Embedding: 5개, 겹침 0개) → 결합 시도.

| Method                            | Precision  | Recall     | F1     | FP  | 놓침  |
| --------------------------------- | ---------- | ---------- | ------ | --- | --- |
| Union (J ∪ E)                     | 0.2909     | **1.0000** | 0.4507 | 78  | 0   |
| Intersection (J ∩ E)              | 0.3288     | 0.7500     | 0.4571 | 49  | 8   |
| Best 2D sweep (jt=1.96, et=13.80) | **0.3651** | 0.7188     | 0.4842 | 40  | 9   |

> [!important] 결론
> - **Embedding Method C 단독이 best** (F1 0.4865)
> - Union은 Recall 100% 유지하면서 FP 99→78 (F1 0.39→0.45)
> - Embedding FP 52개 중 49개가 Junction FP와 겹침 → Embedding이 Junction을 거의 포함
> - 결합해도 Embedding 단독을 넘지 못함

---

## 목표 대비

| 지표 | v1 (any flag) | 목표 | **v2 결과 (Embedding C)** |
|------|--------------|------|--------------------------|
| Precision | 0.2443 | >0.5 | **0.3418** (부분 달성) |
| Recall | 1.0000 | >0.8 | **0.8438** (달성) |
| F1 | 0.3926 | >0.55 | **0.4865** (부분 달성) |

Precision >0.5 목표에는 못 미쳤으나, 의미 있는 개선.

---

## 논문 프레이밍 (수정)

> [!tip] 논문에서 쓰는 법
> - ~~키메라 탐지가 메인 contribution~~ → "Evo2 embedding distance가 perplexity보다 키메라 탐지에 더 효과적"
> - Embedding Method C: Precision 0.34, Recall 0.84, F1 0.49
> - CheckM2 (Recall 6%) 대비 **Recall 13.5배** — low-contamination chimera 탐지
> - CheckM2가 놓친 25개 추가 탐지 (contamination 0~4.72% 범위)
> - **zero-shot** (학습 없이 사전학습된 임베딩만 사용) → Deepurify (supervised)와 차별화

---

## 파일 경로 (PC101)

```
~/results/chimera_junction_summary.txt       # Junction 결과 요약
~/results/chimera_junction_bins.tsv          # Junction bin별 상세
~/results/chimera_junction_contigs.tsv       # Junction contig별 상세
~/results/chimera_embedding_summary.txt      # Embedding 결과 요약
~/results/chimera_embedding_bins.tsv         # Embedding bin별 상세
~/results/chimera_embedding_contigs.tsv      # Embedding contig별 상세
~/results/chimera_combined_summary.txt       # 결합 분석 요약
~/results/chimera_combined_detail.tsv        # 결합 분석 상세
```

## 스크립트

- `scripts/chimera_junction.py` — Junction 탐지 (PC101 CPU)
- `scripts/chimera_embedding_dist.py` — Embedding 거리 비교 (PC101 CPU)
- `scripts/chimera_combine.py` — 결합 분석 (PC101 CPU)

---

## 관련 노트

- [[Phase3c-키메라-탐지-결과]] — v1 결과 (any-flag, Recall 100%, Precision 24.4%)
- [[Phase3b-v2-클러스터링-개선]] — 클러스터링 탐색
- [[Evo2-mmlong2-MAG-enhancement]] — 프로젝트 메인
