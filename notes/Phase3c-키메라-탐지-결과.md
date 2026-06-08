---
tags:
  - Evo2
  - MAG
  - CAMI2
  - chimera-detection
  - perplexity
  - 결과
created: 2026-03-23
parent: "[[Evo2-mmlong2-MAG-enhancement]]"
---

# Phase 3c 결과: Evo2 Perplexity 키메라 탐지 정량 검증

> [!abstract] 요약
> Evo2 perplexity 기반 키메라 탐지를 CAMI2 gold standard로 정량 검증.
> ==**Recall 100%**== (32/32 true chimera 전부 탐지), F1 0.3926.
> 단, Precision 24.4% (131개 bin 전부 flagged) → [[Phase3c-v2-키메라-탐지-개선계획|Phase 3c-v2]]에서 개선.
> ==v2 최종: Embedding Method C — F1 0.4865 (+24%), FP 47% 감소.==

---

## 실험 설계

| 항목 | 내용 |
|------|------|
| 대상 | Baseline bins 131개 |
| Perplexity 계산 | Evo2 7B, sliding window 8kb / step 4kb |
| 전체 windows | 195,266개 |
| Flagged windows | 10,407개 |
| Gold standard | CAMI2 ground truth → bin 내 contig이 ≥2 genome에서 유래 = 키메라 |
| True chimeras | **32/131 bins (24.4%)** |
| 검증 스크립트 | `validate_chimera.py` |

---

## 결과

| 지표        | CheckM2 단독 (cont>5%) | Evo2 perplexity (any flag) | Evo2 ratio>5% |
| --------- | -------------------- | -------------------------- | ------------- |
| Precision | 0.3333               | 0.2443                     | 0.2619        |
| Recall    | 0.0625               | ==**1.0000**==             | 0.6875        |
| F1        | 0.1053               | ==**0.3926**==             | 0.3793        |
| TP        | 2                    | 32                         | 22            |
| FP        | 4                    | 99                         | 62            |
| FN        | 30                   | 0                          | 10            |

> [!success] CheckM2가 못 잡고 Evo2만 잡은 키메라: **30개**
> CheckM2 contamination 0.00%~4.72% 범위 — marker gene으로는 보이지 않는 low-contamination chimera를 Evo2 perplexity가 탐지.

---

## 해석

### 왜 이 결과가 중요한가

1. **CheckM2의 blind spot 증명**: CheckM2는 marker gene 중복으로 오염을 탐지 → marker gene이 겹치지 않는 키메라는 못 잡음 (Recall 6.3%)
2. **Evo2 perplexity의 원리가 다름**: DNA "문체" 변화를 탐지 → marker gene 무관 → 상보적
3. **Recall 100%**: 모든 true chimera를 놓치지 않음 → **high-recall 스크리닝 도구**로 유효
4. **이중 관문 가치**: Evo2로 먼저 스크리닝(Recall 100%) → CheckM2로 정밀 확인 → FP 제거

### Precision이 낮은 이유 (24.4%)

- 131개 bin 전부에서 최소 1개 window가 flagged됨
- 이는 Evo2가 **모든 게놈에서 일부 "이상" 구간을 감지**하기 때문 (반복 서열, 수평 전이 등)
- flagged ratio >5% 기준 적용 시 Precision 소폭 개선 (26.2%), Recall 68.8%로 하락

### 논문 프레이밍

> [!tip] 논문에서 이 결과를 쓰는 법 (v2 결과 반영)
> - **v1 (any-flag)**: Recall 100%이나 Precision 24.4% → 스크리닝 도구로만 의미
> - **v2 (Embedding Method C)**: F1 0.4865, Precision 0.34, Recall 0.84 → **실용적 탐지**
> - "Evo2 embedding distance가 perplexity보다 키메라 탐지에 더 효과적"
> - CheckM2 못 잡는 chimera 25개 추가 탐지 (contamination 0~4.72%)
> - **zero-shot** (학습 없이 사전학습 임베딩만 사용) → Deepurify (supervised)와 차별화
> - 상세: [[Phase3c-v2-키메라-탐지-개선계획]]

---

## 파일 경로 (PC101)

```
~/results/perplexity_windows.tsv         # 전체 perplexity (195,266 windows)
~/results/chimera_candidates.tsv         # flagged windows (10,407개)
~/results/chimera_validation_summary.txt # 정량 검증 요약
~/results/chimera_validation_detail.tsv  # bin별 상세 (gold standard, CheckM2, Evo2 비교)
```

## 스크립트

- `scripts/run_perplexity.py` — RunPod에서 perplexity 계산 (~19.7시간, H100)
- `scripts/validate_chimera.py` — PC101에서 gold standard 대비 정량 검증

---

## 관련 노트

- [[Phase3c-v2-키메라-탐지-개선계획]] — **v2 개선 결과 (Embedding Method C, F1 0.4865)**
- [[Evo2-mmlong2-MAG-enhancement]] — 프로젝트 메인
- [[Phase4-CheckM2-AMBER-결과]] — 비닝 결과
- [[Phase3b-v2-클러스터링-개선]] — 클러스터링 탐색 결과
