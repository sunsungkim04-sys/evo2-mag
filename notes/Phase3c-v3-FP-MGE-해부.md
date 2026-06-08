---
tags:
  - Evo2
  - MAG
  - CAMI2
  - chimera-detection
  - MGE
  - 진행중
created: 2026-04-17
parent: "[[Phase3c-v2-키메라-탐지-개선계획]]"
---

# Phase 3c-v3: FP 52개의 생물학적 해부

> [!abstract] 목적
> Embedding Method C의 FP 52개를 plasmid/prophage/IS element/genomic island로 분류.
> CAMI2 majority-vote gold standard가 "non-chimeric"으로 표시했지만 실제로는
> **조성이 이질적인 MGE 영역**이라면 FP는 모델 오류가 아니라 **feature**.

---

## 핵심 가설

```
CAMI2 ground truth (majority vote):
  contig이 속한 genome 결정 → contig=chromosome으로 간주
  But: plasmid/prophage/IS는 chromosomal DNA와 조성이 매우 다름
       (GC%, tetranucleotide, coding density 모두 상이)

Evo2 embedding:
  DNA composition에 반응 → MGE를 자연스럽게 outlier로 flag

결과:
  → majority-vote 기준 FP = Evo2 기준 "진짜 heterogeneity 감지"
```

**만약 FP 중 ≥50%가 MGE-enriched이면**: Evo2는 chimera + MGE 통합 detector.
CheckM2가 절대 못 하는 기능. 독립 contribution 성립.

---

## 분석 파이프라인 (PC101)

### 입력 데이터

| 파일 | 행수 | 설명 |
|------|------|------|
| `fp_bins.tsv` | 52 | Method C FP bin 목록 |
| `tp_bins.tsv` | 27 | Method C TP bin 목록 (대조군) |
| `fp_outlier_contigs.tsv` | 2,070 | FP bin 내 is_outlier=True contig |
| `tp_outlier_contigs.tsv` | 1,119 | TP bin 내 is_outlier=True contig |
| `pooled_fp_tp.fna` | 3,691 contigs | FP+TP bin FASTA pool (bin prefix 유지) |

### 도구

| 도구 | 버전 | 역할 |
|------|------|------|
| **geNomad** | 1.12.0 | Plasmid + Virus 통합 분류 (contig-level score) + marker genes |
| **ISEScan** | 1.7.3 | IS element / Transposon 탐지 |
| 기존 `chimera_embedding_bins.tsv` | — | bin-level outlier_frac, max_outlier |

### 카테고리 분류 기준 (Multi-label)

| 카테고리 | 기준 |
|---------|------|
| **MGE-plasmid** | geNomad plasmid_score ≥ 0.7 on outlier contig |
| **MGE-viral** | geNomad virus_score ≥ 0.7 OR ≥3 phage marker genes |
| **MGE-IS/transposon** | ISEScan hit OR ≥2 integrase/transposase marker genes |
| **Unclassified-FP** | 위 3개 모두 해당 없음 (진짜 FP 후보) |

---

## 실행 기록

### 2026-04-17 17:15 — Step 1 완료

- `00_make_fp_list.py` 실행 → TP 27 / FP 52 / FN 5 / TN 47 확인 ✅
- outlier contig: FP 2,070개 / TP 1,119개
- 경로: `~/results/fp_analysis/`

**FP vs TP 요약 통계**:

| 지표 | FP mean | TP mean |
|------|---------|---------|
| n_total_contigs | 45.7 | 48.7 |
| max_outlier_score | 19.99 | 49.27 |
| CheckM2 contamination | 1.65% | 2.45% |

- TP의 max_outlier_score가 2.5배 높음 (예상대로 더 강한 chimera 신호)
- FP/TP 모두 CheckM2 contamination은 낮음 → 마커유전자 기반 QC로는 구분 불가

### 2026-04-17 17:19 — Step 2a/2b 시작 (진행 중)

- `run_genomad.sh`: pooled 79 bin FASTA 단일 실행, --threads 64
- `run_isescan.sh`: 동일 pooled FASTA, --nthread 8
- 백그라운드 실행 중, 로그: `~/results/fp_analysis/{genomad,isescan}.log`

### 2026-04-17 17:56 — geNomad 완료 (Step 2a)

- **Dominant-class 분포** (3,691 pooled contigs):
  - chromosome 2,345 (63.5%) / plasmid 1,329 (36.0%) / virus 17 (0.5%)
- **Strict summary pass** (plasmid_score ≥ 0.7): 837 plasmid / 124 virus/provirus
- Integrase/transposase 유전자 보유 contig: 487 (13%)
- Phage/capsid 유전자 보유 contig: 494 (13%)
- → MGE signal 자체는 풀 전체에 널리 분포

### 2026-04-17 18:05 — 분류 결과 (Step 3): 가설 기각

**엄밀한 통계 검정** (Fisher exact on 지배 class frac + Mann-Whitney on 연속 스코어):

| 카테고리 | FP (n=52) | TP (n=27) |
|----------|-----------|-----------|
| MGE-plasmid | 2 (3.8%) | 2 (7.4%) |
| MGE-viral | 0 (0.0%) | 1 (3.7%) |
| MGE-IS/transposon | 0 (0.0%) | 0 (0.0%) |
| **Unclassified** | **50 (96.2%)** | **24 (88.9%)** |

**Outlier vs non-outlier 평균 plasmid_score** (bin별 평균):
- FP: outlier 0.425 vs non-outlier 0.412 (거의 동일)
- TP: outlier 0.435 vs non-outlier 0.485 (**오히려 non-outlier가 높음**)

### 추가 검증: 대안 가설도 모두 기각

**Sub-threshold contamination 가설**: 기각
- `true_chimera = len(genomes) >= 2` 정의상 FP bin은 모두 n_genomes=1
- FP bin의 모든 contig이 같은 ground-truth genome에 assign → 다른 genome 오염 없음

**Assembly artifact 가설**: 기각
- FP bin의 unmapped contig: 0/2,376 (0%)
- N-base fraction: 0%
- 전부 참조 genome에 매핑됨

**Short/AT-rich contig 가설**: 미약
- Outlier vs non-outlier length: 138k vs 148k (p=0.011)
- Outlier vs non-outlier GC: 0.629 vs 0.636 (p=0.006)
- 통계적 유의하나 효과 크기 너무 작아 "FP 원인" 설명 불가

### 결론

> [!failure] MGE 가설 기각
> Method C의 52개 FP는 plasmid/prophage/IS element가 아니다.
> 단일 genome 내의 작은 compositional heterogeneity이 threshold 10.19를 넘기지만
> 생물학적으로 "의미 있는" 이질성은 아니다.
> **→ Chimera detection 스토리로는 weak한 contribution.**

### ISEScan 늦게 완료된 결과 (2026-04-18) — confirmatory

ISEScan이 hours 후 완료. FP vs TP IS element count 비교:
- FP bins: IS5(90), IS3(80), IS66(55), IS110(34), IS21(27) ...
- TP bins: IS5(38), IS66(35), IS3(31), IS110(17), IS21(15) ...

**Family distribution이 FP/TP 간 유사 — MGE 가설 기각과 일치**. IS110은 Proteobacteria HGT 주요 매개체로 ubiquitous (PB-02 MHETase cluster의 IS110 transposase와 같은 family).

### 출력 파일 (lab101:~/results/fp_analysis/)

- `fp_classification.tsv` — bin별 label + per-class 스코어
- `contig_characterization.tsv` — contig별 length/GC/mapping
- `fp_bin_unmapped_summary.tsv` — bin별 unmapped 비율 (all zero)
- `genomad/` — 전체 geNomad 출력
- `isescan/fp_analysis/` — IS element 탐지 (confirmatory, 2026-04-18 완료)
- `isescan_counts.tsv` — bin별 IS count summary

---

## 다음 단계: 논문 방향 pivot

당초 의사결정 트리에 따라 **<20% MGE-enriched → pivot**.

### 후보 방향

1. **Cosine metric mechanistic paper**
   - 3개 independent variant(v1-1, v2_1, v4_1)에서 HQ 45→47로 일관된 cosine 효과
   - "DNA foundation model embedding 공간에서 species identity는 direction에 인코딩된다"
   - Probing/eigendecomposition 추가 실험 필요 (~2-4주)
   - 타겟: Bioinformatics, NAR

2. **Binning discovery paper**
   - +38% MAG 발견 (131→179 at v4)
   - LQ bin 비율 증가가 문제라 프레이밍 조심
   - 타겟: Bioinformatics (약함)

3. **Benchmark-only paper**
   - mmlong2 첫 CAMI2 rigorous benchmark + Evo2 vs DNABERT-S 비교
   - DNABERT-S 실험 필수 (~1주)
   - Community resource로서 가치
   - 타겟: Bioinformatics, NAR

4. **honest negative result + small positive**
   - "Foundation model embedding distance alone is insufficient for chimera detection; CheckM2 still anchors precision"
   - Cosine insight + chimera honest analysis 합쳐 tool paper
   - 타겟: Bioinformatics

---

## 관련 노트

- [[Phase3c-v2-키메라-탐지-개선계획]] — Method C (F1 0.4865) 도출 과정
- [[Phase3c-키메라-탐지-결과]] — v1 perplexity 결과
- Plan 파일: `/Users/minseokim/.claude/plans/03-projects-evo2-mag-01-research-experim-keen-quiche.md`
