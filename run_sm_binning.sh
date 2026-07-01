#!/bin/bash
# strain-madness 20샘플 binning 드라이버
# extract reads → mmlong2 -np (CAMI2 parity config) 병렬
set -u
source ~/miniforge3/etc/profile.d/conda.sh
conda activate mmlong2

DATA=~/evo2-mag/data/strain-madness
STAGE=$DATA/staging
RESULT=~/evo2-mag/results/strain-madness
LOGDIR=$RESULT/logs
mkdir -p "$STAGE" "$RESULT" "$LOGDIR"

MAX_PARALLEL=5
PROC=12

echo "=== [$(date)] strain-madness binning 시작 (20샘플, ${MAX_PARALLEL}병렬 x -p ${PROC}) ==="

# Step 1: 20샘플 reads 추출 (이미 있으면 스킵)
for i in $(seq 0 19); do
    OUT="$STAGE/sm_sample_${i}.fq.gz"
    if [ -s "$OUT" ]; then echo "  sample_${i}: 추출 완료(스킵)"; continue; fi
    TAR="$DATA/strmgCAMI2_sample_${i}_reads.tar.gz"
    if [ ! -f "$TAR" ]; then echo "  sample_${i}: tar 없음!"; continue; fi
    # tar 내부 fq.gz 경로 찾아 추출
    INNER=$(tar tzf "$TAR" 2>/dev/null | grep "anonymous_reads.fq.gz$" | head -1)
    tar xzf "$TAR" -C "$STAGE" "$INNER" 2>/dev/null
    mv "$STAGE/$INNER" "$OUT" 2>/dev/null
    # 추출로 생긴 빈 디렉토리 정리
    rm -rf "$STAGE/long_read" 2>/dev/null
    [ -s "$OUT" ] && echo "  sample_${i}: 추출 OK ($(du -h $OUT|cut -f1))" || echo "  sample_${i}: 추출 실패"
done

# Step 2: 병렬 mmlong2 binning
RUNNING=0
for i in $(seq 0 19); do
    INPUT="$STAGE/sm_sample_${i}.fq.gz"
    OUTPUT="$RESULT/sm_sample_${i}"
    if [ -f "$OUTPUT/results/sm_sample_${i}_contigs.tsv" ]; then echo "  sample_${i}: binning 완료(스킵)"; continue; fi
    if [ ! -s "$INPUT" ]; then echo "  sample_${i}: 입력 없음, 스킵"; continue; fi
    while [ "$RUNNING" -ge "$MAX_PARALLEL" ]; do sleep 30; RUNNING=$(jobs -rp | wc -l); done
    echo "  [$(date)] sample_${i} binning 시작"
    ( mmlong2 -np "$INPUT" -o "$OUTPUT" -p "$PROC" > "$LOGDIR/sm_sample_${i}.log" 2>&1; \
      echo "  [$(date)] sample_${i} 종료 exit=$?" ) &
    RUNNING=$((RUNNING + 1))
    sleep 5
done
wait

# Step 3: 완료 집계
echo "=== [$(date)] 전체 종료. contigs.tsv 생성 개수: ==="
ls "$RESULT"/sm_sample_*/results/sm_sample_*_contigs.tsv 2>/dev/null | wc -l
echo "SM_BINNING_DRIVER_DONE"
