#!/bin/bash
# Binette 앙상블: 기존 3종(VAMB + MetaBAT2 + SemiBin2) + DNABERT-S bins = 4종
# Evo2 대비 head-to-head 비교용 (v4_1 클러스터링 기준)
#
# Usage: bash ~/evo2-mag/scripts/run_binette_enhanced_dnaberts.sh

set -eo pipefail

RESULTS_DIR="$HOME/results"
SING="/home1/minseo1101/miniforge3/envs/mmlong2/bin/sing-mmlong2-lite"
BINETTE="/opt/conda/envs/env_8/bin/binette"
THREADS=12
PARALLEL=6
MIN_COMPL=50
WEIGHT=2
DNABERTS_BINS_DIR="${RESULTS_DIR}/evo2_bins_dnaberts_v4_1"

echo "=== [$(date)] Binette Enhanced (DNABERT-S v4_1) 앙상블 시작 ==="
echo "  4종: VAMB + MetaBAT2 + SemiBin2 + DNABERT-S"
echo "  DNABERT-S bins: ${DNABERTS_BINS_DIR}"
echo "  병렬: ${PARALLEL}개 동시, 샘플당 ${THREADS} threads"
echo ""

run_sample() {
    local i=$1
    local sample="baseline_sample${i}"
    local bindir="${RESULTS_DIR}/${sample}/tmp/binning/round_1"
    local dnaberts_dir="${DNABERTS_BINS_DIR}/${sample}"
    local outdir="${bindir}/binette_enhanced_dnaberts"
    local contigs="${bindir}/contigs.fasta"
    local tmpdir="${bindir}/tmp_decompress_dnaberts"

    if [ ! -d "$bindir" ]; then
        echo "  [sample_${i}] round_1 없음, 스킵"
        return
    fi
    if [ ! -f "$contigs" ]; then
        echo "  [sample_${i}] contigs.fasta 없음, 스킵"
        return
    fi
    if [ ! -d "$dnaberts_dir" ] || [ -z "$(ls -A "$dnaberts_dir" 2>/dev/null)" ]; then
        echo "  [sample_${i}] DNABERT-S bins 없음, 스킵"
        return
    fi

    local vamb_n=$(ls "$bindir/vamb/bins/"*.fna.gz 2>/dev/null | wc -l)
    local mb2_n=$(ls "$bindir/metabat2/"*.fa.gz 2>/dev/null | wc -l)
    local sb2_n=$(ls "$bindir/semibin/output_bins/"*.fa.gz 2>/dev/null | wc -l)
    local dnaberts_n=$(ls "$dnaberts_dir/"*.fa 2>/dev/null | wc -l)

    if [ "$vamb_n" -eq 0 ] && [ "$mb2_n" -eq 0 ] && [ "$sb2_n" -eq 0 ]; then
        echo "  [sample_${i}] 기존 bins 0개, 스킵"
        return
    fi

    echo "  [$(date +%H:%M:%S)] sample_${i} 시작 (vamb=$vamb_n mb2=$mb2_n sb2=$sb2_n dnaberts=$dnaberts_n)"

    mkdir -p "$tmpdir/vamb" "$tmpdir/metabat2" "$tmpdir/semibin"

    if [ "$vamb_n" -gt 0 ]; then
        for f in "$bindir/vamb/bins/"*.fna.gz; do
            gunzip -c "$f" > "$tmpdir/vamb/$(basename "${f%.gz}")"
        done
    fi
    if [ "$mb2_n" -gt 0 ]; then
        for f in "$bindir/metabat2/"*.fa.gz; do
            gunzip -c "$f" > "$tmpdir/metabat2/$(basename "${f%.gz}")"
        done
    fi
    if [ "$sb2_n" -gt 0 ]; then
        for f in "$bindir/semibin/output_bins/"*.fa.gz; do
            gunzip -c "$f" > "$tmpdir/semibin/$(basename "${f%.gz}")"
        done
    fi

    # DNABERT-S bins 필터링: contigs.fasta에 없는 contig 제거
    local dnaberts_filtered="${tmpdir}/dnaberts"
    mkdir -p "$dnaberts_filtered"
    local valid_contigs="${tmpdir}/valid_contigs.txt"
    grep "^>" "$contigs" | sed 's/^>//' > "$valid_contigs"
    for f in "$dnaberts_dir"/*.fa; do
        local out_fa="${dnaberts_filtered}/$(basename "$f")"
        python3 -c "
from Bio import SeqIO
import sys
valid = set(open('${valid_contigs}').read().strip().split('\n'))
recs = [r for r in SeqIO.parse('${f}', 'fasta') if r.id in valid]
if recs:
    SeqIO.write(recs, '${out_fa}', 'fasta')
" 2>/dev/null
    done
    local dnaberts_filtered_n=$(ls "$dnaberts_filtered"/*.fa 2>/dev/null | wc -l)
    echo "    dnaberts filtered: $dnaberts_n → $dnaberts_filtered_n bins (contigs.fasta 기준)"

    if [ -d "$outdir" ]; then
        rm -rf "$outdir"
    fi

    singularity exec "$SING" bash -c "
        export PATH=/opt/conda/envs/env_8/bin:\$PATH
        binette -d '$tmpdir/vamb' '$tmpdir/metabat2' '$tmpdir/semibin' '$dnaberts_filtered' \
            -c '$contigs' -o '$outdir' -w $WEIGHT -m $MIN_COMPL -t $THREADS
    "

    rm -rf "$tmpdir"

    local result_n=$(ls "$outdir/final_bins/"*.fa 2>/dev/null | wc -l)
    echo "  [$(date +%H:%M:%S)] sample_${i} 완료 → ${result_n} enhanced bins"
}

export -f run_sample
export RESULTS_DIR SING BINETTE THREADS MIN_COMPL WEIGHT DNABERTS_BINS_DIR

seq 0 20 | xargs -P "$PARALLEL" -I {} bash -c 'run_sample {}'

echo ""
echo "=== [$(date)] 전체 완료! ==="
echo ""

echo "--- Enhanced Binette (DNABERT-S) 결과 요약 ---"
for i in $(seq 0 20); do
    outdir="${RESULTS_DIR}/baseline_sample${i}/tmp/binning/round_1/binette_enhanced_dnaberts"
    if [ -d "$outdir/final_bins" ]; then
        n=$(ls "$outdir/final_bins/"*.fa 2>/dev/null | wc -l)
        orig_n=$(ls "${RESULTS_DIR}/baseline_sample${i}/tmp/binning/round_1/binette/final_bins/"*.fa 2>/dev/null | wc -l)
        orig_gz=$(ls "${RESULTS_DIR}/baseline_sample${i}/tmp/binning/round_1/binette/final_bins/"*.fa.gz 2>/dev/null | wc -l)
        orig_total=$((orig_n + orig_gz))
        echo "  sample_${i}: baseline=${orig_total} → enhanced_dnaberts=${n}"
    else
        echo "  sample_${i}: 결과 없음"
    fi
done
