#!/bin/bash
# ISEScan on pooled FP+TP FASTA (re-use the same pooled file geNomad is using).
# Runs after or alongside geNomad (we use --nthread 8 to be gentle on shared cores).
set -euo pipefail

source ~/miniforge3/etc/profile.d/conda.sh
conda activate isescan

FP_ANA=/home1/minseo1101/results/fp_analysis
POOL="$FP_ANA/pooled_fp_tp.fna"
OUT_DIR="$FP_ANA/isescan"

mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

echo "=== Running ISEScan ==="
isescan.py \
  --seqfile "$POOL" \
  --output "$OUT_DIR" \
  --nthread 8

echo "=== Done ==="
ls -la "$OUT_DIR"/
