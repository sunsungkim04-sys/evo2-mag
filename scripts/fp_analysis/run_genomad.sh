#!/bin/bash
# Pool all 79 FP+TP bin FASTAs (with bin ID prefix on contig names) and run geNomad once.
set -euo pipefail

source ~/miniforge3/etc/profile.d/conda.sh
conda activate genomad

FP_ANA=/home1/minseo1101/results/fp_analysis
GENOMAD_DB=/home1/minseo1101/PB-02-genome-report/envs/genomad_db
POOL="$FP_ANA/pooled_fp_tp.fna"
MAP="$FP_ANA/pooled_contig_bin_map.tsv"
OUT_DIR="$FP_ANA/genomad"

mkdir -p "$OUT_DIR"

# Build pooled FASTA: rename each contig header to "<bin_name>__<original_contig_name>"
# so we can recover bin origin after geNomad.
echo "bin_name	renamed_contig	original_contig	set" > "$MAP"
: > "$POOL"

process_list() {
  local list="$1"
  local setname="$2"
  while read -r fa; do
    local bn
    bn=$(basename "$fa" .fa)
    awk -v bin="$bn" -v set="$setname" -v map="$MAP" '
      /^>/ {
        orig=substr($1,2);
        renamed=bin"__"orig;
        print bin"\t"renamed"\t"orig"\t"set >> map;
        print ">"renamed;
        next
      }
      { print }
    ' "$fa" >> "$POOL"
  done < "$list"
}

process_list "$FP_ANA/fp_fasta_paths.txt" FP
process_list "$FP_ANA/tp_fasta_paths.txt" TP

echo "=== Pooled FASTA stats ==="
wc -l "$POOL"
grep -c "^>" "$POOL"
echo "Map rows:"; wc -l "$MAP"

echo "=== Running geNomad ==="
genomad end-to-end \
  --cleanup \
  --threads 64 \
  "$POOL" \
  "$OUT_DIR" \
  "$GENOMAD_DB"

echo "=== Done ==="
ls -la "$OUT_DIR"/
