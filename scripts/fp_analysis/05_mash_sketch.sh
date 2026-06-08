#!/bin/bash
# Build Mash sketch of all 131 baseline bins → pairwise distance
set -e

source ~/miniforge3/etc/profile.d/conda.sh
conda activate phylogeny

FP_ANA=/home1/minseo1101/results/fp_analysis
MASH_DIR=$FP_ANA/mash
mkdir -p "$MASH_DIR"

# Collect all bin FASTAs
BIN_LIST=$MASH_DIR/bin_fastas.txt
: > "$BIN_LIST"
for fa in /home1/minseo1101/results/baseline_sample*/results/bins/*.fa; do
  echo "$fa" >> "$BIN_LIST"
done
echo "Bins to sketch: $(wc -l < $BIN_LIST)"

# Sketch (k=21, s=1000 = mash default, adequate for genome-level)
mash sketch -p 16 -s 10000 -k 21 -o "$MASH_DIR/bins_sketch" -l "$BIN_LIST" 2>&1 | tail -3
echo "Sketch done"

# Pairwise distance within sketch
mash dist -p 16 "$MASH_DIR/bins_sketch.msh" "$MASH_DIR/bins_sketch.msh" > "$MASH_DIR/pairwise.tsv"
wc -l "$MASH_DIR/pairwise.tsv"
head -5 "$MASH_DIR/pairwise.tsv"
