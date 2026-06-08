#!/usr/bin/env python3
"""Build FP/TP bin lists from Method C embedding-distance chimera detection."""
import pandas as pd
from pathlib import Path

RESULTS = Path.home() / "results"
OUT = RESULTS / "fp_analysis"
OUT.mkdir(parents=True, exist_ok=True)

bins = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")

merged = bins.merge(val[["bin_name", "sample", "checkm2_contamination"]], on="bin_name", how="left")

fp = merged[(merged.true_chimera == False) & (merged.predicted_methodC == True)].copy()
tp = merged[(merged.true_chimera == True) & (merged.predicted_methodC == True)].copy()
fn = merged[(merged.true_chimera == True) & (merged.predicted_methodC == False)].copy()
tn = merged[(merged.true_chimera == False) & (merged.predicted_methodC == False)].copy()

print(f"TP={len(tp)}  FP={len(fp)}  FN={len(fn)}  TN={len(tn)}  TOTAL={len(merged)}")
assert len(tp) == 27 and len(fp) == 52 and len(fn) == 5 and len(tn) == 47, "Counts mismatch"

fp.to_csv(OUT / "fp_bins.tsv", sep="\t", index=False)
tp.to_csv(OUT / "tp_bins.tsv", sep="\t", index=False)

fp_bin_names = set(fp.bin_name)
tp_bin_names = set(tp.bin_name)
fp_outliers = contigs[contigs.bin_name.isin(fp_bin_names) & (contigs.is_outlier == True)]
tp_outliers = contigs[contigs.bin_name.isin(tp_bin_names) & (contigs.is_outlier == True)]

fp_outliers.to_csv(OUT / "fp_outlier_contigs.tsv", sep="\t", index=False)
tp_outliers.to_csv(OUT / "tp_outlier_contigs.tsv", sep="\t", index=False)

print(f"FP outlier contigs: {len(fp_outliers)}  TP outlier contigs: {len(tp_outliers)}")
print(f"Written to {OUT}/")

fp_rec = fp[["bin_name", "sample", "n_total_contigs", "n_outlier_contigs",
             "outlier_fraction", "max_outlier_score", "checkm2_contamination"]]
tp_rec = tp[["bin_name", "sample", "n_total_contigs", "n_outlier_contigs",
             "outlier_fraction", "max_outlier_score", "checkm2_contamination"]]
print("\n=== FP summary stats ===")
print(fp_rec.describe())
print("\n=== TP summary stats ===")
print(tp_rec.describe())
