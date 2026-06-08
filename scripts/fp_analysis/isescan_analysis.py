#!/usr/bin/env python3
"""Quick ISEScan FP vs TP comparison."""
import pandas as pd
from pathlib import Path

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
ISE = FP_ANA / "isescan/fp_analysis/pooled_fp_tp.fna.tsv"

# ISEScan TSV columns (v1.7.3): seqID, family, cluster, isBegin, isEnd, isLen, ncopy4is, start1, end1, start2, end2, score, irId, irLen, nGaps, orfBegin, orfEnd, strand, orfLen, E-value4copy, type, ov, tir
print("Reading ISEScan TSV...")
df = pd.read_csv(ISE, sep="\t")
print(f"Total IS elements: {len(df)}")
print(f"Columns: {list(df.columns)}")

# seqID format: <bin_name>__<contig_name>
df["bin_name"] = df["seqID"].str.split("__").str[0]
print(f"Bins with IS: {df.bin_name.nunique()}")

# Load FP/TP labels
fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
tp_bins = set(pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name)

# IS count per bin
ic = df.groupby("bin_name").size().reset_index(name="n_IS")
ic["set"] = ic.bin_name.apply(lambda b: "FP" if b in fp_bins else ("TP" if b in tp_bins else "OTHER"))

for s in ["FP", "TP", "OTHER"]:
    sub = ic[ic.set == s]
    print(f"\n{s} bins with IS: {len(sub)}")
    print(f"  mean IS per bin: {sub.n_IS.mean():.1f}")
    print(f"  median IS per bin: {sub.n_IS.median():.1f}")

# Family distribution for FP vs TP
print("\n=== IS family frequency (FP bins) ===")
df_fp = df[df.bin_name.isin(fp_bins)]
print(df_fp.family.value_counts().head(10))
print("\n=== IS family frequency (TP bins) ===")
df_tp = df[df.bin_name.isin(tp_bins)]
print(df_tp.family.value_counts().head(10))

ic.to_csv(FP_ANA / "isescan_counts.tsv", sep="\t", index=False)
print(f"\nSaved isescan_counts.tsv ({len(ic)} bins)")
