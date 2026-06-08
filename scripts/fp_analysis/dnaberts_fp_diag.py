#!/usr/bin/env python3
"""DNABERT-S FP diagnostic — does DNABERT-S have same multi-factor bias as Evo2?"""
import pandas as pd
import numpy as np
from pathlib import Path
import re

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
DNAB = RESULTS / "dnaberts"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

# Load
val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
dcs = pd.read_csv(DNAB / "dnaberts_chimera_cs_bins.tsv", sep="\t")
dws = pd.read_csv(DNAB / "dnaberts_chimera_ws_bins.tsv", sep="\t")
dcs["pred"] = dcs.max_outlier_score > 1.5683
dws["pred"] = dws.max_outlier_score > 0.6216
meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")

# DNABERT-S FP list (CS)
dcs_fp = dcs[(~dcs.true_chimera) & dcs.pred]
print(f"DNABERT-S CS FP bins: {len(dcs_fp)}")

# Overlap with Evo2 FP
evo_cs = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
evo_fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
dcs_fp_bins = set(dcs_fp.bin_name)
overlap = evo_fp_bins & dcs_fp_bins
dnab_only_fp = dcs_fp_bins - evo_fp_bins
evo_only_fp = evo_fp_bins - dcs_fp_bins
print(f"\nFP overlap analysis:")
print(f"  Evo2 FP only:     {len(evo_only_fp)}  (DNABERT-S catches these)")
print(f"  DNABERT-S FP only: {len(dnab_only_fp)}")
print(f"  Both agree (FP):  {len(overlap)}")
print(f"  Evo2 FPs: {len(evo_fp_bins)}, DNABERT-S FPs: {len(dcs_fp_bins)}")

# DNABERT-S FP characterization
dnab_fp_meta = meta[meta.bin_name.isin(dcs_fp_bins)]
non_chim_nonflag = meta[(meta.true_chimera == False) & ~meta.bin_name.isin(dcs_fp_bins) & ~meta.bin_name.isin(evo_fp_bins)]

print(f"\n=== DNABERT-S CS FP diagnostic ===")
print(f"DNABERT-S FP bins (n={len(dnab_fp_meta)}):")
print(f"  cov:  mean={dnab_fp_meta['cov'].mean():.1f}  median={dnab_fp_meta['cov'].median():.1f}")
print(f"  gc:   mean={dnab_fp_meta['gc'].mean():.3f}  min={dnab_fp_meta['gc'].min():.3f}  max={dnab_fp_meta['gc'].max():.3f}")

# Top genera for DNABERT-S FP
def extract_genus(tax):
    if pd.isna(tax): return "NA"
    for p in str(tax).split(";"):
        if p.startswith("g__"):
            return p[3:] or "NA"
    return "NA"
dnab_fp_meta = dnab_fp_meta.assign(genus=dnab_fp_meta.gtdb_tax.apply(extract_genus))
print(f"\nDNABERT-S FP top genera:")
print(dnab_fp_meta.genus.value_counts().head(10))

# Coverage quartile FP rate for DNABERT-S
nonchim = meta[meta.true_chimera == False].copy()
nonchim["dnab_flagged"] = nonchim.bin_name.isin(dcs_fp_bins)
nonchim["evo_flagged"] = nonchim.bin_name.isin(evo_fp_bins)
nonchim["cov_q"] = pd.qcut(nonchim["cov"], 4, labels=["Q1","Q2","Q3","Q4"])
nonchim["gc_q"] = pd.qcut(nonchim["gc"], 4, labels=["Q1","Q2","Q3","Q4"])

print(f"\n=== Coverage quartile FP rate — DNABERT-S vs Evo2 ===")
print(f"{'Quartile':<12s} {'Cov range':<18s} {'DNABERT-S FP':<15s} {'Evo2 FP':<15s}")
for q in nonchim.cov_q.cat.categories:
    sub = nonchim[nonchim.cov_q == q]
    dn = sub.dnab_flagged.sum(); en = sub.evo_flagged.sum()
    print(f"  {q:<10s}  {sub['cov'].min():.1f}-{sub['cov'].max():.1f}           "
          f"{dn}/{len(sub)} ({100*dn/len(sub):.0f}%)      "
          f"{en}/{len(sub)} ({100*en/len(sub):.0f}%)")

print(f"\n=== GC quartile FP rate — DNABERT-S vs Evo2 ===")
print(f"{'Quartile':<12s} {'GC range':<18s} {'DNABERT-S FP':<15s} {'Evo2 FP':<15s}")
for q in nonchim.gc_q.cat.categories:
    sub = nonchim[nonchim.gc_q == q]
    dn = sub.dnab_flagged.sum(); en = sub.evo_flagged.sum()
    print(f"  {q:<10s}  {sub['gc'].min():.3f}-{sub['gc'].max():.3f}  "
          f"{dn}/{len(sub)} ({100*dn/len(sub):.0f}%)      "
          f"{en}/{len(sub)} ({100*en/len(sub):.0f}%)")

# FN diagnostic — DNABERT-S missed chimeras
print(f"\n=== DNABERT-S CS False Negatives (missed chimeras) ===")
chim = dcs[dcs.true_chimera]
fn_bins = chim[~chim.pred]
print(f"  FN count: {len(fn_bins)} / 32 true chimeras")
print(f"  FN bins:")
for _, r in fn_bins.iterrows():
    m = meta[meta.bin_name == r.bin_name]
    if len(m):
        mm = m.iloc[0]
        print(f"    {r.bin_name}  cov={mm['cov']:.1f}  gc={mm['gc']:.3f}  "
              f"dnab_score={r.max_outlier_score:.3f}  "
              f"evo2_score={evo_cs[evo_cs.bin_name==r.bin_name].max_outlier_score.iloc[0]:.2f}")

# Save
nonchim.to_csv(FP_ANA / "dnaberts_fp_diag.tsv", sep="\t", index=False)
print(f"\n=> dnaberts_fp_diag.tsv written")
