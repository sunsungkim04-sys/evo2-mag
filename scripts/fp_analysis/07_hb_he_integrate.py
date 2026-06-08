#!/usr/bin/env python3
"""H-B (within-genome heterogeneity via rRNA/tRNA/gene density) +
H-E (coverage effect) + integrated GC-Otu analysis."""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from scipy.stats import mannwhitneyu, fisher_exact

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

def main():
    # Load aggregated bin metadata from all samples
    rows = []
    for sample_dir in sorted(RESULTS.glob("baseline_sample*/results")):
        for f in sample_dir.glob("*_bins.tsv"):
            df = pd.read_csv(f, sep="\t")
            rows.append(df)
    meta = pd.concat(rows, ignore_index=True)
    print(f"Bin metadata rows: {len(meta)}")
    print(f"Columns: cov={meta['cov'].dtype}, gc={meta['gc'].dtype}")

    # Load FP/TP status + scores
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    bins = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
    tp_bins = set(pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name)

    # meta "bin" column naming is `baseline_sample0.bin.1.1307` → matches our bin_name
    meta = meta.rename(columns={"bin": "bin_name"})
    meta["set"] = meta.bin_name.apply(lambda b: "FP" if b in fp_bins else ("TP" if b in tp_bins else "OTHER"))
    meta["method_c_flag"] = meta.bin_name.isin(fp_bins | tp_bins)
    meta = meta.merge(val[["bin_name", "true_chimera"]], on="bin_name", how="left")

    # ============================================================
    # H-B: rRNA / tRNA / gene density
    # ============================================================
    print("\n" + "="*70)
    print("H-B: rRNA/tRNA/gene density — within-genome heterogeneity signals")
    print("="*70)
    print("\n  Per-bin gene / RNA counts by set:")
    cols = ["bakta_16s", "bakta_23s", "bakta_5s", "bakta_trna_uniq", "bakta_cds_all", "bakta_cds_hyp", "bakta_cds_dens"]
    for cat in ["FP", "TP", "OTHER"]:
        sub = meta[meta["set"] == cat]
        if not len(sub): continue
        print(f"\n{cat} (n={len(sub)}):")
        for c in cols:
            if c in sub.columns:
                print(f"  {c:<20}: mean={sub[c].mean():.2f}  median={sub[c].median():.1f}")

    # ============================================================
    # H-E: Coverage
    # ============================================================
    print("\n" + "="*70)
    print("H-E: Bin coverage (depth)")
    print("="*70)
    for cat in ["FP", "TP", "OTHER"]:
        sub = meta[meta["set"] == cat]
        if not len(sub): continue
        print(f"{cat}: cov mean={sub['cov'].mean():.2f}  median={sub['cov'].median():.2f}  "
              f"min={sub['cov'].min():.2f}  max={sub['cov'].max():.2f}")
    print(f"\nCoverage quartile FP rate (non-chimeric only):")
    nonchim = meta[meta.true_chimera == False].copy()
    nonchim["cov_q"] = pd.qcut(nonchim["cov"], 4, labels=["Q1(low)", "Q2", "Q3", "Q4(high)"])
    for q in nonchim.cov_q.cat.categories:
        sub = nonchim[nonchim.cov_q == q]
        fp = sub.method_c_flag.sum()
        print(f"  {q}: FP={fp}/{len(sub)} ({100*fp/len(sub):.1f}%)  cov range: {sub['cov'].min():.1f}-{sub['cov'].max():.1f}")

    # ============================================================
    # Integrated: Genus-level of low-GC FP bins
    # ============================================================
    print("\n" + "="*70)
    print("Low-GC FP bins: what taxa are they?")
    print("="*70)
    low_gc_fp = meta[(meta["set"] == "FP") & (meta.gc < 0.62)]
    print(f"\n{len(low_gc_fp)} FP bins with GC < 62%:")
    for _, r in low_gc_fp.iterrows():
        # Extract genus from gtdb_tax
        tax = str(r.gtdb_tax) if pd.notna(r.gtdb_tax) else "NA"
        genus = ""
        for part in tax.split(";"):
            if part.startswith("g__"):
                genus = part[3:]
                break
        print(f"  {r.bin_name}  GC={r.gc:.3f}  cov={r.cov:.1f}  genus={genus or 'NA'}")

    # All FP vs TP genus
    def extract_genus(tax):
        if pd.isna(tax): return "NA"
        for part in str(tax).split(";"):
            if part.startswith("g__"):
                return part[3:] or "NA"
        return "NA"
    meta["genus"] = meta.gtdb_tax.apply(extract_genus)
    print("\nTop 10 genera by FP count:")
    fp_genus = meta[meta["set"] == "FP"]["genus"].value_counts().head(10)
    for g, n in fp_genus.items():
        tp_n = (meta[(meta["set"] == "TP") & (meta.genus == g)]).shape[0]
        other_n = (meta[(meta["set"] == "OTHER") & (meta.genus == g)]).shape[0]
        all_g = (meta[meta.genus == g]).shape[0]
        print(f"  {g:<30}: FP={n}  TP={tp_n}  OTHER={other_n}  (all={all_g})")

    # ============================================================
    # GUNC check: do FP bins have weak GUNC CSS that embedding picked up?
    # ============================================================
    print("\n" + "="*70)
    print("GUNC (chimerism by contamination) scores")
    print("="*70)
    for cat in ["FP", "TP", "OTHER"]:
        sub = meta[meta["set"] == cat]
        if not len(sub): continue
        print(f"{cat}: gunc_css mean={sub.gunc_css.mean():.3f}  gunc_rrs mean={sub.gunc_rrs.mean():.3f}  "
              f"gunc_pass rate={sub.gunc_pass.mean():.1%}")

    # save merged
    meta.to_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t", index=False)
    print(f"\n=> bin_metadata_merged.tsv written ({len(meta)} rows)")

if __name__ == "__main__":
    main()
