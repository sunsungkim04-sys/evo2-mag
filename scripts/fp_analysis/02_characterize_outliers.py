#!/usr/bin/env python3
"""What ARE Evo2 outlier contigs in FP bins, if not MGEs?
Check multiple possibilities:
  (1) unmapped (don't map to any reference genome) — cross-sample or assembly artifacts
  (2) short contigs (assembly fragments)
  (3) different GC content
  (4) already-characterized plasmid/virus (for reference)
"""
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO
from scipy.stats import mannwhitneyu, fisher_exact

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def load_gold():
    contig2gen = {}
    for n in range(21):
        f = RESULTS / "amber_eval" / f"gold_standard_baseline_sample{n}.tsv"
        if not f.exists(): continue
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("@@"): continue
            parts = line.split("\t")
            if len(parts) >= 2:
                contig2gen[parts[0]] = parts[1]
    return contig2gen

def load_contig_meta(fp_bins, tp_bins):
    """Extract per-contig length and GC from bin FASTAs."""
    rows = []
    for bn in set(fp_bins + tp_bins):
        m = bn.split(".bin.")
        sample = m[0]
        fa = RESULTS / sample / "results" / "bins" / f"{bn}.fa"
        if not fa.exists(): continue
        for rec in SeqIO.parse(str(fa), "fasta"):
            seq = str(rec.seq).upper()
            gc = (seq.count("G") + seq.count("C")) / max(1, len(seq) - seq.count("N"))
            rows.append({"bin_name": bn, "contig": rec.id.split()[0],
                         "length": len(seq), "gc": gc,
                         "n_frac": seq.count("N") / max(1, len(seq))})
    return pd.DataFrame(rows)

def main():
    fp_bins_df = pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t")
    tp_bins_df = pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t")
    fp_out = pd.read_csv(FP_ANA / "fp_outlier_contigs.tsv", sep="\t")
    tp_out = pd.read_csv(FP_ANA / "tp_outlier_contigs.tsv", sep="\t")

    contig2gen = load_gold()
    print(f"Gold standard entries: {len(contig2gen)}")

    fp_list = fp_bins_df.bin_name.tolist()
    tp_list = tp_bins_df.bin_name.tolist()
    meta = load_contig_meta(fp_list, tp_list)
    print(f"Contig meta loaded: {len(meta)}")

    outlier_keys = {(r.bin_name, r.contig_name) for _, r in fp_out.iterrows()} | \
                   {(r.bin_name, r.contig_name) for _, r in tp_out.iterrows()}
    meta["is_outlier"] = [(r.bin_name, r.contig) in outlier_keys for _, r in meta.iterrows()]
    meta["is_unmapped"] = ~meta.contig.isin(contig2gen)
    meta["genome"] = meta.contig.map(contig2gen)
    meta["set"] = meta.bin_name.map(lambda b: "FP" if b in set(fp_list) else ("TP" if b in set(tp_list) else "OTHER"))

    for grp_set in ["FP", "TP"]:
        sub = meta[meta["set"] == grp_set]
        out = sub[sub.is_outlier]
        non = sub[~sub.is_outlier]
        print(f"\n=== {grp_set} ({len(sub)} contigs, {len(out)} outlier / {len(non)} non) ===")

        # Unmapped
        o_un = out.is_unmapped.sum(); n_un = non.is_unmapped.sum()
        print(f"  unmapped: outlier={o_un}/{len(out)} ({100*o_un/max(1,len(out)):.1f}%)  "
              f"non-outlier={n_un}/{len(non)} ({100*n_un/max(1,len(non)):.1f}%)")
        _, pv = fisher_exact([[o_un, len(out)-o_un], [n_un, len(non)-n_un]], alternative="greater")
        print(f"  Fisher p (outlier more unmapped): {pv:.3e}")

        # Length
        print(f"  length mean: outlier={out.length.mean():.0f}  non-outlier={non.length.mean():.0f}  "
              f"median: outlier={out.length.median():.0f}  non-outlier={non.length.median():.0f}")
        try:
            _, pv = mannwhitneyu(out.length, non.length, alternative="less")
            print(f"  Mann-Whitney p (outlier shorter): {pv:.3e}")
        except Exception: pass

        # GC
        print(f"  GC mean: outlier={out.gc.mean():.3f}  non-outlier={non.gc.mean():.3f}")
        try:
            _, pv = mannwhitneyu(out.gc, non.gc, alternative="two-sided")
            print(f"  Mann-Whitney p (outlier GC differs): {pv:.3e}")
        except Exception: pass

        # N fraction (N-rich contigs = poor assembly)
        print(f"  N-fraction mean: outlier={out.n_frac.mean():.4f}  non-outlier={non.n_frac.mean():.4f}")

    # Per-bin breakdown for FP: which bins have high unmapped outlier rates?
    print("\n=== FP bin: outlier unmapped rate ===")
    fp_sub = meta[meta["set"] == "FP"]
    summary = fp_sub.groupby("bin_name").apply(
        lambda d: pd.Series({
            "n_outlier": d.is_outlier.sum(),
            "outlier_unmapped_frac": d[d.is_outlier].is_unmapped.mean() if d.is_outlier.any() else 0,
            "nonoutlier_unmapped_frac": d[~d.is_outlier].is_unmapped.mean() if (~d.is_outlier).any() else 0,
        })
    ).reset_index()
    summary["unmapped_gap"] = summary.outlier_unmapped_frac - summary.nonoutlier_unmapped_frac
    print(summary.sort_values("unmapped_gap", ascending=False).head(15).to_string(index=False))

    meta.to_csv(FP_ANA / "contig_characterization.tsv", sep="\t", index=False)
    summary.to_csv(FP_ANA / "fp_bin_unmapped_summary.tsv", sep="\t", index=False)
    print("\n=> contig_characterization.tsv, fp_bin_unmapped_summary.tsv written")

if __name__ == "__main__":
    main()
