#!/usr/bin/env python3
"""Why does Method C flag 52 FP bins?
Key check: what is 'nearest_other_bin' for FP outlier contigs?
  If it's the SAME species in a different sample -> outlier_score inflated by cross-sample
  comparison artifact, not real heterogeneity.
"""
import pandas as pd
import numpy as np
from pathlib import Path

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

def bin_majority_genome(bin_name, bin_map, contig2gen):
    """Return most common genome across contigs of a bin."""
    contigs = bin_map[bin_map.bin_name == bin_name].original_contig
    genomes = [contig2gen.get(c) for c in contigs if c in contig2gen]
    if not genomes: return None
    return pd.Series(genomes).value_counts().idxmax()

def sample_of_bin(bin_name):
    return bin_name.split(".bin.")[0]  # e.g. baseline_sample0

def main():
    contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")
    fp_bins = pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name.tolist()
    tp_bins = pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name.tolist()
    contig2gen = load_gold()

    # Build bin_map from all bin FASTAs (simpler: use gold standard range)
    # Actually we only need bin → majority genome mapping. Use chimera_validation_detail
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")

    # For each bin in val, compute majority genome from gold
    from Bio import SeqIO
    bin_genome = {}
    all_bins = set(val.bin_name)
    for bn in all_bins:
        sample = sample_of_bin(bn)
        fa = RESULTS / sample / "results" / "bins" / f"{bn}.fa"
        if not fa.exists(): continue
        gens = []
        for rec in SeqIO.parse(str(fa), "fasta"):
            cid = rec.id.split()[0]
            g = contig2gen.get(cid)
            if g: gens.append(g)
        if gens:
            bin_genome[bn] = pd.Series(gens).value_counts().idxmax()

    print(f"Bin-genome map: {len(bin_genome)} bins")

    # Filter to outlier contigs
    outliers = contigs[contigs.is_outlier == True].copy()
    outliers["own_sample"] = outliers.bin_name.apply(sample_of_bin)
    outliers["other_sample"] = outliers.nearest_other_bin.apply(sample_of_bin)
    outliers["cross_sample"] = outliers.own_sample != outliers.other_sample
    outliers["own_genome"] = outliers.bin_name.map(bin_genome)
    outliers["other_genome"] = outliers.nearest_other_bin.map(bin_genome)
    outliers["same_genome"] = outliers.own_genome == outliers.other_genome

    outliers["set"] = np.where(outliers.bin_name.isin(set(fp_bins)), "FP",
                      np.where(outliers.bin_name.isin(set(tp_bins)), "TP", "OTHER"))

    fp_out = outliers[outliers["set"] == "FP"]
    tp_out = outliers[outliers["set"] == "TP"]
    print(f"FP outlier contigs: {len(fp_out)}")
    print(f"TP outlier contigs: {len(tp_out)}")

    for setname, sub in [("FP", fp_out), ("TP", tp_out)]:
        print(f"\n=== {setname} outliers ({len(sub)}) ===")
        print(f"  nearest_other_bin in DIFFERENT sample: {sub.cross_sample.sum()}/{len(sub)} ({100*sub.cross_sample.mean():.1f}%)")
        print(f"  nearest_other_bin has SAME majority genome as own bin: "
              f"{sub.same_genome.sum()}/{len(sub)} ({100*sub.same_genome.mean():.1f}%)")
        # Of cross-sample nearest, how many map to same genome?
        cross = sub[sub.cross_sample]
        if len(cross):
            print(f"  Of cross-sample nearest: same genome = "
                  f"{cross.same_genome.sum()}/{len(cross)} ({100*cross.same_genome.mean():.1f}%)")
        # Distance distribution
        print(f"  d_own mean: {sub.d_own.mean():.5f}")
        print(f"  d_nearest_other mean: {sub.d_nearest_other.mean():.5f}")
        print(f"  outlier_score mean: {sub.outlier_score.mean():.2f}  median: {sub.outlier_score.median():.2f}")

    # Per-bin breakdown for FP: nearest_other is cross-sample same-genome?
    print("\n=== FP bins — nearest_other targets ===")
    per_bin = fp_out.groupby("bin_name").apply(
        lambda d: pd.Series({
            "n_out": len(d),
            "cross_sample_frac": d.cross_sample.mean(),
            "same_genome_frac": d.same_genome.mean(),
            "own_genome": d.own_genome.iloc[0],
            "top_other_bin": d.nearest_other_bin.value_counts().index[0] if len(d) else None,
            "top_other_genome": (d.other_genome.value_counts().index[0] if len(d) and d.other_genome.notna().any() else None),
            "top_other_count": d.nearest_other_bin.value_counts().iloc[0] if len(d) else 0,
        })
    ).reset_index()
    print(per_bin.sort_values("same_genome_frac", ascending=False).head(20).to_string(index=False))

    per_bin.to_csv(FP_ANA / "fp_nearest_other_analysis.tsv", sep="\t", index=False)
    print(f"\n=> fp_nearest_other_analysis.tsv written")

    # Summary stat: what fraction of FPs have nearest_other = same genome?
    fp_same = per_bin[per_bin.same_genome_frac >= 0.5]
    print(f"\nFP bins where >=50% of outlier contigs' nearest_other bin has SAME majority genome: "
          f"{len(fp_same)}/{len(per_bin)} ({100*len(fp_same)/len(per_bin):.1f}%)")

if __name__ == "__main__":
    main()
