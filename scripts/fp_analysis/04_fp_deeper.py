#!/usr/bin/env python3
"""Deeper diagnosis of FP causes beyond cross-sample same-species.
For each FP bin, decompose outlier contigs by what makes them outliers.
"""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from Bio import SeqIO
from scipy.stats import mannwhitneyu

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

def main():
    contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")
    bins = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
    tp_bins = set(pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name)

    # Load gold standard
    gold = {}
    for n in range(21):
        f = RESULTS / "amber_eval" / f"gold_standard_baseline_sample{n}.tsv"
        if not f.exists(): continue
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("@@"): continue
            parts = line.split("\t")
            if len(parts) >= 2: gold[parts[0]] = parts[1]

    # Per-bin majority genome
    bin_gen = {}
    for bn in set(val.bin_name):
        sample = sample_of(bn)
        fa = RESULTS / sample / "results" / "bins" / f"{bn}.fa"
        if not fa.exists(): continue
        gs = [gold.get(r.id.split()[0]) for r in SeqIO.parse(str(fa), "fasta")]
        gs = [g for g in gs if g]
        if gs: bin_gen[bn] = pd.Series(gs).value_counts().idxmax()

    # Load embeddings for per-contig features
    data = np.load(RESULTS / "contig_embeddings.npz")
    emb = data["embeddings"]
    names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
    n2i = {n: i for i, n in enumerate(names)}

    # Contig length & GC from FASTA files
    contig_len, contig_gc = {}, {}
    for sample_dir in sorted((RESULTS).glob("baseline_sample*/results/bins")):
        for fa in sample_dir.glob("*.fa"):
            for rec in SeqIO.parse(str(fa), "fasta"):
                cid = rec.id.split()[0]
                seq = str(rec.seq).upper()
                L = len(seq)
                if L == 0: continue
                contig_len[cid] = L
                contig_gc[cid] = (seq.count("G") + seq.count("C")) / max(1, L - seq.count("N"))

    # Annotate contig-level table
    contigs["own_sample"] = contigs.bin_name.apply(sample_of)
    contigs["other_sample"] = contigs.nearest_other_bin.apply(sample_of)
    contigs["cross_sample"] = contigs.own_sample != contigs.other_sample
    contigs["own_gen"] = contigs.bin_name.map(bin_gen)
    contigs["other_gen"] = contigs.nearest_other_bin.map(bin_gen)
    contigs["same_genome"] = contigs.own_gen == contigs.other_gen
    contigs["set"] = np.where(contigs.bin_name.isin(fp_bins), "FP",
                     np.where(contigs.bin_name.isin(tp_bins), "TP", "OTHER"))
    contigs["length"] = contigs.contig_name.map(contig_len)
    contigs["gc"] = contigs.contig_name.map(contig_gc)

    fp_out = contigs[(contigs["set"] == "FP") & (contigs.is_outlier == True)]
    tp_out = contigs[(contigs["set"] == "TP") & (contigs.is_outlier == True)]

    print(f"FP outlier contigs: {len(fp_out)}")
    print(f"TP outlier contigs: {len(tp_out)}")

    # FP outlier decomposition
    fp_same_sp_cs = fp_out[fp_out.cross_sample & fp_out.same_genome]      # same species, different sample
    fp_diff_sp_cs = fp_out[fp_out.cross_sample & ~fp_out.same_genome]     # different species, different sample
    fp_same_sample = fp_out[~fp_out.cross_sample]                          # same sample (any species)

    print(f"\n=== FP outlier decomposition ===")
    print(f"  Cross-sample, SAME species:   {len(fp_same_sp_cs)}/{len(fp_out)} ({100*len(fp_same_sp_cs)/len(fp_out):.1f}%)")
    print(f"  Cross-sample, DIFF species:   {len(fp_diff_sp_cs)}/{len(fp_out)} ({100*len(fp_diff_sp_cs)/len(fp_out):.1f}%)")
    print(f"  Same-sample (within):         {len(fp_same_sample)}/{len(fp_out)} ({100*len(fp_same_sample)/len(fp_out):.1f}%)")

    # For the cross-sample DIFF species FP outliers: what genera/families?
    print(f"\n=== Cross-sample DIFF species FP outliers: top pairs ===")
    pair = fp_diff_sp_cs.groupby(["own_gen", "other_gen"]).size().sort_values(ascending=False).head(10)
    print(pair)

    # d_own / d_nearest_other distributions
    print(f"\n=== Absolute distance distributions (FP outliers) ===")
    print(f"  d_own:          mean={fp_out.d_own.mean():.4f}  median={fp_out.d_own.median():.4f}  max={fp_out.d_own.max():.4f}")
    print(f"  d_nearest:      mean={fp_out.d_nearest_other.mean():.4f}  median={fp_out.d_nearest_other.median():.4f}")
    print(f"  outlier_score:  mean={fp_out.outlier_score.mean():.2f}  median={fp_out.outlier_score.median():.2f}  max={fp_out.outlier_score.max():.2f}")
    print(f"=== Absolute distance distributions (TP outliers) ===")
    print(f"  d_own:          mean={tp_out.d_own.mean():.4f}  median={tp_out.d_own.median():.4f}  max={tp_out.d_own.max():.4f}")
    print(f"  d_nearest:      mean={tp_out.d_nearest_other.mean():.4f}  median={tp_out.d_nearest_other.median():.4f}")

    # Key check: at same outlier_score threshold, does d_own separate FP from TP?
    print(f"\n=== d_own as alternative discriminator ===")
    for thr in [0.005, 0.01, 0.02, 0.03, 0.05]:
        fp_hit = (fp_out.d_own > thr).sum()
        tp_hit = (tp_out.d_own > thr).sum()
        print(f"  d_own > {thr}:  FP={fp_hit}/{len(fp_out)} ({100*fp_hit/len(fp_out):.1f}%)  "
              f"TP={tp_hit}/{len(tp_out)} ({100*tp_hit/len(tp_out):.1f}%)")

    # Length & GC of outliers
    print(f"\n=== Outlier contig length/GC ===")
    print(f"  FP length mean:     {fp_out.length.mean():.0f}")
    print(f"  TP length mean:     {tp_out.length.mean():.0f}")
    print(f"  FP GC mean:         {fp_out.gc.mean():.3f}")
    print(f"  TP GC mean:         {tp_out.gc.mean():.3f}")

    # Bin size (n contigs) effect
    print(f"\n=== Bin size effect ===")
    bn_size = bins.set_index("bin_name")["n_embedded_contigs"].to_dict()
    fp_bin_sizes = [bn_size[b] for b in fp_bins if b in bn_size]
    tp_bin_sizes = [bn_size[b] for b in tp_bins if b in bn_size]
    non_called = set(bins.bin_name) - fp_bins - tp_bins
    non_called_sizes = [bn_size[b] for b in non_called if b in bn_size]
    print(f"  FP bin size median: {np.median(fp_bin_sizes):.0f}")
    print(f"  TP bin size median: {np.median(tp_bin_sizes):.0f}")
    print(f"  TN/FN bin size median: {np.median(non_called_sizes):.0f}")

    # Within-bin embedding variance (is centroid representative?)
    print(f"\n=== Within-bin embedding dispersion ===")
    # For each bin, compute mean pairwise cosine distance
    from sklearn.metrics.pairwise import cosine_distances
    def bin_spread(bn):
        cs = [c for c in contigs[contigs.bin_name == bn].contig_name.unique() if c in n2i]
        if len(cs) < 2: return np.nan
        E = emb[[n2i[c] for c in cs]]
        D = cosine_distances(E, E)
        iu = np.triu_indices(len(cs), k=1)
        return float(D[iu].mean())

    print("  Computing bin spread for FPs...")
    fp_spread = pd.Series({b: bin_spread(b) for b in list(fp_bins)[:52]})
    tp_spread = pd.Series({b: bin_spread(b) for b in list(tp_bins)})
    non_spread = pd.Series({b: bin_spread(b) for b in list(non_called)[:47]})
    print(f"  FP bin mean pairwise cosine dist: mean={fp_spread.mean():.4f}  median={fp_spread.median():.4f}")
    print(f"  TP bin mean pairwise cosine dist: mean={tp_spread.mean():.4f}  median={tp_spread.median():.4f}")
    print(f"  TN/FN bin mean pairwise cosine dist: mean={non_spread.mean():.4f}  median={non_spread.median():.4f}")

    # Does bin with higher spread → more likely flagged as FP?
    # Compare spread of FP vs TN
    from scipy.stats import mannwhitneyu as mwu
    if len(fp_spread) and len(non_spread):
        _, pv = mwu(fp_spread.dropna(), non_spread.dropna(), alternative="greater")
        print(f"  Mann-Whitney p (FP spread > TN): {pv:.3e}")

if __name__ == "__main__":
    main()
