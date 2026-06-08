#!/usr/bin/env python3
"""Check remaining FP hypotheses H-A, H-B, H-C, H-D, H-E, H-G comprehensively."""
import pandas as pd
import numpy as np
from pathlib import Path
import re
from Bio import SeqIO
from sklearn.metrics.pairwise import cosine_distances
from scipy.stats import mannwhitneyu

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"

def sample_of(b): return re.match(r"(baseline_sample\d+)", b).group(1)

def main():
    # Load everything we need
    contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
    tp_bins = set(pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name)

    # Load Mash pairwise distances
    mash = pd.read_csv(FP_ANA / "mash" / "pairwise.tsv", sep="\t", header=None,
                        names=["ref", "qry", "dist", "pvalue", "shared"])
    def to_bin(p):
        return Path(p).stem
    mash["ref_bin"] = mash["ref"].map(to_bin)
    mash["query_bin"] = mash["qry"].map(to_bin)
    mash_dict = {(r.ref_bin, r.query_bin): r.dist for _, r in mash.iterrows()}
    print(f"Mash pairs: {len(mash_dict)}")

    # Load gold standard for per-bin genome
    gold = {}
    for n in range(21):
        f = RESULTS / "amber_eval" / f"gold_standard_baseline_sample{n}.tsv"
        if not f.exists(): continue
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("@@"): continue
            parts = line.split("\t")
            if len(parts) >= 2: gold[parts[0]] = parts[1]

    bin_gen = {}
    for bn in set(val.bin_name):
        s = sample_of(bn)
        fa = RESULTS / s / "results" / "bins" / f"{bn}.fa"
        if not fa.exists(): continue
        gs = [gold.get(r.id.split()[0]) for r in SeqIO.parse(str(fa), "fasta")]
        gs = [g for g in gs if g]
        if gs: bin_gen[bn] = pd.Series(gs).value_counts().idxmax()

    # ============================================================
    # H-A: Phylogenetic confusion level via Mash distance
    # ============================================================
    print("\n" + "="*70)
    print("H-A: Phylogenetic confusion at which level?")
    print("="*70)
    contigs["own_gen"] = contigs.bin_name.map(bin_gen)
    contigs["other_gen"] = contigs.nearest_other_bin.map(bin_gen)
    contigs["mash_dist"] = contigs.apply(lambda r: mash_dict.get((r.bin_name, r.nearest_other_bin),
                                                                    mash_dict.get((r.nearest_other_bin, r.bin_name), np.nan)), axis=1)
    contigs["set"] = np.where(contigs.bin_name.isin(fp_bins), "FP",
                      np.where(contigs.bin_name.isin(tp_bins), "TP", "OTHER"))

    fp_out = contigs[(contigs["set"] == "FP") & (contigs.is_outlier == True)].copy()
    tp_out = contigs[(contigs["set"] == "TP") & (contigs.is_outlier == True)].copy()

    # Bin by Mash distance (phylogenetic distance)
    def bin_dist(d):
        if pd.isna(d): return "NA"
        if d <= 0.01: return "same-strain (Mash<=0.01)"
        if d <= 0.05: return "same-species (0.01-0.05, ~95% ANI)"
        if d <= 0.15: return "same-genus (0.05-0.15, 85-95% ANI)"
        if d <= 0.25: return "same-family (0.15-0.25, ~75-85% ANI)"
        return "distant (>0.25)"

    for setname, sub in [("FP", fp_out), ("TP", tp_out)]:
        print(f"\n{setname} outlier contigs' nearest_other_bin phylo distance:")
        sub["phylo_level"] = sub.mash_dist.map(bin_dist)
        counts = sub.phylo_level.value_counts()
        for level, cnt in counts.items():
            print(f"  {level:<40}  {cnt:>5}  ({100*cnt/len(sub):.1f}%)")
        print(f"  median Mash dist: {sub.mash_dist.median():.4f}")

    # ============================================================
    # H-C: Ratio vs log-ratio vs percentile-normalized
    # ============================================================
    print("\n" + "="*70)
    print("H-C: Alternative scoring functions")
    print("="*70)
    contigs["log_ratio"] = np.log10(np.clip(contigs.outlier_score, 1e-3, None))
    # Percentile within own bin of d_own
    contigs["d_own_pct"] = contigs.groupby("bin_name")["d_own"].rank(pct=True)
    # Mash-filtered outlier: ignore nearest_other if too close phylogenetically
    contigs["filtered_outlier_score"] = np.where(contigs.mash_dist > 0.05,
                                                   contigs.outlier_score, 0.0)

    # For each scoring function, compute FP/TP/F1 at best threshold via sweep
    bins_df = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    gold_chim = dict(zip(bins_df.bin_name, bins_df.true_chimera))

    def eval_score(score_col, agg="max"):
        binagg = contigs.groupby("bin_name")[score_col].agg(agg).reset_index()
        binagg["y"] = binagg.bin_name.map(gold_chim)
        best = {"f1": 0}
        for thr in sorted(set(np.round(binagg[score_col].values, 4))):
            pred = binagg[score_col] > thr
            y = binagg["y"].astype(bool)
            tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
            fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
            p = tp / (tp + fp) if tp + fp else 0
            r = tp / (tp + fn) if tp + fn else 0
            f1 = 2 * p * r / (p + r) if p + r else 0
            if f1 > best["f1"]:
                best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}
        return best

    score_funcs = [
        ("outlier_score", "max"),
        ("log_ratio", "max"),
        ("d_own", "max"),
        ("d_own", "mean"),
        ("filtered_outlier_score", "max"),
    ]
    for sc, ag in score_funcs:
        best = eval_score(sc, ag)
        if "thr" not in best:
            print(f"  {sc:<25}({ag}): no improvement found")
            continue
        print(f"  {sc:<25}({ag}): best thr={best['thr']:.4f}  "
              f"TP={best['tp']:>2} FP={best['fp']:>2}  P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")

    # ============================================================
    # H-D: Centroid representativeness — max(d_own) vs mean pairwise within bin
    # ============================================================
    print("\n" + "="*70)
    print("H-D: Centroid representativeness — does max(d_own) match within-bin spread?")
    print("="*70)
    data = np.load(RESULTS / "contig_embeddings.npz")
    emb = data["embeddings"]
    names = Path(RESULTS / "contig_names.txt").read_text().splitlines()
    n2i = {n: i for i, n in enumerate(names)}

    bin_stats = []
    for bn in set(val.bin_name):
        rows = contigs[contigs.bin_name == bn]
        cs = [c for c in rows.contig_name.unique() if c in n2i]
        if len(cs) < 3: continue
        E = emb[[n2i[c] for c in cs]]
        centroid = E.mean(axis=0, keepdims=True)
        d_to_centroid = cosine_distances(E, centroid).flatten()
        D_pair = cosine_distances(E, E)
        iu = np.triu_indices(len(cs), k=1)
        bin_stats.append({
            "bin_name": bn,
            "set": "FP" if bn in fp_bins else ("TP" if bn in tp_bins else "OTHER"),
            "true_chimera": gold_chim.get(bn),
            "max_d_own": float(d_to_centroid.max()),
            "mean_d_own": float(d_to_centroid.mean()),
            "mean_pairwise": float(D_pair[iu].mean()),
            "max_pairwise": float(D_pair[iu].max()),
            "n_contigs": len(cs),
        })
    bs = pd.DataFrame(bin_stats)
    bs.to_csv(FP_ANA / "bin_dispersion.tsv", sep="\t", index=False)

    for cat in ["FP", "TP", "OTHER"]:
        sub = bs[bs["set"] == cat]
        if not len(sub): continue
        print(f"\n{cat} bins (n={len(sub)}):")
        print(f"  max_d_own:         mean={sub.max_d_own.mean():.4f}  median={sub.max_d_own.median():.4f}")
        print(f"  mean_d_own:        mean={sub.mean_d_own.mean():.4f}  median={sub.mean_d_own.median():.4f}")
        print(f"  mean_pairwise:     mean={sub.mean_pairwise.mean():.4f}  median={sub.mean_pairwise.median():.4f}")
        print(f"  max_pairwise:      mean={sub.max_pairwise.mean():.4f}  median={sub.max_pairwise.median():.4f}")

    # max_d_own as standalone chimera predictor
    print("\nMax(d_own) alone as predictor:")
    bs_test = bs[bs.true_chimera.notna()].copy()
    best = {"f1": 0}
    for thr in sorted(set(np.round(bs_test.max_d_own.values, 4))):
        pred = bs_test.max_d_own > thr
        y = bs_test.true_chimera.astype(bool)
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp / (tp + fp) if tp + fp else 0
        r = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * r / (p + r) if p + r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}
    print(f"  best thr={best['thr']:.4f}  TP={best['tp']}  FP={best['fp']}  P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")

    # Mean_pairwise as predictor
    print("Mean pairwise within-bin as predictor:")
    best = {"f1": 0}
    for thr in sorted(set(np.round(bs_test.mean_pairwise.values, 4))):
        pred = bs_test.mean_pairwise > thr
        y = bs_test.true_chimera.astype(bool)
        tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
        fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
        p = tp / (tp + fp) if tp + fp else 0
        r = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * r / (p + r) if p + r else 0
        if f1 > best["f1"]:
            best = {"thr": thr, "tp": tp, "fp": fp, "fn": fn, "tn": tn, "p": p, "r": r, "f1": f1}
    print(f"  best thr={best['thr']:.4f}  TP={best['tp']}  FP={best['fp']}  P={best['p']:.3f} R={best['r']:.3f} F1={best['f1']:.4f}")

    # ============================================================
    # H-G: GC stratified analysis
    # ============================================================
    print("\n" + "="*70)
    print("H-G: Does model performance vary by bin GC content?")
    print("="*70)
    bin_gc = {}
    for bn in set(val.bin_name):
        s = sample_of(bn)
        fa = RESULTS / s / "results" / "bins" / f"{bn}.fa"
        if not fa.exists(): continue
        seq_all = ""
        for rec in SeqIO.parse(str(fa), "fasta"):
            seq_all += str(rec.seq).upper()
        if len(seq_all) == 0: continue
        bin_gc[bn] = (seq_all.count("G") + seq_all.count("C")) / max(1, len(seq_all) - seq_all.count("N"))

    bs["gc"] = bs.bin_name.map(bin_gc)
    print("\nBin GC distribution by category:")
    for cat in ["FP", "TP", "OTHER"]:
        sub = bs[bs["set"] == cat]
        if len(sub):
            print(f"  {cat}: GC mean={sub.gc.mean():.3f}  min={sub.gc.min():.3f}  max={sub.gc.max():.3f}")

    # FP rate by GC quartile
    all_bins = bs[bs.true_chimera.notna()].copy()
    all_bins["gc_q"] = pd.qcut(all_bins.gc, 4, labels=["Q1(low)", "Q2", "Q3", "Q4(high)"])
    print("\nFP rate by GC quartile (non-chimeric bins flagged / total non-chimeric):")
    nonchim = all_bins[~all_bins.true_chimera.astype(bool)]
    method_c = dict(zip(bins_df.bin_name, bins_df.predicted_methodC))
    nonchim["flagged"] = nonchim.bin_name.map(method_c).fillna(False)
    for q in nonchim.gc_q.unique():
        sub = nonchim[nonchim.gc_q == q]
        fp = sub.flagged.sum()
        print(f"  {q}: FP={fp}/{len(sub)} ({100*fp/len(sub):.1f}%)  GC range: {sub.gc.min():.2f}-{sub.gc.max():.2f}")

    print("\n\n=== DONE ===")

if __name__ == "__main__":
    main()
