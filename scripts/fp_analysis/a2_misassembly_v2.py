#!/usr/bin/env python3
"""A2 v2: Correlate Evo2 perplexity windows with mmlong2's zero-coverage error regions."""
import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import mannwhitneyu

RESULTS = Path.home() / "results"
OUT = RESULTS / "fp_analysis"

# Load
perp = pd.read_csv(RESULTS / "perplexity_windows.tsv", sep="\t")
print(f"Perplexity windows: {len(perp)}")
print(f"Perplexity stats: mean={perp.perplexity.mean():.3f} median={perp.perplexity.median():.3f} max={perp.perplexity.max():.3f}")

all_errors = []
for n in range(21):
    f = RESULTS / f"baseline_sample{n}" / "tmp" / "curation" / "errors-zero_cov.tsv"
    if not f.exists(): continue
    df = pd.read_csv(f, sep="\t")
    df["sample"] = n
    df["full_contig"] = df.contig.apply(lambda c: f"baseline_sample{n}_{c}")
    # parse range
    df["err_start"] = df.range.apply(lambda r: int(r.split("-")[0]))
    df["err_end"] = df.range.apply(lambda r: int(r.split("-")[1]))
    all_errors.append(df)
errors = pd.concat(all_errors, ignore_index=True)
print(f"\nZero-cov errors: {len(errors)} regions across {errors['full_contig'].nunique()} contigs")
print(f"Error region size stats: mean={errors.range_size.mean():.0f}bp median={errors.range_size.median():.0f}")

# For each perplexity window, check if it overlaps any error region
print("\nComputing overlap (window vs error regions)...")
perp_by_contig = perp.groupby("contig")
err_by_contig = errors.groupby("full_contig")

overlap_flags = np.zeros(len(perp), dtype=bool)
for contig, sub in perp_by_contig:
    if contig not in err_by_contig.groups: continue
    err_sub = err_by_contig.get_group(contig)
    for _, er in err_sub.iterrows():
        mask = (sub.end >= er.err_start) & (sub.start <= er.err_end)
        overlap_flags[sub.index[mask]] = True

perp["overlaps_error"] = overlap_flags
n_ov = overlap_flags.sum()
print(f"Windows overlapping error regions: {n_ov}/{len(perp)} ({100*n_ov/len(perp):.3f}%)")

# Stats comparison
in_err = perp[perp.overlaps_error].perplexity
out_err = perp[~perp.overlaps_error].perplexity
print(f"\nPerplexity in error windows:  mean={in_err.mean():.3f} median={in_err.median():.3f} n={len(in_err)}")
print(f"Perplexity in clean windows:  mean={out_err.mean():.3f} median={out_err.median():.3f} n={len(out_err)}")

if len(in_err) > 0 and len(out_err) > 0:
    try:
        stat, p = mannwhitneyu(in_err, out_err, alternative="greater")
        print(f"Mann-Whitney U (error > clean): U={stat:.0f}, p={p:.3e}")
    except Exception as e:
        print(f"test failed: {e}")

# Does high-perplexity window = error region?
print(f"\nHigh-perplexity windows (top 5%): threshold = {perp.perplexity.quantile(0.95):.3f}")
top5 = perp[perp.perplexity >= perp.perplexity.quantile(0.95)]
print(f"  Top 5% n={len(top5)}, overlap error = {top5.overlaps_error.sum()} ({100*top5.overlaps_error.mean():.2f}%)")

# Precision/Recall of "perplexity > threshold" as error predictor
print("\n=== Perplexity-based error detection P/R sweep ===")
print(f"{'Thr':>8} {'Pred':>6} {'TP':>5} {'FP':>6} {'FN':>6} {'P':>6} {'R':>6} {'F1':>6}")
for thr in [1.5, 2.0, 3.0, 5.0, 8.0, 10.0, 20.0, 50.0, perp.perplexity.quantile(0.99)]:
    pred = perp.perplexity > thr
    y = perp.overlaps_error
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum()); tn = int((~pred & ~y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    print(f"  {thr:>6.2f} {int(pred.sum()):>6d} {tp:>5d} {fp:>6d} {fn:>6d} {p:>6.3f} {r:>6.3f} {f1:>6.3f}")

# Save
perp.to_csv(OUT / "perplexity_vs_errors.tsv", sep="\t", index=False)
errors.to_csv(OUT / "zero_cov_errors.tsv", sep="\t", index=False)
print(f"\n=> perplexity_vs_errors.tsv + zero_cov_errors.tsv written")
