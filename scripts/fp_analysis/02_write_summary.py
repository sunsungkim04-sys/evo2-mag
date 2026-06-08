#!/usr/bin/env python3
"""Generate fp_summary.md + per-category example bins for the paper figure source."""
import pandas as pd
from pathlib import Path

FP_ANA = Path.home() / "results" / "fp_analysis"

df = pd.read_csv(FP_ANA / "fp_classification.tsv", sep="\t")
fp = df[df["set"] == "FP"].copy()
tp = df[df["set"] == "TP"].copy()

CATS = ["MGE-plasmid", "MGE-viral", "MGE-IS/transposon"]

def tally(d, label):
    return int(d.labels.str.contains(label, regex=False).sum())

def pct(n, tot):
    return f"{100*n/tot:.1f}%" if tot else "n/a"

lines = []
lines.append("# FP MGE Classification Summary\n")
lines.append("## Quick numbers\n")
lines.append(f"- FP bins: {len(fp)}")
lines.append(f"- TP bins (control): {len(tp)}")
lines.append(f"- FP outlier contigs: pulled from fp_outlier_contigs.tsv")
lines.append(f"- TP outlier contigs: pulled from tp_outlier_contigs.tsv\n")

lines.append("## Category counts (multi-label possible)\n")
lines.append("| Category | FP | FP% | TP | TP% |")
lines.append("|----------|-----|-----|-----|-----|")
for c in CATS:
    fn, tn = tally(fp, c), tally(tp, c)
    lines.append(f"| {c} | {fn} | {pct(fn, len(fp))} | {tn} | {pct(tn, len(tp))} |")

fp_mge = fp[fp.labels.str.contains("MGE-", regex=False)]
tp_mge = tp[tp.labels.str.contains("MGE-", regex=False)]
fp_only_mge = fp[~fp.labels.str.contains("Unclassified", regex=False)]
lines.append(f"| **Any MGE** | **{len(fp_mge)}** | **{pct(len(fp_mge), len(fp))}** | **{len(tp_mge)}** | **{pct(len(tp_mge), len(tp))}** |")
lines.append(f"| Unclassified-FP | {tally(fp, 'Unclassified-FP')} | {pct(tally(fp, 'Unclassified-FP'), len(fp))} | — | — |\n")

lines.append("## Interpretation\n")
fp_mge_frac = len(fp_mge) / len(fp) if len(fp) else 0
if fp_mge_frac >= 0.5:
    lines.append(f"**≥50% FP MGE-enriched ({fp_mge_frac*100:.1f}%)** → paper angle confirmed:")
    lines.append("*Evo2 is a unified chimera + MGE heterogeneity detector.*")
    lines.append("Core vs MGE signal complementarity is a unique FM contribution.")
elif fp_mge_frac >= 0.2:
    lines.append(f"**{fp_mge_frac*100:.1f}% FP MGE-enriched (20–50%)** → partial story:")
    lines.append("'High-recall screening with partial MGE awareness'.")
    lines.append("Still stronger than CheckM2 but need careful framing.")
else:
    lines.append(f"**Only {fp_mge_frac*100:.1f}% FP MGE-enriched** → chimera story weak.")
    lines.append("Consider pivot to cosine metric paper or benchmark-only paper.")

lines.append("\n## TP control check\n")
tp_mge_frac = len(tp_mge) / len(tp) if len(tp) else 0
if tp_mge_frac < fp_mge_frac:
    lines.append(f"TP MGE ({tp_mge_frac*100:.1f}%) < FP MGE ({fp_mge_frac*100:.1f}%) — control passes.")
    lines.append("FP MGE signal is not trivially reproduced by any flagged bin.")
else:
    lines.append(f"⚠️ TP MGE ({tp_mge_frac*100:.1f}%) ≥ FP MGE ({fp_mge_frac*100:.1f}%) — control concern.")
    lines.append("Revisit framing: MGE may just co-occur with any high-embedding-heterogeneity bin.")

lines.append("\n## Top examples (per category, highest outlier_score)\n")
bins = pd.read_csv(Path.home() / "results" / "chimera_embedding_bins.tsv", sep="\t")
fp_j = fp.merge(bins[["bin_name", "max_outlier_score"]], on="bin_name", how="left")
for c in CATS:
    sub = fp_j[fp_j.labels.str.contains(c, regex=False)].sort_values("max_outlier_score", ascending=False).head(3)
    lines.append(f"### {c}")
    for _, r in sub.iterrows():
        lines.append(f"- `{r.bin_name}` (max_outlier={r.max_outlier_score:.2f}, n_outlier={r.n_outlier_contigs}/{r.n_total_contigs})")
    lines.append("")

lines.append("## Files\n")
lines.append("- `fp_classification.tsv`: per-bin labels + signal counts")
lines.append("- `genomad/pooled_fp_tp_summary/pooled_fp_tp_plasmid_summary.tsv`")
lines.append("- `genomad/pooled_fp_tp_summary/pooled_fp_tp_virus_summary.tsv`")
lines.append("- `isescan/` (various hit files)")

out = FP_ANA / "fp_summary.md"
out.write_text("\n".join(lines))
print(f"Wrote {out} ({len(lines)} lines)")
print("\n" + "\n".join(lines))
