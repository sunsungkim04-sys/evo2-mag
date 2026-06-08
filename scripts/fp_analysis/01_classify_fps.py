#!/usr/bin/env python3
"""Classify FP/TP bins using continuous-score enrichment.

Approach:
  For each bin, compare outlier contigs vs non-outlier contigs using:
    (a) dominant class (chromosome/plasmid/virus) fractions - Fisher exact
    (b) mean plasmid_score - Mann-Whitney U
    (c) mean virus_score - Mann-Whitney U
    (d) mobile gene density - Fisher exact on >= 2 mobile/phage gene contigs
  A bin is MGE-enriched if ANY of (a)-(d) is significant (p<0.05)
  in the direction outlier > non-outlier.

Also report the CLASS where the enrichment occurs (plasmid / virus / IS-transposon).
"""
import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import fisher_exact, mannwhitneyu

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
GEN = FP_ANA / "genomad"

def main():
    bin_map = pd.read_csv(FP_ANA / "pooled_contig_bin_map.tsv", sep="\t")
    agg = pd.read_csv(GEN / "pooled_fp_tp_aggregated_classification" /
                       "pooled_fp_tp_aggregated_classification.tsv", sep="\t")
    agg["dominant"] = agg[["chromosome_score", "plasmid_score", "virus_score"]].idxmax(axis=1).str.replace("_score", "", regex=False)

    fp_out = pd.read_csv(FP_ANA / "fp_outlier_contigs.tsv", sep="\t")
    tp_out = pd.read_csv(FP_ANA / "tp_outlier_contigs.tsv", sep="\t")
    genes = pd.read_csv(GEN / "pooled_fp_tp_annotate/pooled_fp_tp_genes.tsv", sep="\t")
    genes = genes.dropna(subset=["annotation_description"]).copy()
    genes["ann_lower"] = genes["annotation_description"].str.lower()

    MGE_KW = ["integrase", "transposase", "recombinase", "resolvase", "relaxase"]
    PHAGE_KW = ["phage", "terminase", "capsid", "portal", "tail fiber"]
    def match(s, kws): return any(k in s for k in kws)

    def gtoc(g):
        p = str(g).rsplit("_", 1)
        return p[0] if len(p) == 2 and p[1].isdigit() else g
    genes["contig"] = genes["gene"].map(gtoc)

    # Per-contig counts of mobile / phage genes
    mobile_count = (genes[genes.ann_lower.map(lambda s: match(s, MGE_KW))]
                    .contig.value_counts().to_dict())
    phage_count = (genes[genes.ann_lower.map(lambda s: match(s, PHAGE_KW))]
                   .contig.value_counts().to_dict())

    # Setup lookups
    pscore = dict(zip(agg.seq_name, agg.plasmid_score))
    vscore = dict(zip(agg.seq_name, agg.virus_score))
    dom = dict(zip(agg.seq_name, agg.dominant))

    # Outlier maps
    outlier_of = {}
    for df in [fp_out, tp_out]:
        for bn, grp in df.groupby("bin_name"):
            outlier_of[bn] = set(grp.contig_name)

    setof = dict(zip(bin_map.bin_name, bin_map["set"]))
    key_renamed = {}
    for _, r in bin_map.iterrows():
        key_renamed.setdefault(r.bin_name, {})[r.original_contig] = r.renamed_contig

    rows = []
    for bn in sorted(set(bin_map.bin_name)):
        bmap = bin_map[bin_map.bin_name == bn]
        all_c = list(bmap.renamed_contig)
        orig_to_ren = key_renamed[bn]
        out_ren = {orig_to_ren[c] for c in outlier_of.get(bn, set()) if c in orig_to_ren}
        non_ren = [c for c in all_c if c not in out_ren]
        out_ren_list = [c for c in all_c if c in out_ren]

        n_o = len(out_ren_list)
        n_n = len(non_ren)
        if n_o == 0 or n_n == 0:
            rows.append({"bin_name": bn, "set": setof.get(bn),
                         "n_outlier": n_o, "n_nonoutlier": n_n,
                         "enriched": False, "reason": "no_split",
                         "labels": f"Unclassified-{setof.get(bn, 'UNK')}"})
            continue

        # (a) Dominant-class fractions (Fisher)
        o_plas = sum(1 for c in out_ren_list if dom.get(c) == "plasmid")
        n_plas = sum(1 for c in non_ren if dom.get(c) == "plasmid")
        o_vir = sum(1 for c in out_ren_list if dom.get(c) == "virus")
        n_vir = sum(1 for c in non_ren if dom.get(c) == "virus")

        _, p_fisher_plas = fisher_exact([[o_plas, n_o - o_plas], [n_plas, n_n - n_plas]], alternative="greater") if o_plas + n_plas else (None, 1.0)
        _, p_fisher_vir = fisher_exact([[o_vir, n_o - o_vir], [n_vir, n_n - n_vir]], alternative="greater") if o_vir + n_vir else (None, 1.0)

        # (b/c) Mann-Whitney on continuous scores
        p_out = [pscore.get(c, 0) for c in out_ren_list]
        p_non = [pscore.get(c, 0) for c in non_ren]
        v_out = [vscore.get(c, 0) for c in out_ren_list]
        v_non = [vscore.get(c, 0) for c in non_ren]
        try:
            _, p_mw_plas = mannwhitneyu(p_out, p_non, alternative="greater")
        except Exception:
            p_mw_plas = 1.0
        try:
            _, p_mw_vir = mannwhitneyu(v_out, v_non, alternative="greater")
        except Exception:
            p_mw_vir = 1.0

        # (d) Mobile gene density: contig has >=2 mobile/phage genes
        def is_mobile_contig(c): return mobile_count.get(c, 0) >= 2
        def is_phage_contig(c): return phage_count.get(c, 0) >= 2
        o_mob = sum(1 for c in out_ren_list if is_mobile_contig(c))
        n_mob = sum(1 for c in non_ren if is_mobile_contig(c))
        o_phg = sum(1 for c in out_ren_list if is_phage_contig(c))
        n_phg = sum(1 for c in non_ren if is_phage_contig(c))
        _, p_fisher_mob = fisher_exact([[o_mob, n_o - o_mob], [n_mob, n_n - n_mob]], alternative="greater") if o_mob + n_mob else (None, 1.0)
        _, p_fisher_phg = fisher_exact([[o_phg, n_o - o_phg], [n_phg, n_n - n_phg]], alternative="greater") if o_phg + n_phg else (None, 1.0)

        labels = []
        ALPHA = 0.05
        # Plasmid: dominant-frac OR continuous-score
        if (p_fisher_plas < ALPHA and o_plas / n_o > n_plas / n_n) or \
           (p_mw_plas < ALPHA and np.mean(p_out) > np.mean(p_non)):
            labels.append("MGE-plasmid")
        # Virus
        if (p_fisher_vir < ALPHA and o_vir / n_o > n_vir / n_n) or \
           (p_mw_vir < ALPHA and np.mean(v_out) > np.mean(v_non)):
            labels.append("MGE-viral")
        # Phage genes (secondary virus signal)
        if p_fisher_phg < ALPHA and o_phg / n_o > n_phg / n_n and "MGE-viral" not in labels:
            labels.append("MGE-viral")
        # IS/transposon
        if p_fisher_mob < ALPHA and o_mob / n_o > n_mob / n_n:
            labels.append("MGE-IS/transposon")

        enriched = len(labels) > 0
        if not enriched:
            labels.append(f"Unclassified-{setof.get(bn, 'UNK')}")

        rows.append({
            "bin_name": bn, "set": setof.get(bn),
            "n_outlier": n_o, "n_nonoutlier": n_n,
            "out_plas_frac": round(o_plas / n_o, 3) if n_o else 0,
            "non_plas_frac": round(n_plas / n_n, 3) if n_n else 0,
            "out_vir_frac": round(o_vir / n_o, 3) if n_o else 0,
            "non_vir_frac": round(n_vir / n_n, 3) if n_n else 0,
            "mean_out_pscore": round(np.mean(p_out), 3) if p_out else 0,
            "mean_non_pscore": round(np.mean(p_non), 3) if p_non else 0,
            "mean_out_vscore": round(np.mean(v_out), 3) if v_out else 0,
            "mean_non_vscore": round(np.mean(v_non), 3) if v_non else 0,
            "out_mobile_gene_contigs": o_mob, "non_mobile_gene_contigs": n_mob,
            "out_phage_gene_contigs": o_phg, "non_phage_gene_contigs": n_phg,
            "p_fisher_plasmid": round(p_fisher_plas, 4),
            "p_mw_plasmid": round(p_mw_plas, 4),
            "p_fisher_virus": round(p_fisher_vir, 4),
            "p_mw_virus": round(p_mw_vir, 4),
            "p_fisher_mobile": round(p_fisher_mob, 4),
            "p_fisher_phage": round(p_fisher_phg, 4),
            "enriched": bool(enriched),
            "labels": ";".join(labels),
        })

    df = pd.DataFrame(rows)
    df.to_csv(FP_ANA / "fp_classification.tsv", sep="\t", index=False)

    # Summary
    fp = df[df["set"] == "FP"]
    tp = df[df["set"] == "TP"]
    print(f"FP: {len(fp)}  TP: {len(tp)}")
    print(f"Any-MGE enriched: FP={fp.enriched.sum()}/{len(fp)} ({100*fp.enriched.sum()/len(fp):.1f}%)  "
          f"TP={tp.enriched.sum()}/{len(tp)} ({100*tp.enriched.sum()/len(tp):.1f}%)")
    print("\nLabel breakdown:")
    for lab in ["MGE-plasmid", "MGE-viral", "MGE-IS/transposon",
                "Unclassified-FP", "Unclassified-TP"]:
        f = sum(fp.labels.str.contains(lab, regex=False))
        t = sum(tp.labels.str.contains(lab, regex=False))
        print(f"  {lab:<25} FP={f:>3}/{len(fp)}  ({100*f/len(fp):>4.1f}%)   TP={t:>3}/{len(tp)} ({100*t/len(tp):>4.1f}%)")

    print("\n=== Outlier vs Non-outlier plasmid_score (mean across FP bins) ===")
    print(f"FP outlier mean pscore: {fp.mean_out_pscore.mean():.3f}")
    print(f"FP nonoutlier mean pscore: {fp.mean_non_pscore.mean():.3f}")
    print(f"TP outlier mean pscore: {tp.mean_out_pscore.mean():.3f}")
    print(f"TP nonoutlier mean pscore: {tp.mean_non_pscore.mean():.3f}")

    print(f"\n=== Outlier fraction dominant=plasmid (avg across bins) ===")
    print(f"FP outlier plas-frac: {fp.out_plas_frac.mean():.3f}")
    print(f"FP nonoutlier plas-frac: {fp.non_plas_frac.mean():.3f}")
    print(f"TP outlier plas-frac: {tp.out_plas_frac.mean():.3f}")
    print(f"TP nonoutlier plas-frac: {tp.non_plas_frac.mean():.3f}")

if __name__ == "__main__":
    main()
