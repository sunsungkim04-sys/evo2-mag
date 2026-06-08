#!/usr/bin/env python3
"""Task C: Draft figures for multi-factor FP diagnosis paper."""
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path.home() / "results"
FP_ANA = RESULTS / "fp_analysis"
FIG_DIR = FP_ANA / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 200,
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
})

def main():
    contigs = pd.read_csv(RESULTS / "chimera_embedding_contigs.tsv", sep="\t")
    val = pd.read_csv(RESULTS / "chimera_validation_detail.tsv", sep="\t")
    fp_bins = set(pd.read_csv(FP_ANA / "fp_bins.tsv", sep="\t").bin_name)
    tp_bins = set(pd.read_csv(FP_ANA / "tp_bins.tsv", sep="\t").bin_name)
    meta = pd.read_csv(FP_ANA / "bin_metadata_merged.tsv", sep="\t")

    mash = pd.read_csv(FP_ANA / "mash" / "pairwise.tsv", sep="\t", header=None,
                        names=["ref", "qry", "dist", "pvalue", "shared"])
    mash["ref_bin"] = mash["ref"].map(lambda p: Path(p).stem)
    mash["query_bin"] = mash["qry"].map(lambda p: Path(p).stem)
    md = {(r.ref_bin, r.query_bin): r.dist for _, r in mash.iterrows()}
    contigs["mash"] = contigs.apply(lambda r: md.get((r.bin_name, r.nearest_other_bin),
                                                       md.get((r.nearest_other_bin, r.bin_name), np.nan)), axis=1)
    contigs["set"] = np.where(contigs.bin_name.isin(fp_bins), "FP",
                      np.where(contigs.bin_name.isin(tp_bins), "TP", "OTHER"))

    # ===== Fig 2: Mash distance histogram FP vs TP nearest_other =====
    fp_out = contigs[(contigs["set"] == "FP") & (contigs.is_outlier)]
    tp_out = contigs[(contigs["set"] == "TP") & (contigs.is_outlier)]
    fig, ax = plt.subplots(figsize=(6, 4))
    bins = np.linspace(0, 0.35, 40)
    ax.hist(fp_out.mash.dropna(), bins=bins, alpha=0.6, label=f"FP outliers (n={fp_out.mash.notna().sum()})", color="#d62728")
    ax.hist(tp_out.mash.dropna(), bins=bins, alpha=0.6, label=f"TP outliers (n={tp_out.mash.notna().sum()})", color="#2ca02c")
    for thr, lab in [(0.05, "species"), (0.15, "genus")]:
        ax.axvline(thr, color="black", ls="--", lw=0.6)
        ax.text(thr, ax.get_ylim()[1]*0.95, f"~{lab}", rotation=90, va="top", fontsize=8)
    ax.set_xlabel("Mash distance(own bin, nearest-other bin)")
    ax.set_ylabel("# outlier contigs")
    ax.set_title("Phylogenetic distance of nearest-other bin (Fig 2)")
    ax.legend()
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig2_mash_histogram.png", bbox_inches="tight")
    plt.close(fig)
    print("Fig 2 done")

    # ===== Fig 3: GC × Coverage heatmap, cell = FP rate =====
    nonchim = meta[meta.true_chimera == False].copy()
    nonchim["flagged"] = nonchim.bin_name.isin(fp_bins)
    nonchim["gc_bin"] = pd.cut(nonchim.gc, [0, 0.62, 0.65, 0.67, 0.73], labels=["<0.62", "0.62-0.65", "0.65-0.67", ">0.67"])
    nonchim["cov_bin"] = pd.cut(nonchim["cov"], [0, 11, 18, 32, 200], labels=["<11", "11-18", "18-32", ">32"])
    pivot = nonchim.pivot_table(index="gc_bin", columns="cov_bin", values="flagged", aggfunc="mean")
    counts = nonchim.pivot_table(index="gc_bin", columns="cov_bin", values="flagged", aggfunc="count")

    fig, ax = plt.subplots(figsize=(6, 4))
    im = ax.imshow(pivot.values, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1)
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns)
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            v = pivot.values[i, j]
            c = counts.values[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{100*v:.0f}%\n(n={int(c)})", ha="center", va="center",
                        color="white" if v > 0.5 else "black", fontsize=8)
    ax.set_xlabel("Coverage (x)")
    ax.set_ylabel("GC content")
    ax.set_title("FP rate on non-chimeric bins by GC × Coverage (Fig 3)")
    plt.colorbar(im, ax=ax, label="FP rate")
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig3_gc_cov_heatmap.png", bbox_inches="tight")
    plt.close(fig)
    print("Fig 3 done")

    # ===== Fig 4: Taxa-wise FP breakdown =====
    def gen_of(tax):
        if pd.isna(tax): return "NA"
        for p in str(tax).split(";"):
            if p.startswith("g__"): return p[3:] or "NA"
        return "NA"
    meta["genus"] = meta.gtdb_tax.apply(gen_of)
    meta["set"] = np.where(meta.bin_name.isin(fp_bins), "FP",
                  np.where(meta.bin_name.isin(tp_bins), "TP", "OTHER"))
    top_gen = meta[meta["set"] == "FP"].genus.value_counts().head(8).index.tolist()
    tg = meta[meta.genus.isin(top_gen)].copy()
    stacked = tg.groupby(["genus", "set"]).size().unstack(fill_value=0)
    stacked = stacked.reindex(top_gen)
    stacked = stacked[["OTHER", "TP", "FP"]]

    fig, ax = plt.subplots(figsize=(8, 4))
    colors = {"OTHER": "#7f7f7f", "TP": "#2ca02c", "FP": "#d62728"}
    stacked.plot(kind="bar", stacked=True, ax=ax,
                  color=[colors[c] for c in stacked.columns])
    ax.set_ylabel("# bins")
    ax.set_xlabel("Genus (top 8 FP contributors)")
    ax.set_title("Bin classification by genus (Fig 4)")
    ax.legend(loc="upper right")
    plt.xticks(rotation=30, ha="right")
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig4_taxa_breakdown.png", bbox_inches="tight")
    plt.close(fig)
    print("Fig 4 done")

    # ===== Fig 5: Method comparison bars P / R / F1 =====
    # Methods: CheckM2, Evo2 CS Method C, Evo2 WS, (DNABERT-S if available)
    methods = []
    # CheckM2
    pred = val.checkm2_contamination > 5
    y = val.true_chimera.astype(bool)
    tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
    fn = int((~pred & y).sum())
    p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
    f1 = 2*p*r/(p+r) if p+r else 0
    methods.append(("CheckM2", p, r, f1, tp, fp))
    # Evo2 CS
    ec = pd.read_csv(RESULTS / "chimera_embedding_bins.tsv", sep="\t")
    methods.append(("Evo2 CS", 0.3418, 0.8438, 0.4865, 27, 52))  # from summary
    # Evo2 WS
    methods.append(("Evo2 WS", 0.4318, 0.5938, 0.5000, 19, 25))

    # DNABERT-S if available
    dnab_cs = Path(RESULTS / "dnaberts" / "dnaberts_chimera_cs_bins.tsv")
    dnab_ws = Path(RESULTS / "dnaberts" / "dnaberts_chimera_ws_bins.tsv")
    if dnab_cs.exists():
        for label, path in [("DNABERT-S CS", dnab_cs), ("DNABERT-S WS", dnab_ws)]:
            b = pd.read_csv(path, sep="\t")
            best = {"f1": 0}
            for thr in sorted(set(np.round(b.max_outlier_score.values, 4))):
                pred = b.max_outlier_score > thr
                y = b.true_chimera
                tp = int((pred & y).sum()); fp = int((pred & ~y).sum())
                fn = int((~pred & y).sum())
                p = tp/(tp+fp) if tp+fp else 0; r = tp/(tp+fn) if tp+fn else 0
                f1 = 2*p*r/(p+r) if p+r else 0
                if f1 > best["f1"]:
                    best = {"p": p, "r": r, "f1": f1, "tp": tp, "fp": fp}
            methods.append((label, best["p"], best["r"], best["f1"], best["tp"], best["fp"]))

    labs = [m[0] for m in methods]
    P = [m[1] for m in methods]; R = [m[2] for m in methods]; F = [m[3] for m in methods]
    x = np.arange(len(methods))
    w = 0.27
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(x - w, P, w, label="Precision", color="#1f77b4")
    ax.bar(x, R, w, label="Recall", color="#ff7f0e")
    ax.bar(x + w, F, w, label="F1", color="#2ca02c")
    ax.set_xticks(x); ax.set_xticklabels(labs, rotation=15, ha="right")
    ax.set_ylabel("Score")
    ax.set_title("Chimera detection methods compared (Fig 5)")
    ax.legend()
    ax.set_ylim(0, 1.0)
    # annotate
    for i, m in enumerate(methods):
        ax.text(i, 0.95, f"TP={m[4]}/FP={m[5]}", ha="center", fontsize=7.5)
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig5_method_comparison.png", bbox_inches="tight")
    plt.close(fig)
    print("Fig 5 done")

    print(f"\nAll figures in {FIG_DIR}")

if __name__ == "__main__":
    main()
