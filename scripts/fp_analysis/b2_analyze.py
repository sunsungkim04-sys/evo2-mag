#!/usr/bin/env python3
"""B2 analyze: find PB-02 windows that are embedding-distant from all references.
These are candidate PB-02-unique regions (potentially PBAT-degradation machinery)."""
import pickle
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics.pairwise import cosine_distances

PB02 = Path.home() / "PB-02-genome-report"
OUT = PB02 / "dnaberts_analysis"

# Load embeddings
with open(OUT / "genome_embeddings_v3.pkl", "rb") as f:
    all_genomes = pickle.load(f)

print(f"Genomes loaded: {list(all_genomes.keys())}")
for g, rows in all_genomes.items():
    print(f"  {g}: {len(rows)} windows")

# Stack all reference embeddings
ref_names = [g for g in all_genomes.keys() if g != "PB-02"]
ref_windows = []
for g in ref_names:
    for (contig, start, end, emb) in all_genomes[g]:
        ref_windows.append({"genome": g, "contig": contig, "start": start, "end": end, "emb": emb})
ref_emb = np.array([w["emb"] for w in ref_windows])
print(f"\nReference pool: {len(ref_windows)} windows across {len(ref_names)} genomes")

# For each PB-02 window, find min distance to ANY reference
pb02_rows = all_genomes.get("PB-02", [])
if not pb02_rows:
    print("No PB-02 data!")
    import sys; sys.exit()

pb02_emb = np.array([r[3] for r in pb02_rows])
print(f"PB-02: {len(pb02_rows)} windows × {pb02_emb.shape[1]}d")

# Cosine distances PB-02 → ref
dists = cosine_distances(pb02_emb, ref_emb)  # shape (n_pb02, n_ref)
min_dists = dists.min(axis=1)
nearest_ref_idx = dists.argmin(axis=1)

# Build results table
results = []
for i, (contig, start, end, _) in enumerate(pb02_rows):
    nearest = ref_windows[nearest_ref_idx[i]]
    results.append({
        "pb02_contig": contig,
        "pb02_start": start,
        "pb02_end": end,
        "min_dist_to_ref": min_dists[i],
        "nearest_ref_genome": nearest["genome"],
        "nearest_ref_contig": nearest["contig"],
        "nearest_ref_start": nearest["start"],
        "nearest_ref_end": nearest["end"],
    })
df = pd.DataFrame(results)
df.to_csv(OUT / "pb02_novelty_per_window.tsv", sep="\t", index=False)
print(f"\nWritten {OUT}/pb02_novelty_per_window.tsv")

# Distribution stats
print(f"\nMin-dist-to-ref distribution:")
print(f"  mean={min_dists.mean():.4f}")
print(f"  median={np.median(min_dists):.4f}")
print(f"  max={min_dists.max():.4f}")
print(f"  95th percentile={np.percentile(min_dists, 95):.4f}")

# Top-N PB-02 "novel" windows
threshold = np.percentile(min_dists, 90)
novel = df[df.min_dist_to_ref >= threshold].sort_values("min_dist_to_ref", ascending=False)
print(f"\nPB-02 windows with min_dist >= 90th percentile ({threshold:.4f}):")
print(f"  N = {len(novel)}")
print(novel[["pb02_contig", "pb02_start", "pb02_end", "min_dist_to_ref", "nearest_ref_genome"]].head(15).to_string(index=False))

# Find genes in novel windows from Prokka .gff (manual parsing only)
prokka_gff = PB02 / "results/prokka/PB-02/PB-02.gff"
if prokka_gff.exists():
    print(f"\nLoading Prokka GFF for gene intersection...")
    features = []
    for line in open(prokka_gff):
        line = line.rstrip()
        if line.startswith("##FASTA"): break
        if not line or line.startswith("#") or "\tCDS\t" not in line: continue
        parts = line.split("\t")
        if len(parts) < 9: continue
        contig = parts[0]; start = int(parts[3]); end = int(parts[4])
        strand = parts[6]; attrs = parts[8]
        features.append({
            "contig": contig,
            "start": start,
            "end": end,
            "strand": strand,
            "attributes": attrs,
        })
    print(f"CDS parsed: {len(features)}")

    # Build per-contig index of features for speed
    from collections import defaultdict
    by_contig = defaultdict(list)
    for f in features:
        by_contig[f["contig"]].append(f)

    # Find genes overlapping novel windows
    print(f"\nGenes in top PB-02 novelty windows (top 30):")
    novel_genes = []
    for _, row in novel.head(30).iterrows():
        for feat in by_contig.get(row.pb02_contig, []):
            if feat["end"] < row.pb02_start or feat["start"] > row.pb02_end: continue
            prod = "hypothetical"
            for attr in feat["attributes"].split(";"):
                if attr.startswith("product="):
                    prod = attr[len("product="):]; break
                elif attr.startswith("Name="):
                    prod = attr[len("Name="):]
            novel_genes.append({
                "pb02_window": f"{row.pb02_contig}:{row.pb02_start}-{row.pb02_end}",
                "min_dist": row.min_dist_to_ref,
                "nearest_ref": row.nearest_ref_genome,
                "gene_start": feat["start"], "gene_end": feat["end"],
                "strand": feat["strand"],
                "product": prod[:120],
            })
    if novel_genes:
        gdf = pd.DataFrame(novel_genes)
        gdf.to_csv(OUT / "pb02_novel_region_genes.tsv", sep="\t", index=False)
        print(f"Written {OUT}/pb02_novel_region_genes.tsv ({len(gdf)} genes)")
        # Top products summary
        print(f"\nTop gene products in novel regions:")
        print(gdf["product"].value_counts().head(20).to_string())
        print(f"\nNon-hypothetical genes in novel regions:")
        non_hyp = gdf[~gdf["product"].str.contains("hypothetical", case=False, na=False)]
        print(f"  N = {len(non_hyp)}")
        print(non_hyp[["pb02_window", "min_dist", "product"]].head(30).to_string(index=False))

print("\n=== DONE ===")
