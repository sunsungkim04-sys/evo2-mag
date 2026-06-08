#!/usr/bin/env python3
"""F2: Synteny visualization of PB-02 MHETase region vs references.
Steps:
  1. Extract PB-02 proteins in contig_3:1,050,000-1,080,000
  2. BLAST vs each reference's full proteome
  3. Plot synteny with matplotlib
"""
import os, sys, subprocess, time
import pandas as pd
from pathlib import Path
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow

PB02 = Path.home() / "PB-02-genome-report"
OUT = PB02 / "dnaberts_analysis" / "synteny"
OUT.mkdir(parents=True, exist_ok=True)
BLAST_DIR = PB02 / "dnaberts_analysis" / "blast"

sys.stdout.reconfigure(line_buffering=True)

# Region of interest (on PB-02 contig_3)
REGION_CONTIG = "contig_3"
REGION_START = 1050000
REGION_END = 1080000

# PB-02 Prokka outputs
prokka_dir = PB02 / "results/prokka"
pb02_faa = prokka_dir / "PB-02/PB-02.faa"
pb02_gff = prokka_dir / "PB-02/PB-02.gff"

# 1. Parse PB-02 GFF for the region
print("Parsing PB-02 region CDS...", flush=True)
pb02_genes = []
for line in open(pb02_gff):
    line = line.rstrip()
    if line.startswith("##FASTA"): break
    if not line or line.startswith("#") or "\tCDS\t" not in line: continue
    parts = line.split("\t")
    if parts[0] != REGION_CONTIG: continue
    start, end = int(parts[3]), int(parts[4])
    if end < REGION_START or start > REGION_END: continue
    attrs = parts[8]
    locus = ""
    product = "hypothetical"
    for a in attrs.split(";"):
        if a.startswith("locus_tag="): locus = a[10:]
        elif a.startswith("product="): product = a[8:]
    pb02_genes.append({
        "locus_tag": locus,
        "start": start, "end": end,
        "strand": parts[6],
        "product": product,
    })
print(f"  PB-02 region CDS: {len(pb02_genes)}")

# Extract PB-02 proteins for this region
from Bio import SeqIO
pb02_region_proteins = []
locus_set = {g["locus_tag"] for g in pb02_genes}
for r in SeqIO.parse(str(pb02_faa), "fasta"):
    if r.id in locus_set:
        pb02_region_proteins.append(r)
query_fa = OUT / "pb02_region.faa"
SeqIO.write(pb02_region_proteins, str(query_fa), "fasta")
print(f"  Saved {len(pb02_region_proteins)} PB-02 query proteins → {query_fa}", flush=True)

# 2. BLAST each reference full proteome
refs = ["C_pinatubonensis_LMG23994", "C_necator_ATCC43291", "C_nantongensis_X1"]
# BLAST queries → per-reference proteomes; build db from ref .faa
os.chdir(str(OUT))
subprocess.run(["bash", "-c",
    "source ~/miniforge3/etc/profile.d/conda.sh && conda activate mmlong2 && "
    "echo ok"], check=True)

best_hits = defaultdict(dict)  # {ref: {query_locus: (hit_locus, hit_contig, hit_start, hit_end, pident, bitscore)}}

for ref in refs:
    ref_faa = prokka_dir / ref / f"{ref}.faa"
    ref_gff = prokka_dir / ref / f"{ref}.gff"
    if not ref_faa.exists():
        print(f"  MISSING: {ref_faa}", flush=True); continue
    db_name = str(OUT / f"{ref}_db")
    tsv_out = str(OUT / f"{ref}_blast.tsv")
    print(f"BLASTing {ref}...", flush=True)
    subprocess.run(["bash", "-c",
        f"source ~/miniforge3/etc/profile.d/conda.sh && conda activate mmlong2 && "
        f"makeblastdb -in {ref_faa} -dbtype prot -out {db_name} 2>/dev/null && "
        f"blastp -query {query_fa} -db {db_name} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' "
        f"-evalue 1e-5 -max_target_seqs 3 -num_threads 8 -out {tsv_out}"],
        check=True)

    # Best hit per query
    best = {}
    if os.path.getsize(tsv_out) > 0:
        for line in open(tsv_out):
            parts = line.rstrip().split("\t")
            q, s, pident = parts[0], parts[1], float(parts[2])
            bs = float(parts[11])
            if q not in best or bs > best[q][1]:
                best[q] = (s, bs, pident)

    # Parse ref GFF to get hit positions
    ref_loci = {}
    for line in open(ref_gff):
        line = line.rstrip()
        if line.startswith("##FASTA"): break
        if "\tCDS\t" not in line: continue
        parts = line.split("\t")
        if len(parts) < 9: continue
        locus = ""
        for a in parts[8].split(";"):
            if a.startswith("locus_tag="): locus = a[10:]
        if locus:
            ref_loci[locus] = (parts[0], int(parts[3]), int(parts[4]), parts[6])

    for q, (s, bs, pident) in best.items():
        if s in ref_loci:
            c, st, en, strand = ref_loci[s]
            best_hits[ref][q] = {
                "hit_locus": s, "hit_contig": c,
                "hit_start": st, "hit_end": en, "hit_strand": strand,
                "pident": pident, "bitscore": bs,
            }
    print(f"  {ref}: best hits = {len(best_hits[ref])}", flush=True)

# 3. Save merged table
rows = []
for g in pb02_genes:
    row = {
        "pb02_locus": g["locus_tag"],
        "pb02_start": g["start"], "pb02_end": g["end"],
        "pb02_strand": g["strand"],
        "pb02_product": g["product"],
    }
    for ref in refs:
        h = best_hits[ref].get(g["locus_tag"], {})
        row[f"{ref}_pident"] = h.get("pident", None)
        row[f"{ref}_hit"] = h.get("hit_locus", None)
        row[f"{ref}_contig"] = h.get("hit_contig", None)
        row[f"{ref}_start"] = h.get("hit_start", None)
    rows.append(row)
syn_df = pd.DataFrame(rows)
syn_df.to_csv(OUT / "synteny_table.tsv", sep="\t", index=False)
print(f"\nSaved synteny_table.tsv — shape {syn_df.shape}", flush=True)

# 4. Plot
fig, axes = plt.subplots(4, 1, figsize=(14, 7), sharex=False)

def draw_gene(ax, start, end, strand, y=0, color="#1f77b4", label="", height=0.4):
    if strand == "+":
        patch = FancyArrow(start, y, end - start, 0, width=height, head_width=height,
                            head_length=min(300, (end-start)*0.3), length_includes_head=True,
                            color=color, ec="black", lw=0.3)
    else:
        patch = FancyArrow(end, y, start - end, 0, width=height, head_width=height,
                            head_length=min(300, (end-start)*0.3), length_includes_head=True,
                            color=color, ec="black", lw=0.3)
    ax.add_patch(patch)
    if label:
        mid = (start + end) / 2
        ax.text(mid, y + 0.35, label, ha="center", va="bottom", fontsize=6.5, rotation=90)

# Colors by function
def gene_color(product):
    p = product.lower()
    if "terephthalate" in p or "mhet" in p: return "#d62728"  # red
    if "transposase" in p or "is" in p.split()[0:3][0][:3].lower(): return "#9467bd"  # purple
    if any(k in p for k in ["hydrolase", "esterase", "lipase", "cutinase"]): return "#ff7f0e"  # orange
    if any(k in p for k in ["nitrobenzoate", "aromatic", "nicotin", "cinnam", "benzyl"]): return "#2ca02c"  # green
    return "#1f77b4"  # blue default

# Panel 0: PB-02
ax = axes[0]
for g in pb02_genes:
    c = gene_color(g["product"])
    lbl = g["product"][:30] if g["product"] != "hypothetical protein" else ""
    if "terephthalate" in g["product"].lower():
        lbl = "MHETase"
    draw_gene(ax, g["start"], g["end"], g["strand"], y=0, color=c, label=lbl)
ax.set_xlim(REGION_START, REGION_END)
ax.set_ylim(-1, 2)
ax.set_title(f"PB-02 contig_3 : {REGION_START//1000}-{REGION_END//1000} kb (MHETase tandem cluster)")
ax.set_yticks([])

# Panels 1-3: each reference, show hits
for idx, ref in enumerate(refs, start=1):
    ax = axes[idx]
    if not best_hits[ref]:
        ax.set_title(f"{ref} — no BLAST hits")
        ax.set_yticks([])
        continue

    # Determine target region by aggregating hits
    hits = [(best_hits[ref][q], q) for q in best_hits[ref]]
    if not hits:
        continue
    # Pick dominant contig (mode of hit_contig)
    contigs = [h[0]["hit_contig"] for h in hits]
    mode_c = max(set(contigs), key=contigs.count)
    subset = [h for h in hits if h[0]["hit_contig"] == mode_c]
    starts = [h[0]["hit_start"] for h in subset]
    if not starts:
        ax.set_title(f"{ref} — hits scattered across contigs"); continue
    ref_region_start = min(starts) - 2000
    ref_region_end = max([h[0]["hit_end"] for h in subset]) + 2000

    for h, q in subset:
        pb02_g = next(g for g in pb02_genes if g["locus_tag"] == q)
        c = gene_color(pb02_g["product"])
        lbl = ""
        if "terephthalate" in pb02_g["product"].lower(): lbl = f"MHETase ({h['pident']:.0f}%)"
        draw_gene(ax, h["hit_start"], h["hit_end"], h["hit_strand"], y=0, color=c, label=lbl)
    ax.set_xlim(ref_region_start, ref_region_end)
    ax.set_ylim(-1, 2)
    ax.set_title(f"{ref} — {mode_c}: {ref_region_start//1000}-{ref_region_end//1000} kb (n={len(subset)} hits)")
    ax.set_yticks([])

plt.tight_layout()
fig.savefig(OUT / "synteny.png", bbox_inches="tight", dpi=200)
plt.close(fig)
print(f"\nSynteny figure → {OUT}/synteny.png", flush=True)
