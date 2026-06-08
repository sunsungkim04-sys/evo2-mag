#!/usr/bin/env python3
"""F6: Check MHETase Ser-Asp-His catalytic triad conservation.
I. sakaiensis MHETase (A0A0K8P8E7) has catalytic triad at:
  Ser225, Asp492, His528 (from UniProt annotations, 1-indexed in mature)
We'll align PB-02 MHETase copy1/copy2 to I. sakaiensis and inspect conservation.
"""
import os, sys, subprocess
from pathlib import Path

BLAST = Path.home() / "PB-02-genome-report/dnaberts_analysis/blast"
OUT = Path.home() / "PB-02-genome-report/dnaberts_analysis/triad"
OUT.mkdir(parents=True, exist_ok=True)

sys.stdout.reconfigure(line_buffering=True)

# Combine PB-02 MHETase x2 + I. sakaiensis reference
combo_fa = OUT / "mhetase_all.faa"
with open(combo_fa, "w") as f:
    for p in [BLAST / "pb02_mhetase.faa", BLAST / "isak_mhetase.faa"]:
        f.write(open(p).read())
print(f"Wrote {combo_fa}")

# Try MAFFT
print("\nRunning MAFFT alignment...")
mafft_out = OUT / "mhetase_msa.faa"
result = subprocess.run(
    ["bash", "-c",
     "source ~/miniforge3/etc/profile.d/conda.sh && conda activate mmlong2 && "
     f"mafft --auto --quiet {combo_fa} > {mafft_out}"],
    capture_output=True, text=True
)
print("MAFFT stderr:", result.stderr[-300:] if result.stderr else "(none)")

# Inspect catalytic triad columns
from Bio import SeqIO, AlignIO
aln = AlignIO.read(mafft_out, "fasta")
print(f"\nAlignment: {len(aln)} seqs × {aln.get_alignment_length()} cols")
for rec in aln:
    print(f"  {rec.id}: length={len(str(rec.seq).replace('-',''))}")

# Find I. sakaiensis MHETase row
isak_rec = None
for r in aln:
    if "MHETH" in r.id or "A0A0K8P8E7" in r.id or "PISS1" in r.id:
        isak_rec = r; break
if isak_rec is None:
    print("WARN: couldn't identify I. sakaiensis in alignment")
    isak_rec = aln[-1]
print(f"\nI. sakaiensis: {isak_rec.id}")

# Known catalytic residues for I. sakaiensis MHETase (MhetH): Ser225, Asp492, His528
# Reference: Palm et al 2019 Nat Commun; Yoshida 2016; PDB 6QZ1, 6QZ2
# In full-length (with signal peptide), the residues are: Ser225, Asp492, His528
# Let's map these to alignment columns
from Bio import SeqIO as _S
isak_orig = next(_S.parse(BLAST / "isak_mhetase.faa", "fasta"))
isak_seq = str(isak_orig.seq)
print(f"\nI. sakaiensis length: {len(isak_seq)}")
# Catalytic triad 1-indexed
triad_pos = {"Ser225": 225, "Asp492": 492, "His528": 528}
# Check the residue at those positions in reference
for name, pos in triad_pos.items():
    if pos <= len(isak_seq):
        print(f"  {name} in ref seq: position {pos} = '{isak_seq[pos-1]}'")

# Map ref positions to alignment columns
isak_aln = str(isak_rec.seq)
ref_to_col = {}
r = 0
for col, c in enumerate(isak_aln):
    if c != "-":
        r += 1
        ref_to_col[r] = col

# For each PB-02 copy, check residue at triad column
pb02_copies = [r for r in aln if r.id.startswith("GAHGIHAL")]
print(f"\nPB-02 copies in alignment: {[r.id for r in pb02_copies]}")

print(f"\n=== Catalytic triad conservation ===")
print(f"{'Position':<12}{'I.sak ref':<12}{'PB-02 copy1':<14}{'PB-02 copy2':<14}{'Column':<8}")
for name, pos in triad_pos.items():
    if pos not in ref_to_col:
        print(f"  {name}: ref position {pos} not in alignment"); continue
    col = ref_to_col[pos]
    ref_c = isak_aln[col]
    copies_c = [str(r.seq)[col] for r in pb02_copies]
    print(f"{name:<12}{ref_c:<12}{copies_c[0] if copies_c else '-':<14}{copies_c[1] if len(copies_c)>1 else '-':<14}{col:<8}")

# Also find the canonical alpha/beta hydrolase G-X-S-X-G motif (serine nucleophile)
# Search around Ser in each sequence
print(f"\n=== GXSXG motif (alpha/beta hydrolase nucleophile elbow) ===")
import re
for rec in list(pb02_copies) + [isak_rec]:
    raw = str(rec.seq).replace("-", "")
    matches = re.finditer(r"G.S.G", raw)
    for m in matches:
        print(f"  {rec.id}: position {m.start()+1}-{m.end()}: {m.group()}")
