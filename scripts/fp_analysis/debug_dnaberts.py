#!/usr/bin/env python3
"""Debug: why did DNABERT-S return None for all PB-02 windows?"""
import sys, time
import torch
from pathlib import Path
from Bio import SeqIO

sys.stdout.reconfigure(line_buffering=True)

from transformers import AutoTokenizer, AutoModel
tokenizer = AutoTokenizer.from_pretrained("zhihan1996/DNABERT-S", trust_remote_code=True)
model = AutoModel.from_pretrained("zhihan1996/DNABERT-S", trust_remote_code=True)
model.eval()
print("Loaded", flush=True)

# Read first 30kb window of PB-02
fa = Path.home() / "PB-02-genome-report/results/prokka/PB-02/PB-02.fna"
for rec in SeqIO.parse(str(fa), "fasta"):
    seq = str(rec.seq).upper()[0:30000]
    print(f"Contig: {rec.id}, len of window: {len(seq)}", flush=True)
    break

print("Trying tokenize chunk 0-3000", flush=True)
try:
    chunk = seq[0:3000]
    inputs = tokenizer(chunk, return_tensors="pt", truncation=True, max_length=512)
    print(f"  inputs keys: {inputs.keys()}", flush=True)
    print(f"  input_ids shape: {inputs['input_ids'].shape}", flush=True)
    with torch.no_grad():
        out = model(**inputs)
    print(f"  output type: {type(out)}", flush=True)
    print(f"  last_hidden_state shape: {out.last_hidden_state.shape}", flush=True)
except Exception as e:
    import traceback
    traceback.print_exc()
    print(f"ERROR: {e}", flush=True)
