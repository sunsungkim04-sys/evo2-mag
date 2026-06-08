#!/usr/bin/env python3
"""A2: Does Evo2 sliding-window perplexity correlate with assembly errors?
Cross-reference 195,266 perplexity windows with mmlong2's errors-zero_cov.tsv."""
import pandas as pd
import numpy as np
from pathlib import Path
import re

RESULTS = Path.home() / "results"
OUT = RESULTS / "fp_analysis"

def sample_of(c):
    m = re.search(r"baseline_sample(\d+)", c)
    return int(m.group(1)) if m else -1

# Load perplexity windows
perp = pd.read_csv(RESULTS / "perplexity_windows.tsv", sep="\t")
print(f"Perplexity windows: {len(perp)}")
print(f"Columns: {list(perp.columns)}")
print(perp.head(3))

# Load mmlong2 curation errors
all_errors = []
for n in range(21):
    f = RESULTS / f"baseline_sample{n}" / "tmp" / "curation" / "errors-zero_cov.tsv"
    if not f.exists(): continue
    try:
        df = pd.read_csv(f, sep="\t")
        df["sample"] = n
        all_errors.append(df)
    except Exception as e:
        print(f"sample {n}: {e}")

errors = pd.concat(all_errors, ignore_index=True) if all_errors else pd.DataFrame()
print(f"\nErrors-zero_cov rows: {len(errors)}")
if len(errors):
    print(f"Columns: {list(errors.columns)}")
    print(errors.head(3))
