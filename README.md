# evo2-mag

Benchmarking DNA foundation models (Evo 2, 7B vs DNABERT-S, 117M) for **chimera detection in long-read metagenome-assembled genomes (MAGs)**, with a cross-architecture ensemble. Companion code for the manuscript *"Cross-architecture ensembling of DNA foundation models enables robust chimera detection in long-read metagenomic bins"* (target: NAR Genomics and Bioinformatics).

## Key result

On 131 CAMI2 Nanopore MAGs (32 true chimeras), a union ensemble of Evo 2 and DNABERT-S embedding-distance scores reaches **F1 0.655 / precision 0.73** (7 false positives, −86% vs Evo 2 alone). A 117M contrastive model (DNABERT-S, F1 0.613) outperforms a 7B autoregressive model (Evo 2, F1 0.487) — **training objective matters more than parameter scale**. See `manuscript/AUDIT-canonical-numbers.md` for the locked numbers.

## Pipeline

```
CAMI2 Nanopore reads
  └─ mmlong2 (v1.2.1)  → 131 baseline MAGs            [scripts/run_*.sh, make_gold_standard.sh]
  └─ Evo 2 7B embeddings (RunPod H100, 4096d)         [scripts/run_embed.py]
  └─ DNABERT-S embeddings (CPU, 768d)                 [scripts/run_embed_dnaberts.py]
  └─ Method C embedding-distance chimera scoring      [scripts/chimera_embedding_dist.py]
  └─ FP diagnosis + ensemble + figures                [scripts/fp_analysis/*]  ⚠ see note
  └─ Gold-standard validation (P/R/F1)                [scripts/validate_chimera.py]
```

## Repository layout

- `scripts/` — working pipeline scripts (this is where the real code lives)
  - `run_embed.py` / `run_embed_dnaberts.py` — embedding extraction
  - `run_cluster*.py` — HDBSCAN binning variants (ablation)
  - `run_perplexity.py` — sliding-window perplexity (supplementary negative result)
  - `chimera_embedding_dist.py`, `chimera_junction.py`, `chimera_combine.py` — chimera scoring
  - `validate_chimera.py` — CAMI2 gold-standard P/R/F1
  - `make_fig1_overview.py` — Fig 1 schematic
  - `fp_analysis/` — **false-positive diagnosis + ensemble + Fig 2–7 generation** ⚠ *currently on lab101 (`~/evo2-mag/scripts/fp_analysis/`); must be committed here before submission for the code-availability statement to hold.*
- `src/evo2_mag/` — planned library API (stubs; not yet implemented)
- `figures/` — fig1–7 PNGs
- `notes/` — analysis logs (Korean), `CLAUDE.md` context

## Reproduce the main figures

> Prereq: `contig_embeddings.npz` (Evo 2, 546 MB) + DNABERT-S embeddings + `bin_metadata_merged.tsv` (to be deposited on Zenodo). Until then they live on lab101 `~/results/`.

```bash
pip install -e .                       # numpy, pandas, hdbscan, biopython
pip install scikit-learn matplotlib    # for ensemble + figures
# Fig 1 (schematic, self-contained):
python scripts/make_fig1_overview.py
# Fig 2–7 (require embeddings + metadata):
python scripts/fp_analysis/06_all_hypotheses.py        # Fig 2 (Mash), Fig 3 (GC×cov)
python scripts/fp_analysis/07_hb_he_integrate.py       # Fig 4 (taxa)
python scripts/fp_analysis/ensemble_two_models.py      # method comparison
python scripts/fp_analysis/task_c2_ensemble_figures.py # Fig 5, 6, 7
```

## Data

- **Raw CAMI2 Nanopore** (21 samples): https://data.cami-challenge.org/participate (2020-01-23 release)
- **Evo 2 checkpoint**: HuggingFace `arcinstitute/evo2_7b`
- **DNABERT-S checkpoint**: HuggingFace `zhihan1996/DNABERT-S`
- **Processed embeddings / TSVs**: to be deposited on Zenodo upon publication (DOI TBD)

## Compute

- mmlong2, clustering, DNABERT-S, validation: lab101 / PC101 (72 cores, 755 GB RAM, no GPU)
- Evo 2 7B inference: RunPod H100 SXM 80 GB (~27 h, ~$46)

## Citation

Manuscript in preparation. Contact: sunsungkim04@gmail.com
