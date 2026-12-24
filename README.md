# MxScope-paper: figure reproduction (code + minimal inputs)

Clean, GitHub-sized package for regenerating the publication figures of
**MxScope: an AI-assisted platform for automated, self-auditing analysis of CosMx spatial
transcriptomics** (v1.0.0, Briefings in Bioinformatics final version). It contains the
plotting code and the small processed inputs — **no internal audit logs, no benchmark dumps,
no manuscript/Word/PDF files and no QA reports**.

## What is included

| Path | Purpose |
|---|---|
| `analysis/publication/fig1.py` | Figure 1 |
| `analysis/publication/draw.py`, `primitives.py`, `cards.py`, `render.py` | Figures 2 and 5 and Supplementary Figures S1–S6 |
| `analysis/publication/Figure3/` | BiB final Figure 3 generator (`render.py`), its small fixed `figdata/` inputs and `gap.json` |
| `analysis/publication/Figure4/` | BiB final Figure 4 A–I generator (`render.py`), six fixed `figdata/` inputs and threshold/spatial-bin CSV summaries |
| `analysis/publication/GA/` | BiB Graphical Abstract generator (`render.py` + `data/`; outputs `graphical_abstract.{pdf,png,svg,tif}`) |
| `analysis/publication/rebuild.py` | Runs all generators and records opened inputs to `Inputs.csv` |
| `analysis/publication/figdata/`, `Figure3/figdata/`, `Figure4/figdata/`, `GA/data/` | Small figure-input CSVs/JSON (markers, pairs, gates, ledger extracts) |
| `benchmark_data/` | Small saved evaluation summaries, phase-0 JSON summaries and per-run CSVs/PNGs required by the scripts |
| `platform/runs*` | Small processed result tables/PNGs required by the scripts |
| `INPUTS_MANIFEST.csv` | Every expected input with bytes, SHA-256 and whether it is included |
| `check_inputs.py` | Verifies included inputs and lists the missing large objects |

## Datasets covered

The manuscript analyses **five public CosMx datasets** (6K human cortex, WTX human breast with
protein, D4 mouse colon, Lung5_Rep1 1K lung and LN-6K human lymph node), two kidney-tumour
samples (naturally degraded examples), and saved agent-evaluation records. The repository
covers all of them. WTX is not missing: its figure inputs are shipped as small fixed tables;
only four large processed `.h5ad` objects from the 6K cortex dataset are omitted because of
GitHub file-size limits (see "Full 12-figure rebuild" below).

| Dataset | Shown in | How it is represented here |
|---|---|---|
| 6K human cortex (392 FOVs, 188,686 input cells) | Fig 2A,C,D; Fig 3A,B,E; Fig 4C–I; Fig S5 | `analysis/publication/Figure4/figdata/` (six fixed Figure 4 summary inputs), summary fields in `gapfill_20261219.json`, and the cortex `.h5ad` objects to supply separately |
| WTX human breast + protein (108 FOVs, 152,451 cells) | Fig 1B; Fig 3A,C,D; Fig 4A,B; Graphical Abstract; Fig S3 (protein); Fig S4 (paired) | `analysis/publication/Figure3/figdata/fig3_wtx_spatial_markers.csv` (FOV 132/133 cells), `fig3_wtx_rna_protein_pairs.csv` (22 RNA–protein pairs), `platform/runs_protein/**`, `platform/runs_joint/**`, `gapfill_20261219.json` |
| LN-6K human lymph node (40 FOVs, 184,994 cells) | Fig 2A,B; Fig 3A,B; Fig 4A,B,D; Fig S1 | `platform/runs/lymph_node_6k_full/**`, `fig2_gate_matrix.csv`, `table1_datasets.csv` |
| D4 mouse colon (10 samples, 133,327 cells) | Fig 3A; Fig 4A,B; Fig S2M | `table1_datasets.csv`, `gapfill_20261219.json`, `benchmark_data/runs/d4_mc3_P1/**` |
| Lung5_Rep1 1K lung (30 FOVs, 100,292 cells) | Fig 3A; Fig 4A,B | `table1_datasets.csv`, `gapfill_20261219.json` |
| Kidney-tumour samples (2) | Fig 2A; Fig S5D,E | `fig2_gate_matrix.csv`, `benchmark_data/phase0/f5_negative_control_injection.json` |
| Agent task sets (development, Chinese, English, independent English) | Fig 5; Fig S6 | `benchmark_data/agent/**`, `benchmark_data/agent_en/**`, `benchmark_data/agent_independent_en/**` |

`fig1.py` (Fig 1B) reads the WTX marker table under `analysis/publication/figdata/`; the
BiB Figure 3/Figure 4/Graphical Abstract generators (`analysis/publication/Figure3/render.py`,
`Figure4/render.py`, `GA/render.py`) are self-contained and read their own fixed inputs.
`draw.py` (Fig 2, 5) reads the small tables plus processed benchmark/platform outputs; the
Supplementary Figures S1–S6 are replotted from the `platform/runs*` and `benchmark_data/`
outputs listed in `Panel_sources.csv`.

Scoring evaluates the specified facts and actions; response language was not scored separately.
Archived task wording and results from before the natural-language prompt update are under
`benchmark_data/_archive/agent_pre_humanized_20261223/`.

## Requirements

- Python 3.11+ (validated with the pinned set in `requirements.txt`: numpy 2.5.5, pandas
  3.1.2, matplotlib 3.11.2, scipy 1.18.1, h5py 3.16.0, pymupdf 2.2, pillow 13.0.0;
  `pip install -r requirements.txt`).
- Arial installed and visible to Matplotlib.
- No network access or API key is required.

## Quick start

```bash
pip install -r requirements.txt
python check_inputs.py

# Works without the large objects:
python analysis/publication/fig1.py
python analysis/publication/Figure3/render.py
python analysis/publication/Figure4/render.py
python analysis/publication/GA/render.py
```

Outputs are written to `analysis/publication/figures/` (Figures 1, 2, 5, S1–S6),
`analysis/publication/Figure3/figures/`, `analysis/publication/Figure4/figures/` and
`analysis/publication/GA/`.

## Full 12-figure rebuild

Four processed `.h5ad` objects are too large for a regular git repository (~1.15 GB total;
GitHub rejects files >100 MB) and are **not** stored here. They are the `annot` stage outputs
of the MxScope v1.0.0 pipeline on the public Bruker CosMx **Human Frontal Cortex FFPE 6K**
dataset (6,278 genes + 344 controls; 392 FOVs, 188,686 input cells). How to regenerate them:

1. Install MxScope v1.0.0 (installer or source release) and register the 6K cortex folder
   (`S3_exprMat_file.csv.gz`, `S3_metadata_file.csv.gz`, `S3_fov_positions_file.csv.gz`);
   `segmentation.mode = provided`, `integration.enabled = false`.
2. Create the four runs below and execute `ingest → reader → qc → cluster → annotate`
   (`code/cosmx_annotate.py` writes `annot/adata_annotated.h5ad` at the end of annotation).
3. Copy each `annot/adata_annotated.h5ad` to the matching expected path under
   `benchmark_data/runs/<run>/annot/`; `python check_inputs.py` then verifies size and SHA-256.

| Run | Data | QC (`min_counts` / `min_genes` / `max_pct_ctrl`) | `cluster.resolution` | `n_hvg` / `n_pcs` | Retained cells |
|---|---|---|---:|---:|---:|
| `cortex6k_full` | 6K cortex, all 392 FOVs | 100 / 20 / 5.0 | 1.5 | 2000 / 30 | 178,531 |
| `cortex6k_full_r20` | 6K cortex, all 392 FOVs | 100 / 20 / 5.0 | 2.0 | 2000 / 30 | 178,531 |
| `cortex6k_p10_r08b` | 6K cortex, 10-FOV subset | 100 / 20 / 5.0 | 0.8 | 2000 / 30 | 5,757 |
| `cortex6k_p10_r15i` | 6K cortex, 10-FOV subset | 100 / 20 / 5.0 | 1.5 | 2000 / 30 | 5,757 |

All runs use `random_seed = 0`, annotation by marker scoring with CellTypist transfer and
adjudication defaults (`species = human`, `tissue = brain`). `draw.py` reads the
`cortex6k_full_r20` object for Figure 2C,D; `cards.py` via `render.py` reads the two 10-FOV
objects (same 5,757 cells at resolutions 1.5 and 0.8) for Supplementary Figure S5. Figure 3,
Figure 4 A–I and the Graphical Abstract are generated from the fixed small tables under
`analysis/publication/Figure3/`, `Figure4/` and `GA/` and do not require any `.h5ad` object.
Place the four objects at the following paths (the original sizes and checksums are listed for
verification):

| Expected path | Size | SHA-256 |
|---|---:|---|
| `benchmark_data/runs/cortex6k_full/annot/adata_annotated.h5ad` | 564,499,525 B | `66a8fd0b01b0feaed08e3c72534a150d613147d0dcb4bd1f4f837bfdbc191f97` |
| `benchmark_data/runs/cortex6k_full_r20/annot/adata_annotated.h5ad` | 564,430,259 B | `1c230ec28f3679fe060345c7168b6ceadfe34036a82e2316246dfe81166d85fe` |
| `benchmark_data/runs/cortex6k_p10_r08b/annot/adata_annotated.h5ad` | 11,082,869 B | `fd260880861a2e93ced78edaa960e30dab2c2851ce2458565159c857d300d17a` |
| `benchmark_data/runs/cortex6k_p10_r15i/annot/adata_annotated.h5ad` | 11,089,141 B | `5ee81767c791775229dc65f900a5ec70a91668880a6f9d6e65ddaaafc55966d8` |

Then run:

```bash
python analysis/publication/rebuild.py
python check_inputs.py
```

`rebuild.py` regenerates Figures 1–5, Supplementary Figures S1–S6 and the Graphical Abstract
as PNG/PDF/SVG (plus TIFF for the Graphical Abstract) and writes the resolved input list to
`analysis/publication/Inputs.csv`. It resets Matplotlib rcParams before each generator so
panel scripts see the same state as standalone runs.

## Scope and licenses

- This is a **results-level figure reproduction** repository, not a rerun of CosMx decoding,
  segmentation, clustering or the language-model agent.
- Demo data are public datasets listed in the manuscript and release `DATA-SOURCES.md`; cite them
  accordingly.
- Code is GPL-3.0-or-later (see `LICENSE`). Figures and data retain the terms of their
  original sources.
