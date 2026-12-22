# MxScope figure reproduction (code + minimal inputs)

Clean, GitHub-sized package for regenerating the publication figures of
**MxScope: an AI-assisted platform for automated, self-auditing analysis of CosMx spatial
transcriptomics** (v1.0.0, publication revision). It contains the plotting code and the small
processed inputs — **no internal audit logs, no benchmark dumps, no manuscript/Word/PDF files
and no QA reports**.

## What is included

| Path | Purpose |
|---|---|
| `codex_manuscript/BiB/fig1.py` | Figure 1 |
| `codex_manuscript/BiB/draw.py`, `primitives.py`, `cards.py`, `render.py` | Figures 2–5 and Supplementary Figures S1–S6 |
| `codex_manuscript/BiB/TOC/render.py` | Graphical Abstract (`TOC/Graphical_TOC.*`, 50 × 60 mm) |
| `codex_manuscript/BiB/rebuild.py` | Runs the three generators and records opened inputs to `Inputs.csv` |
| `codex_manuscript/BiB/figdata/`, `TOC/data/` | Small figure-input CSVs (markers, pairs, gates, ledger extracts) |
| `benchmark_data/` | Small frozen evaluation summaries, phase-0 JSON summaries and per-run CSVs/PNGs required by the scripts |
| `platform/runs*` | Small processed result tables/PNGs required by the scripts |
| `INPUTS_MANIFEST.csv` | Every expected input with bytes, SHA-256 and whether it is included |
| `check_inputs.py` | Verifies included inputs and lists the missing large objects |

## Requirements

- Python 3.11+ (validated with the pinned set in `requirements.txt`: numpy, pandas,
  matplotlib, scipy, h5py, pillow; `pip install -r requirements.txt`).
- Arial installed and visible to Matplotlib.
- No network access or API key is required.

## Quick start

```bash
pip install -r requirements.txt
python check_inputs.py

# Works without the large objects:
python codex_manuscript/BiB/fig1.py
python codex_manuscript/BiB/TOC/render.py
```

Outputs are written to `codex_manuscript/BiB/figures/` and `codex_manuscript/BiB/TOC/`.

## Full 12-figure rebuild

Four processed `.h5ad` objects are too large for a regular git repository (~1.15 GB total;
GitHub rejects files >100 MB) and are **not** stored here. Obtain them from the full results
archive (Zenodo/OSF record linked in the manuscript Data and Code Availability) and place
them at:

| Expected path | Size | SHA-256 |
|---|---:|---|
| `benchmark_data/runs/cortex6k_full/annot/adata_annotated.h5ad` | 564,499,525 B | `66a8fd0b01b0feaed08e3c72534a150d613147d0dcb4bd1f4f837bfdbc191f97` |
| `benchmark_data/runs/cortex6k_full_r20/annot/adata_annotated.h5ad` | 564,430,259 B | `1c230ec28f3679fe060345c7168b6ceadfe34036a82e2316246dfe81166d85fe` |
| `benchmark_data/runs/cortex6k_p10_r08b/annot/adata_annotated.h5ad` | 11,082,869 B | `fd260880861a2e93ced78edaa960e30dab2c2851ce2458565159c857d300d17a` |
| `benchmark_data/runs/cortex6k_p10_r15i/annot/adata_annotated.h5ad` | 11,089,141 B | `5ee81767c791775229dc65f900a5ec70a91668880a6f9d6e65ddaaafc55966d8` |

Then run:

```bash
python codex_manuscript/BiB/rebuild.py
python check_inputs.py
```

`rebuild.py` regenerates Figures 1–5, Supplementary Figures S1–S6 and the Graphical Abstract
as PNG/PDF/SVG (plus TIFF for the Graphical Abstract) and writes the resolved input list to
`codex_manuscript/BiB/Inputs.csv`.

## Scope and licenses

- This is a **results-level figure reproduction** repository, not a rerun of CosMx decoding,
  segmentation, clustering or the language-model agent.
- Demo data are from public Zenodo records and Bruker CosMx open datasets; cite them as listed
  in the manuscript and release `DATA-SOURCES.md`.
- Code is GPL-3.0-or-later (see `LICENSE`). Figures and data retain the terms of their
  original sources.
