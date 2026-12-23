# Figure 4 generator (A–I)

Self-contained regenerator for Figure 4 (170 × 236 mm, Arial, 600 dpi PNG/PDF/SVG).

```bash
python figure4.py    # writes figures/Figure4.{png,pdf,svg} and the small CSV summaries in this directory
```

`draw.py` calls this script through `runpy` and copies `figures/Figure4.*` into the publication
`figures/` directory, so the normal `rebuild.py` reproduces Figure 4 without any extra step.

## Contents

- `figure4.py`: plotting and assertions for panels A–I. Panels A–D replot stability summaries;
  E–H are post hoc descriptive views of the released 6K cortex data; panel I replots the
  existing threshold-specific reanalyses. The script asserts cell counts, exclusions and
  spatial-bin totals before saving.
- `figdata/`: frozen small inputs needed by `figure4.py` (`cortex_cells.csv.gz`,
  `vendor_qc.csv.gz`, `cortex_grid.csv`, `ln_grid.csv`, `qc_axis_raw_6k.json`,
  `stability.json`). No raw vendor matrix or `.h5ad` file is required for replotting.
- `H_thresholds.csv`: cumulative exclusions by vendor category at 50/100/130 counts.
- `H_vendor_rates.csv`: 100→130 incremental exclusions among vendor categories.
- `fixed_vs_rerun.csv`: fixed-label versus reanalysed composition at 100→130.
- `label_agreement.csv`: vendor-label agreement at 100 counts by count stratum.
- `vendor_flags.csv`: counts of public vendor QC flags (all released records).
- `G_spatial_bins.csv`: 400 µm bin-level baseline/excluded counts and rates.
- `source_manifest.csv` / `SHA256.txt`: provenance of source inputs and generated files.
- `extract.py`: source-project extractor for rebuilding `figdata/` from internal benchmark files;
  not needed for figure regeneration.

## Limits

Vendor labels and QC flags are used only as released annotations. The released metadata flagged no
cell and marked all 392 fields as passing; this does not define the vendor's original upstream
filtering rate, establish cell quality, or validate vendor labels as ground truth. Unknown (vendor)
and Unresolved (MxScope) are different categories. Panels E–H are post hoc descriptive analyses;
panel I shows existing threshold-specific reanalyses. None alters defaults, verdicts, prespecified
tasks or agent scores.

Code and layout were prepared with assistance from OpenAI Codex; the posted analysis and numerical checks are deterministic.
