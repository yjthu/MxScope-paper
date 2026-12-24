# MxScope graphical abstract for Briefings in Bioinformatics

Use graphical_abstract.pdf as the standalone vector file or graphical_abstract.tif for a 600 dpi export. The 800 × 320 pt landscape canvas has a 5:2 ratio. Arial labels range from 12 to 16 pt. The SVG retains text for editing. To regenerate, run python render.py with Arial installed and matplotlib, numpy, pandas, Pillow and PyMuPDF available.

The full map shows breast WTX FOV 132. Purple marks epithelial cells, orange marks Myeloid, Plasma and T_NK, and grey marks remaining labels. Two maps show the same central 230 µm square. Both use the existing Figure 3 spatial data (rna_panck, prot_panck). Each scale spans zero to the 98th percentile of that field. The PanCK correlation is computed across the entire paired dataset, not the displayed field. Its RNA counterpart uses KRT8, KRT18, KRT19, KRT5, KRT6A and KRT14. The report icon summarises recorded checks and is not a screenshot.

Alt text

MxScope maps cell types and compares RNA and protein signals in matched cells. The breast WTX example shows a keratin RNA score and PanCK protein in field 132. Across 152,451 paired cells, Spearman correlation was 0.607. Stability passed, but an area warning in 20.4% of fields led to a report with caveats. Proposed changes require user confirmation before reanalysis.
