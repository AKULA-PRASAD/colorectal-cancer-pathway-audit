# Analysis scripts for the composition-attribution QC paper

These are the exact scripts used to produce the figures and `table1.csv` in `paper/`.
They drive the two tools — `sigQC` 0.1.24 (archived CRAN release) and the repo's own
`pathway-audit` (`tools/pathway-audit`) — over all 50 MSigDB Hallmark signatures across nine
bulk cohorts and one single-cell cohort.

## Path caveat (read first)

Each script has a working-directory constant near the top (`HH = "..."` in Python,
`HH <- "..."` in R) pointing at the scratch directory where the analysis was run. **Set that
to your own working directory** before running; put the downloaded data and intermediate
`.pkl`/`.csv` files there. The scripts also expect the `pathway-audit` package importable from
`tools/pathway-audit/src` (adjust `REPO` likewise). Nothing else is hard-coded.

Reference data fetched at runtime (hosts must be reachable): GEO series matrices and single-cell
supplementary files (`ftp.ncbi.nlm.nih.gov`), TCGA-COAD via UCSC Xena (`tcga.xenahubs.net`),
ESTIMATE v1.0.13 (`download.r-forge.r-project.org`), MCP-counter marker panel, and `msigdbr`
7.5.1 (CRAN archive). sigQC 0.1.24 and its dependencies are installed from the CRAN archive.

## Pipeline order

**Shared setup**
- `export_hallmark.R` → `hallmark50.json` (installs `msigdbr` 7.5.1 from the archive, exports the
  50 Hallmark sets).
- `export_probe2symbol.R` → `probe2symbol.csv` (GPL570 probe→symbol map; GPL96/GPL23985 handled
  analogously).
- `collapse.py` — probe→gene median collapse (microarray).

**Fig 1 — single-signature head-to-head (GSE39582, EMT)**
- `run_pathway_audit.py` — real `audit()` on EMT.
- `run_sigqc.R` — real sigQC `make_all_plots` on EMT + 20 random size-matched controls.

**Fig 2 — CRC sweep (3 cohorts × 50 signatures)**
- `sweep_pathway_audit.py` → `sweep_pathway_audit.csv`.
- `sweep_sigqc.R <dataset>` → `sigqc_sweep_<ds>/radarchart_table/radarchart_table.txt`.
- `cross_tab.py` → `crosstab_merged.csv`; `sweep_figure.py` → Fig 2.

**Fig 3 — cross-tissue + RNA-seq (breast/lung/ovarian/gastric + TCGA-COAD)**
- `build_tissue.py <GSE> <tissue>` — download GEO matrix, collapse, log2, compute ESTIMATE+MCP
  composition (validated against the repo's precomputed CRC values at r ≥ 0.997).
- `sweep_pathway_audit_tissue.py`, `cross_tab_tissue.py`, `tissue_figure.py`.
- `rnaseq_result.py` — TCGA-COAD RNA-seq build + cross-tab + combined Fig 3.

**Fig 4 — single-cell ground truth (GSE132465, 63,689 cells)**
- `sc_pseudobulk.py` — per-patient pseudobulk + ground-truth cell-type fractions.
- `sc_percell.py` — per-cell signature scores by cell type.
- `sc_crosstab_figure.py` — pseudobulk cross-tab (true fractions) + Fig 4.

## Notes

- sigQC dataset names must be hyphen-free (e.g. `TCGACOAD`, not `TCGA-COAD`): sigQC's internal
  name handling breaks on hyphens.
- `sweep_sigqc.R` runs with `doNegativeControl=FALSE` for the sweeps (the random-control pass is
  used only in the single-signature head-to-head).
- GSE103479 is excluded from the head-to-head with cause (degenerate composition on the Almac
  Xcel FFPE array); see the manuscript.
