# BrainSTEM NEWS

## v0.2.0-patched (2026-07-23)

Compatibility patches applied on top of the v0.2.0 release to fix
runtime errors under R 4.6.x / Seurat 5 / data.table >= 1.15.

### Bug fixes

**`R/mapToWB.r` — empty non-neural subset crash**
- `mapToWB()` crashed with `"replacement has 1 row, data has 0"` when
  the query contained *only* neural cells (e.g. a midbrain culture or a
  synthetic query built from the midbrain atlas), because the code
  unconditionally assigned `"nonNeural"` to an empty zero-row data frame.
- Fixed by guarding the non-neural metadata assignment with
  `if (nrow(tmpMeta.nn) > 0)`.

**`R/getMBstats.r` — marker CSV column mismatch (data.table >= 1.15)**
- `getMBstats()` crashed with
  `"Can't assign 2 names to a 3-column data.table"` when reading
  `celltypeMarkers.csv`. The CSV ships with four columns
  (`V1`, `cluster`, `gene`, `avg_log2FC`), but `clusterProfiler::GSEA()`
  requires a two-column `TERM2GENE` argument (`term`, `gene`).
  The original code only deleted `V1`, leaving three columns.
- Fixed by selecting only `cluster` and `gene` before passing to GSEA:
  `markers <- markers[, c("cluster", "gene")]`.

### New files

**`install_brainstem.sh`**
- Shell script that automates the full setup on macOS (arm64 / Apple
  Silicon) with Homebrew: installs R, system libraries, all R package
  dependencies (CRAN + Bioconductor via BiocManager), BrainSTEM from
  local source, and downloads the reference atlases from Zenodo.
- Usage: `zsh install_brainstem.sh` (mini atlases, default) or
  `zsh install_brainstem.sh --full-atlas` (full atlases, multi-GB).
- Idempotent: re-running skips already-installed packages and
  already-downloaded atlas files.

**`verify_mapping.R`**
- Round-trip integration test. Builds a stratified synthetic query
  (~255 cells, up to 15 per cell type) from the mini midbrain atlas,
  strips cell-type labels, and runs the full
  `mapToWB → mapToMB → getWBstats → getMBstats` pipeline.
- Reports WB assignment rate, midbrain prediction rate, per-cell-type
  label-recovery accuracy, ventral score distribution, and writes
  `wbStats.csv`, `mbStats.csv`, `cell_predictions.csv`,
  `per_celltype_accuracy.csv`, and `mbStats_heatmap.pdf` to
  `verify_output/`.
- Verified results (mini atlas, macOS arm64, R 4.6.1):
  - WB assigned: 83% (212/255)
  - Predicted midbrain: 65% (165/255)
  - MB cell-type accuracy: **89.1%** (147/165) — consistent with the
    paper's benchmarked range of 88.7–99.3% for mini vs. full atlas.
  - Ventral score: mean 0.589, SD 0.376

### Notes
- The `devtools::install()` call in older scripts used
  `upgrade = "never"` (deprecated in devtools 2.5.2); updated to
  `upgrade = FALSE`.
- `GetAssayData(slot = "data")` updated to `GetAssayData(layer = "data")`
  for SeuratObject >= 5.0.0 compatibility.
