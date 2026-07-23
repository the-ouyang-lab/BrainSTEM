# BrainSTEM — patched fork (v0.2.0-patched)

> **Upstream:** [the-ouyang-lab/BrainSTEM](https://github.com/the-ouyang-lab/BrainSTEM)
> (Xu & Ouyang, Duke-NUS Medical School)
>
> This fork applies three compatibility patches required to run the package
> under **R 4.6.x / Seurat 5 / data.table ≥ 1.15** and adds an automated
> macOS installer and a round-trip verification script.
> See [NEWS.md](NEWS.md) for the full patch record.

---

## What is BrainSTEM?

**BrainSTEM** (Brain **S**ingle-cell **T**wo-ti**E**r **M**apping) assesses the
transcriptional fidelity of stem-cell-derived midbrain cultures via scRNA-seq.
It projects a query dataset onto curated fetal brain reference atlases in two
successive tiers:

1. **Tier 1 — whole-brain mapping (`mapToWB`)**: classifies every cell by brain
   region (midbrain / forebrain / hindbrain) and broad cell type using a fetal
   whole-brain atlas.
2. **Tier 2 — midbrain sub-mapping (`mapToMB`)**: maps midbrain-identified cells
   onto a finely annotated subatlas, predicting 17 midbrain cell types and a
   continuous ventral score.

Statistics (`getWBstats`, `getMBstats`) and publication-ready heatmaps
(`plotWBstats`, `plotMBstats`) are produced per experimental group.

---

## Repository layout

```
BrainSTEM-main/
├── R/
│   ├── mapToWB.r               Tier 1: whole-brain mapping     ← patched
│   ├── getMBstats.r            Midbrain statistics matrix      ← patched
│   ├── mapToMB.r               Tier 2: midbrain sub-mapping
│   ├── getWBstats.r            Whole-brain statistics matrix
│   ├── plotMBstats.r           Midbrain heatmap visualisation
│   ├── plotWBstats.r           Whole-brain heatmap visualisation
│   ├── downloadMBref.r         Download midbrain atlas from Zenodo
│   └── downloadWBref.r         Download whole-brain atlas from Zenodo
├── inst/extdata/
│   ├── celltypeMarkers.csv     Marker genes per midbrain cell type
│   ├── mannoProp.csv           La Manno 2016 reference proportions
│   ├── mannoMBstats.csv        La Manno 2016 MB stats (benchmark)
│   └── mannoWBstats.csv        La Manno 2016 WB stats (benchmark)
├── refs/                       gitignored — populated by installer
│   ├── whole_brain_atlas.rds   Downloaded from Zenodo
│   └── midbrain_atlas.rds      Downloaded from Zenodo
├── verify_output/              gitignored — written by verify_mapping.R
├── install_brainstem.sh        Automated macOS setup script
├── verify_mapping.R            Round-trip integration test
├── NEWS.md                     Patch record
└── DESCRIPTION
```

---

## Installation (macOS arm64)

[Homebrew](https://brew.sh) must be installed. Then run:

```bash
# Mini atlases (~1.2 GB each; 89–100% accuracy vs. full — recommended for setup)
zsh install_brainstem.sh

# Full production atlases (~11 GB MB + ~19 GB WB)
zsh install_brainstem.sh --full-atlas
```

The script is **idempotent**: re-running it skips already-installed packages
and already-downloaded atlas files. It installs:

- R via `brew install --cask r`
- System libraries (`cairo`, `libxml2`, `openssl`, `gdal`, etc.)
- R dependencies: `Seurat ≥ 5`, `data.table`, `ranger`, `circlize`,
  `viridis`, `clusterProfiler`, `ComplexHeatmap` + all transitive deps
  (CRAN and Bioconductor via BiocManager)
- BrainSTEM from local source (`devtools::install`)
- Reference atlases from [Zenodo 17291276](https://zenodo.org/records/17291276)

---

## Verification pipeline

After installation, verify the full pipeline end-to-end:

```bash
Rscript verify_mapping.R
```

`verify_mapping.R` builds a stratified synthetic query (~255 cells, up to 15
per cell type) from the mini midbrain atlas, strips the known labels, and runs
the complete `mapToWB → mapToMB → getWBstats → getMBstats` pipeline.
It then measures how accurately the pipeline recovers the original cell types.

### Expected output

```
========================================
 Results
========================================
  Query cells         : 165
  WB assigned         : 212 / 255  (83%)
  Predicted midbrain  : 165 / 255  (65%)
  MB cell-type accuracy: 89.1% (147 / 165 cells)
  Ventral score       : mean 0.589  SD 0.376
========================================
```

Files written to `verify_output/`:

| File | Contents |
|---|---|
| `wbStats.csv` | 37-row whole-brain statistics matrix |
| `mbStats.csv` | 154-row midbrain statistics matrix |
| `cell_predictions.csv` | Per-cell ground truth vs. predicted label |
| `per_celltype_accuracy.csv` | Per cell-type label recovery |
| `mbStats_heatmap.pdf` | Heatmap comparing query to La Manno 2016 |

---

## Running on your own dataset

```r
library(BrainSTEM)

# Load atlases
seuRefWB <- readRDS("~/BrainSTEM-main/refs/whole_brain_atlas.rds")
seuRefMB <- readRDS("~/BrainSTEM-main/refs/midbrain_atlas.rds")

# Preprocess query (log-normalised, PCA computed)
seuQuery <- readRDS("your_query.rds")
seuQuery <- NormalizeData(seuQuery)
seuQuery <- FindVariableFeatures(seuQuery)
seuQuery <- ScaleData(seuQuery)
seuQuery <- RunPCA(seuQuery, npcs = 50)

# Two-tier mapping
seuQuery <- mapToWB(seuWBRef = seuRefWB, seuQuery = seuQuery)
seuQuery <- mapToMB(seuMBRef = seuRefMB, seuQuery = seuQuery)

# Statistics per experimental group
wbStats <- getWBstats(seuQuery, group.by = "your_group_column")
mbStats <- getMBstats(seuQuery, group.by = "your_group_column")

# Visualisation
plotWBstats(wbStats)
plotMBstats(mbStats, show.manno = TRUE)

# Save plots
pdf("plotWBstats.pdf", width = 6, height = 8.2, bg = "transparent")
plotWBstats(wbStats)
dev.off()
pdf("plotMBstats.pdf", width = 6, height = 12, bg = "transparent")
plotMBstats(mbStats, show.manno = TRUE)
dev.off()
```

---

## Patches applied in this fork

Three bugs in the upstream v0.2.0 source prevent the package from running
under current R / Seurat / data.table versions.

### 1. `mapToWB` — all-neural query crash

**Error:** `replacement has 1 row, data has 0`

The code unconditionally assigned `"nonNeural"` to an empty data frame when
the query contained only neural cells (typical for a midbrain culture).

```r
# Fix: guard the non-neural metadata block
if (nrow(tmpMeta.nn) > 0) {
  tmpMeta.nn[["predicted.reg.celltype"]] <- tmpMeta.nn[["predicted.celltype"]]
  tmpMeta.nn[["predicted.reg.celltype.major"]] <- "nonNeural"
}
```

### 2. `getMBstats` — GSEA column count (data.table ≥ 1.15)

**Error:** `Can't assign 2 names to a 3-column data.table`

`celltypeMarkers.csv` has four columns (`V1`, `cluster`, `gene`,
`avg_log2FC`). Deleting only `V1` left three columns; `clusterProfiler::GSEA`
requires exactly two (`term`, `gene`).

```r
# Fix: select only the two columns GSEA needs
markers <- markers[, c("cluster", "gene")]
```

### 3. Seurat 5 API — `slot` argument renamed to `layer`

**Error:** `The 'slot' argument ... is now defunct`

```r
# Fix in verify_mapping.R
GetAssayData(seuQuery, assay = "integrated", layer = "data")  # slot= → layer=
```

---

## Benchmark results (mini atlas, macOS arm64, R 4.6.1)

| Cell type | n | correct | accuracy |
|---|---|---|---|
| hDA.STN, hNProg.DARN, hOMTN, hOPC, hProg, hRgl, hdGaba | — | — | **100%** |
| hNProg.DA | 13 | 12 | 92% |
| hGlu | 12 | 11 | 92% |
| hNProg.Gaba | 10 | 9 | 90% |
| hDA | 14 | 12 | 86% |
| hNProg.dGaba | 13 | 10 | 77% |
| hNProg.vGaba / hSert | — | — | 75% |
| hRN | 6 | 4 | 67% |
| hvGaba | 5 | 3 | 60% |
| **Total** | **165** | **147** | **89.1%** |

Consistent with the paper's benchmarked range of **88.7–99.3%** for mini
vs. full atlases.

---

## Citation

If you use BrainSTEM in published research, please cite the upstream authors:

> Xu L, Ouyang JF. *BrainSTEM: a biologically-driven multi-resolution
> mapping strategy to assess the transcriptional fidelity of midbrain
> cultures via scRNA-seq.* Ouyang Lab, Duke-NUS Medical School.

Reference atlases: <https://zenodo.org/records/17291276>
