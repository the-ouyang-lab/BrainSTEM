#!/usr/bin/env Rscript
# verify_mapping.R
# Round-trip integration test for BrainSTEM.
#
# Strategy: slice a small random subset of cells from the mini midbrain atlas
# (which contains real single-cell profiles), strip all BrainSTEM-derived
# metadata, then pass the cells back through mapToWB -> mapToMB.
# Ground-truth labels are known from the atlas, so we can measure how well
# the pipeline recovers them.
#
# Usage: Rscript verify_mapping.R

library(BrainSTEM)
library(Seurat)
library(dplyr)

set.seed(42)

WB_PATH <- "/Users/citizen/BrainSTEM-main/refs/whole_brain_atlas.rds"
MB_PATH <- "/Users/citizen/BrainSTEM-main/refs/midbrain_atlas.rds"
OUT_DIR <- "/Users/citizen/BrainSTEM-main/verify_output"
dir.create(OUT_DIR, showWarnings = FALSE)

cat("\n========================================\n")
cat(" BrainSTEM round-trip verification\n")
cat("========================================\n\n")

# ── 1. Load reference atlases ─────────────────────────────────────────────────
cat("[1/6] Loading reference atlases...\n")
seuRefWB <- readRDS(WB_PATH)
seuRefMB <- readRDS(MB_PATH)
cat("  WB  :", ncol(seuRefWB), "cells,", nrow(seuRefWB), "genes\n")
cat("  MB  :", ncol(seuRefMB), "cells,", nrow(seuRefMB), "genes\n")

# ── 2. Build synthetic query from the midbrain atlas ─────────────────────────
# The mini atlases have no raw RNA assay (noRNA).  We build the query from
# a stratified sample of MB atlas cells, use the 'integrated' expression
# matrix as a proxy for log-normalised data, and register it as the 'RNA'
# assay so that mapToWB's AddModuleScore(assay="RNA") call works.
cat("[2/6] Building synthetic query (stratified sample from MB atlas)...\n")

ground_truth_col <- "celltype"   # column in seuRefMB holding true labels
stopifnot(ground_truth_col %in% colnames(seuRefMB@meta.data))

# Stratified sample: up to 15 cells per cell type
meta <- seuRefMB@meta.data
meta$cellID <- rownames(meta)
sampled_ids <- meta %>%
  group_by(.data[[ground_truth_col]]) %>%
  slice_sample(n = 15) %>%
  pull(cellID)

seuQuery <- subset(seuRefMB, cells = sampled_ids)
# Store ground truth and group before stripping atlas metadata
seuQuery@meta.data[["ground_truth_celltype"]] <- seuQuery@meta.data[[ground_truth_col]]
seuQuery@meta.data[["group"]] <- "synthetic_query"
cols_to_keep <- c("ground_truth_celltype", "group")
seuQuery@meta.data <- seuQuery@meta.data[, cols_to_keep, drop = FALSE]

# The atlas only has an 'integrated' assay (batch-corrected, log-scale).
# mapToWB needs an 'RNA' assay for AddModuleScore, and a 'pca' reduction
# for FindTransferAnchors. We alias integrated -> RNA and run PCA on it.
integ_mat <- GetAssayData(seuQuery, assay = "integrated", layer = "data")
seuQuery[["RNA"]] <- CreateAssayObject(counts = integ_mat)
DefaultAssay(seuQuery) <- "RNA"
# Use all genes as features; scale for PCA
seuQuery <- FindVariableFeatures(seuQuery, verbose = FALSE)
seuQuery <- ScaleData(seuQuery, verbose = FALSE)
seuQuery <- RunPCA(seuQuery, npcs = 50, verbose = FALSE)

n_query <- ncol(seuQuery)
cat("  Query:", n_query, "cells across",
    length(unique(seuQuery@meta.data[["ground_truth_celltype"]])),
    "ground-truth cell types\n")

# ── 3. Tier 1 — map to whole-brain atlas ─────────────────────────────────────
cat("[3/6] Tier 1: mapToWB (whole-brain mapping)...\n")
seuQuery <- mapToWB(seuWBRef = seuRefWB, seuQuery = seuQuery)

n_assigned  <- sum(seuQuery@meta.data[["is.assigned"]] == "assigned",  na.rm = TRUE)
n_midbrain  <- sum(seuQuery@meta.data[["predicted.reg.celltype.major"]] %in%
                     c("Midbrain.Neuron", "Midbrain.Prog"), na.rm = TRUE)
cat("  Assigned:", n_assigned, "/", n_query,
    sprintf("(%.0f%%)", 100 * n_assigned / n_query), "\n")
cat("  Predicted midbrain:", n_midbrain, "/", n_query,
    sprintf("(%.0f%%)", 100 * n_midbrain / n_query), "\n")

# ── 4. Tier 2 — map to midbrain subatlas ─────────────────────────────────────
cat("[4/6] Tier 2: mapToMB (midbrain sub-mapping, min.nCell = 0)...\n")
seuQuery <- mapToMB(seuMBRef = seuRefMB, seuQuery = seuQuery, min.nCell = 0)

# ── 5. Compute statistics ─────────────────────────────────────────────────────
cat("[5/6] Computing WB and MB statistics...\n")
wbStats <- getWBstats(seuQuery, group.by = "group")
mbStats <- getMBstats(seuQuery, group.by = "group")

write.csv(wbStats, file.path(OUT_DIR, "wbStats.csv"))
write.csv(mbStats, file.path(OUT_DIR, "mbStats.csv"))

# ── 6. Evaluate cell-type recovery ───────────────────────────────────────────
cat("[6/6] Evaluating cell-type recovery...\n")

meta_out <- seuQuery@meta.data
meta_out$predicted_MB_celltype <- as.character(meta_out[["predicted.MB.celltype"]])
meta_out$ground_truth           <- as.character(meta_out[["ground_truth_celltype"]])

n_recovered <- sum(meta_out$predicted_MB_celltype == meta_out$ground_truth, na.rm = TRUE)
n_total     <- nrow(meta_out)
accuracy    <- 100 * n_recovered / n_total

write.csv(meta_out[, c("ground_truth", "predicted_MB_celltype",
                        "predicted.ventralScore")],
          file.path(OUT_DIR, "cell_predictions.csv"))

# Per cell-type breakdown
breakdown <- meta_out %>%
  group_by(ground_truth) %>%
  summarise(
    n          = n(),
    n_correct  = sum(predicted_MB_celltype == ground_truth, na.rm = TRUE),
    accuracy   = round(100 * n_correct / n, 1),
    .groups    = "drop"
  ) %>%
  arrange(desc(accuracy))

write.csv(breakdown, file.path(OUT_DIR, "per_celltype_accuracy.csv"), row.names = FALSE)

# Ventral score summary
v_mean <- mean(meta_out[["predicted.ventralScore"]], na.rm = TRUE)
v_sd   <- sd(meta_out[["predicted.ventralScore"]],   na.rm = TRUE)

# ── Generate heatmap plot ─────────────────────────────────────────────────────
pdf(file.path(OUT_DIR, "mbStats_heatmap.pdf"), width = 6, height = 12,
    bg = "transparent")
plotMBstats(mbStats, show.manno = TRUE)
dev.off()

# ── Print summary ─────────────────────────────────────────────────────────────
cat("\n========================================\n")
cat(" Results\n")
cat("========================================\n")
cat(sprintf("  Query cells         : %d\n",   n_total))
cat(sprintf("  WB assigned         : %d / %d  (%.0f%%)\n",
            n_assigned, n_query, 100 * n_assigned / n_query))
cat(sprintf("  Predicted midbrain  : %d / %d  (%.0f%%)\n",
            n_midbrain, n_query, 100 * n_midbrain / n_query))
cat(sprintf("  MB cell-type accuracy: %.1f%% (%d / %d cells)\n",
            accuracy, n_recovered, n_total))
cat(sprintf("  Ventral score       : mean %.3f  SD %.3f\n", v_mean, v_sd))
cat("\n  Per cell-type accuracy:\n")
print(as.data.frame(breakdown), row.names = FALSE)
cat("\n  Output files written to:", OUT_DIR, "\n")
cat("    wbStats.csv\n    mbStats.csv\n")
cat("    cell_predictions.csv\n    per_celltype_accuracy.csv\n")
cat("    mbStats_heatmap.pdf\n")
cat("========================================\n\n")
