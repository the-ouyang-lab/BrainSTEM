#!/usr/bin/env zsh
# install_brainstem.sh
# Installs R and all BrainSTEM dependencies on macOS (arm64 / Apple Silicon).
# Usage: zsh install_brainstem.sh [--full-atlas]
#
# Options:
#   --full-atlas   Also download the full (multi-GB) reference atlases.
#                  Default is to download the 10%-downsampled mini atlases.
#
# Requirements: Homebrew must be installed (https://brew.sh).

set -euo pipefail

# ── colours ───────────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; NC='\033[0m'
ok()   { echo "${GREEN}[OK]${NC}  $*" }
info() { echo "${YELLOW}[--]${NC}  $*" }
err()  { echo "${RED}[ERR]${NC} $*" >&2 }

# ── args ──────────────────────────────────────────────────────────────────────
FULL_ATLAS=false
for arg in "$@"; do [[ $arg == "--full-atlas" ]] && FULL_ATLAS=true; done

SCRIPT_DIR=${0:A:h}   # absolute path to the directory containing this script
REFS_DIR="$SCRIPT_DIR/refs"
mkdir -p "$REFS_DIR"

# ── 1. Homebrew check ─────────────────────────────────────────────────────────
info "Checking Homebrew..."
if ! command -v brew &>/dev/null; then
  err "Homebrew not found. Install it first: https://brew.sh"
  exit 1
fi
ok "Homebrew $(brew --version | head -1 | awk '{print $2}') found."

# ── 2. Install R ──────────────────────────────────────────────────────────────
info "Checking R installation..."
if command -v Rscript &>/dev/null; then
  ok "R already installed: $(Rscript --version 2>&1 | head -1)."
else
  info "Installing R via Homebrew cask..."
  brew install --cask r
  # Re-link so Rscript is on PATH immediately
  export PATH="/Library/Frameworks/R.framework/Resources/bin:$PATH"
  ok "R installed: $(Rscript --version 2>&1 | head -1)."
fi

# Ensure Rscript is resolvable for the rest of the script
RSCRIPT=$(command -v Rscript)
info "Using Rscript: $RSCRIPT"

# ── 3. System libraries (needed to compile some R packages) ───────────────────
info "Installing system libraries via Homebrew..."
brew_pkgs=(cairo pkg-config libxml2 libgit2 openssl@3 harfbuzz fribidi
           freetype libpng jpeg libtiff gdal proj geos udunits)
for pkg in "${brew_pkgs[@]}"; do
  if brew list --formula "$pkg" &>/dev/null; then
    info "  $pkg already installed, skipping."
  else
    brew install "$pkg"
    ok "  $pkg installed."
  fi
done

# ── 4. Install R packages ─────────────────────────────────────────────────────
info "Installing R packages (this may take 10–30 min on first run)..."

$RSCRIPT - <<'R_SCRIPT'
# Suppress interactive prompts
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = parallel::detectCores())

pkg_install <- function(pkgs, installer = install.packages) {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(missing) == 0) {
    cat("[OK]  All packages already installed:", paste(pkgs, collapse=", "), "\n")
    return(invisible())
  }
  cat("[--]  Installing:", paste(missing, collapse=", "), "\n")
  installer(missing)
}

# BiocManager (prerequisite for all Bioconductor packages)
pkg_install("BiocManager")

# Bioconductor packages
pkg_install(
  c("clusterProfiler", "ComplexHeatmap", "BiocGenerics", "S4Vectors",
    "IRanges", "GenomeInfoDb", "AnnotationDbi", "org.Hs.eg.db",
    "fgsea", "DOSE"),
  installer = function(pkgs) BiocManager::install(pkgs, ask = FALSE, update = FALSE)
)

# CRAN packages
pkg_install(c(
  "Seurat",       # >= 5.0.0
  "SeuratObject",
  "data.table",   # >= 1.15.4
  "httr",         # >= 1.4.7
  "dplyr",        # >= 1.1.4
  "Matrix",       # >= 1.7-0
  "ranger",       # >= 0.16.0
  "circlize",     # >= 0.4.16
  "viridis",      # >= 0.6.5
  "remotes",
  "devtools"
))

cat("[OK]  All R packages installed.\n")
R_SCRIPT

ok "R packages installed."

# ── 5. Install BrainSTEM from local source ────────────────────────────────────
info "Installing BrainSTEM from local source ($SCRIPT_DIR)..."
$RSCRIPT -e "devtools::install('$SCRIPT_DIR', upgrade = FALSE, quiet = FALSE)"
ok "BrainSTEM installed."

# ── 6. Download reference atlases directly from Zenodo ───────────────────────
# The local BrainSTEM v0.2.0 has stub download functions; we fetch via httr
# directly from the Zenodo record (https://zenodo.org/records/17291276).
WB_PATH="$REFS_DIR/whole_brain_atlas.rds"
MB_PATH="$REFS_DIR/midbrain_atlas.rds"

if [[ $FULL_ATLAS == true ]]; then
  info "Downloading FULL reference atlases to $REFS_DIR (multi-GB; may take 20–60 min)..."
  WB_URL="https://zenodo.org/api/records/17291276/files/fetalWholeBrainAtlas.noRNA.rds/content"
  MB_URL="https://zenodo.org/api/records/17291276/files/fetalMidbrainAtlas.noRNA.rds/content"
else
  info "Downloading mini (10%) reference atlases to $REFS_DIR..."
  WB_URL="https://zenodo.org/api/records/17291276/files/fetalWholeBrainAtlas.noRNA.mini.rds/content"
  MB_URL="https://zenodo.org/api/records/17291276/files/fetalMidbrainAtlas.noRNA.mini.rds/content"
fi

$RSCRIPT - <<R_SCRIPT
library(httr)
wb_path <- "$WB_PATH"
mb_path <- "$MB_PATH"
wb_url  <- "$WB_URL"
mb_url  <- "$MB_URL"

dl <- function(url, path, label) {
  if (file.exists(path)) {
    cat("[OK]  ", label, "already exists, skipping download.\n", sep="")
    return(invisible())
  }
  cat("[--]  Downloading", label, "...\n")
  resp <- httr::GET(url,
    httr::write_disk(path, overwrite = TRUE),
    httr::progress(),
    httr::timeout(360000)
  )
  if (httr::http_error(resp)) {
    stop("Download failed for ", label, ": HTTP ", httr::status_code(resp))
  }
  cat("[OK]  Saved to", path, "\n")
}

dl(wb_url, wb_path, "whole-brain atlas")
dl(mb_url, mb_path, "midbrain atlas")

cat("[--]  Loading atlases to verify...\n")
seuRefWB <- readRDS(wb_path)
seuRefMB <- readRDS(mb_path)
cat("[OK]  Whole-brain atlas:", ncol(seuRefWB), "cells,", nrow(seuRefWB), "genes\n")
cat("[OK]  Midbrain atlas:   ", ncol(seuRefMB), "cells,", nrow(seuRefMB), "genes\n")
cat("[OK]  Atlases loaded successfully.\n")
R_SCRIPT

# ── 7. Summary ────────────────────────────────────────────────────────────────
echo ""
ok "========================================="
ok " BrainSTEM setup complete."
ok " Atlas files:"
ok "   WB  -> $WB_PATH"
ok "   MB  -> $MB_PATH"
ok ""
ok " To run BrainSTEM in R:"
ok "   library(BrainSTEM)"
ok "   seuRefWB <- readRDS(\"$WB_PATH\")"
ok "   seuRefMB <- readRDS(\"$MB_PATH\")"
ok "========================================="
