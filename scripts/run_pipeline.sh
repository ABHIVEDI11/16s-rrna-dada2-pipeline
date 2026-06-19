#!/usr/bin/env bash
# =============================================================================
#  16S rRNA DADA2 + SILVA + phyloseq + microeco AUTOMATED PIPELINE
#  Generates EVERY plot from Rett_Syndrome_16s.R as BOTH .png and .pdf
# -----------------------------------------------------------------------------
#  You only place inside the INPUT directory:
#     - paired FASTQ files          (*_R1*.fastq[.gz]  *_R2*.fastq[.gz]
#                                    or *_1.fastq[.gz]  *_2.fastq[.gz])
#     - SILVA references            silva_nr99_v138.1_train_set.fa.gz
#                                   silva_species_assignment_v138.1.fa.gz
#     - sample metadata             one *.csv  (1st column = Sample id)
#
#  Usage:
#     bash run_pipeline.sh                                  # uses script folder
#     bash run_pipeline.sh <INPUT_DIR>                      # output -> <INPUT_DIR>_results
#     bash run_pipeline.sh <INPUT_DIR> <OUTPUT_DIR>         # explicit output
#
#  Environment flags:
#     SKIP_INSTALL=1   bash run_pipeline.sh ...   # skip R package installs (fast re-run)
#     FULL_INSTALL=1   bash run_pipeline.sh ...   # also install ggtree, MiscMetabar
#
#  Works on : Ubuntu (native) and Windows WSL (Ubuntu).
# =============================================================================
set -uo pipefail
# NOTE: 'set -e' (exit on error) removed intentionally — apt and some optional
#       R installs can return non-zero without being fatal.  Critical failures
#       (missing Rscript, missing pipeline script) are checked explicitly below.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT_DIR="${1:-$SCRIPT_DIR}"
INPUT_DIR="$(cd "$INPUT_DIR" && pwd)"
DEFAULT_OUT="$(dirname "$INPUT_DIR")/$(basename "$INPUT_DIR")_results"
OUTPUT_DIR="${2:-$DEFAULT_OUT}"
mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"

LOG="$OUTPUT_DIR/launcher.log"
exec > >(tee -a "$LOG") 2>&1

echo "============================================================="
echo " 16S DADA2 + SILVA + phyloseq + microeco pipeline"
echo " Start       : $(date)"
echo " Script dir  : $SCRIPT_DIR"
echo " Input dir   : $INPUT_DIR"
echo " Output dir  : $OUTPUT_DIR"
uname -a
echo "============================================================="

# ── 1. Detect Ubuntu vs WSL ─────────────────────────────────────────────────
IS_WSL=0
if grep -qiE "(microsoft|wsl)" /proc/version 2>/dev/null; then
  IS_WSL=1; echo "Environment : Windows Subsystem for Linux (WSL)"
else
  echo "Environment : native Linux"
fi

# ── 2. WSL memory check ─────────────────────────────────────────────────────
# FIX: filterAndTrim with multithread=TRUE can exceed WSL2's default memory
#      cap (~50% of host RAM) and be silently killed ("Terminated").
#      Warn the user if available RAM looks low and show how to fix it.
if [ "$IS_WSL" = "1" ]; then
  WSL_MEM_KB=$(awk '/MemTotal/{print $2}' /proc/meminfo 2>/dev/null || echo 0)
  WSL_MEM_GB=$(( WSL_MEM_KB / 1024 / 1024 ))
  echo "WSL memory available : ~${WSL_MEM_GB} GB"
  if [ "$WSL_MEM_GB" -lt 8 ]; then
    echo ""
    echo "  WARNING: Less than 8 GB RAM is visible to WSL2."
    echo "  filterAndTrim may be killed by the OOM manager (shown as 'Terminated')."
    echo "  To increase WSL2 memory, create or edit %USERPROFILE%\\.wslconfig :"
    echo ""
    echo "    [wsl2]"
    echo "    memory=12GB"
    echo "    processors=4"
    echo ""
    echo "  Then restart WSL from PowerShell:  wsl --shutdown"
    echo "  (The R script already uses multithread=FALSE for filterAndTrim to"
    echo "   minimise peak RAM, but more headroom helps for larger datasets.)"
    echo ""
  fi
fi

# ── 3. sudo helper ──────────────────────────────────────────────────────────
SUDO=""
if [ "$(id -u)" -ne 0 ]; then
  if command -v sudo >/dev/null 2>&1; then SUDO="sudo"
  else echo "WARNING: not root and no sudo found — apt installs may be skipped."
  fi
fi

# ── 4. System libraries (slim — only what core pipeline needs) ─────────────
APT_PKGS=(
  r-base r-base-dev
  build-essential gfortran pkg-config make
  libcurl4-openssl-dev libssl-dev libxml2-dev
  libfontconfig1-dev libharfbuzz-dev libfribidi-dev
  libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev
  zlib1g-dev libbz2-dev liblzma-dev
  libreadline-dev libcairo2-dev libxt-dev
  libsqlite3-dev libblas-dev liblapack-dev
)
if [ "${FULL_INSTALL:-0}" = "1" ]; then
  APT_PKGS+=(cmake libgit2-dev libglpk-dev libgmp-dev libmpfr-dev
             libudunits2-dev libgdal-dev libgeos-dev libproj-dev
             libnode-dev libmagick++-dev libv8-dev)
fi

install_apt() {
  if ! command -v apt-get >/dev/null 2>&1; then
    echo "apt-get unavailable — assuming non-Debian distro; skipping."
    return 0
  fi
  if [ -z "$SUDO" ] && [ "$(id -u)" -ne 0 ]; then
    echo "No root/sudo — skipping system installs. Make sure dev libraries exist."
    return 0
  fi
  local missing=()
  for p in "${APT_PKGS[@]}"; do
    dpkg -s "$p" >/dev/null 2>&1 || missing+=("$p")
  done
  if [ ${#missing[@]} -eq 0 ]; then
    echo "All apt packages already present."
    return 0
  fi
  echo "Installing apt packages: ${missing[*]}"
  $SUDO apt-get update -y
  DEBIAN_FRONTEND=noninteractive \
    $SUDO apt-get install -y --no-install-recommends "${missing[@]}" || true
}
install_apt

# ── 5. Make sure R is available ─────────────────────────────────────────────
if ! command -v Rscript >/dev/null 2>&1; then
  echo "ERROR: Rscript still not on PATH after install attempt." >&2
  echo "Run:  $SUDO apt-get install -y r-base" >&2
  exit 1
fi
echo "R version   : $(R --version | head -1)"

# ── 6. Personal R library so we never need root for R packages ─────────────
R_VER="$(Rscript -e 'cat(paste(R.version$major, strsplit(R.version$minor,"[.]")[[1]][1], sep="."))')"
R_PLAT="$(Rscript -e 'cat(R.version$platform)')"
R_LIB_USER="$HOME/R/${R_PLAT}-library/${R_VER}"
mkdir -p "$R_LIB_USER"
export R_LIBS_USER="$R_LIB_USER"
echo "R_LIBS_USER : $R_LIBS_USER"

# ── 7. Install every CRAN + Bioconductor R package needed ──────────────────
#  Set SKIP_INSTALL=1 to bypass this entire block on later runs after the
#  first successful install, e.g.:
#       SKIP_INSTALL=1 bash run_pipeline.sh ...
if [ "${SKIP_INSTALL:-0}" = "1" ]; then
  echo "SKIP_INSTALL=1 — skipping R package install/check (re-running fast)."
else
Rscript - <<'RSCRIPT'
options(Ncpus  = max(1, parallel::detectCores() - 1),
        repos  = c(CRAN = "https://cloud.r-project.org"),
        timeout= 3600)

# FIX: always install into the personal library (R_LIBS_USER) so root is
#      never required and packages land in the same place the pipeline uses.
ulib <- Sys.getenv("R_LIBS_USER")
dir.create(ulib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(ulib, .libPaths()))

ensure_cran <- function(p) {
  m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(m)) {
    cat("Installing CRAN:", paste(m, collapse = ", "), "\n")
    install.packages(m, dependencies = TRUE, lib = ulib)   # FIX: lib = ulib
  }
}
ensure_bioc <- function(p) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", lib = ulib)            # FIX: lib = ulib
  m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(m)) {
    cat("Installing Bioc:", paste(m, collapse = ", "), "\n")
    BiocManager::install(m, ask = FALSE, update = FALSE,
                         dependencies = TRUE, lib = ulib)  # FIX: lib = ulib
  }
}
ensure_github <- function(repo_pkg_pairs) {
  if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes", lib = ulib)                # FIX: lib = ulib
  for (rp in repo_pkg_pairs) {
    if (!requireNamespace(rp$pkg, quietly = TRUE)) {
      cat("Installing GitHub:", rp$repo, "\n")
      try(remotes::install_github(rp$repo, upgrade = "never",
                                  dependencies = TRUE, lib = ulib),
          silent = FALSE)
    }
  }
}

# --- REQUIRED (small) -----------------------------------------------------
ensure_cran(c(
  "BiocManager","remotes",
  "ggplot2","dplyr","tidyr","tibble","readr","stringr",
  "RColorBrewer","reshape2","vegan","ape","R6",
  "ggrepel","scales","ggpubr","htmlwidgets","networkD3"
))
ensure_bioc(c("dada2","phyloseq","Biostrings","ShortRead"))
ensure_cran(c("microeco","file2meco"))

# --- OPTIONAL (only if FULL_INSTALL=1 is set in the shell) ----------------
if (identical(Sys.getenv("FULL_INSTALL"), "1")) {
  cat("FULL_INSTALL=1  -> also installing optional packages\n")
  ensure_bioc(c("ggtree"))
  ensure_cran(c("MiscMetabar"))
} else {
  cat("Skipping optional packages (ggtree, MiscMetabar). ",
      "Re-run with FULL_INSTALL=1 to enable cladogram + Sankey HTML.\n", sep = "")
}

cat("\nR package environment ready.\n")
RSCRIPT
fi   # end SKIP_INSTALL guard

# ── 8. Run the DADA2 + SILVA + phyloseq + microeco pipeline ────────────────
PIPE="$SCRIPT_DIR/dada2_silva_pipeline.R"
if [ ! -f "$PIPE" ]; then
  echo "ERROR: pipeline script not found at $PIPE" >&2
  exit 1
fi

echo ">>> Rscript $PIPE \"$INPUT_DIR\" \"$OUTPUT_DIR\""
Rscript "$PIPE" "$INPUT_DIR" "$OUTPUT_DIR"
R_EXIT=$?

if [ $R_EXIT -ne 0 ]; then
  echo "" >&2
  echo "ERROR: pipeline exited with code $R_EXIT" >&2
  echo "Check $OUTPUT_DIR/pipeline.log for details." >&2
  exit $R_EXIT
fi

echo "============================================================="
echo " DONE  $(date)"
echo " Plots & tables : $OUTPUT_DIR"
echo "============================================================="
