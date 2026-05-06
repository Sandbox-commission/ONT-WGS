#!/usr/bin/env bash
# =============================================================================
# setup.sh — One-shot setup for UCLan Workshop 2026 Nanopore WGS Pipelines
# =============================================================================
# Run this ONCE on any new PC before running the pipelines.
# It will:
#   1. Check for mamba (or conda) and create the conda environment
#   2. Install Medaka via pip into the environment
#   3. Download the Kraken2 8 GB Standard database
#   4. Update all Abricate databases (CARD, NCBI, ResFinder, etc.)
#
# Usage:
#   bash setup.sh
#
# After setup completes:
#   conda activate nanopore-wgs-bacteria
#   bash pipelines/pipeline1_flye_medaka.sh
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DB_DIR="${SCRIPT_DIR}/databases"
CONDA_ENV_NAME="nanopore-wgs-bacteria"
ENV_FILE="${SCRIPT_DIR}/envs/environment.yml"

# --- Colours -----------------------------------------------------------------
_GREEN='\033[0;32m'; _YELLOW='\033[1;33m'; _RED='\033[0;31m'
_CYAN='\033[0;36m'; _BOLD='\033[1m'; _RESET='\033[0m'

info()  { echo -e "${_GREEN}[SETUP]${_RESET} $*"; }
warn()  { echo -e "${_YELLOW}[WARN]${_RESET} $*" >&2; }
error() { echo -e "${_RED}[ERROR]${_RESET} $*" >&2; exit 1; }
step()  { echo -e "\n${_CYAN}${_BOLD}>>> $* ${_RESET}\n"; }

# =============================================================================
# Step 0: Determine package manager (mamba preferred, conda fallback)
# =============================================================================
step "Checking for mamba / conda"

if command -v mamba &>/dev/null; then
    PKG_MGR="mamba"
    info "Found mamba — using it (faster dependency resolution)"
elif command -v conda &>/dev/null; then
    PKG_MGR="conda"
    warn "mamba not found — falling back to conda (slower). Install mamba for better performance:"
    warn "  conda install -n base -c conda-forge mamba"
else
    error "Neither mamba nor conda found. Install Miniconda or Mambaforge first:
  https://github.com/conda-forge/miniforge/releases/latest/download/Mambaforge-Linux-x86_64.sh"
fi

# =============================================================================
# Step 1: Create or update conda environment
# =============================================================================
step "Creating conda environment: ${CONDA_ENV_NAME}"

if conda env list | grep -qE "^${CONDA_ENV_NAME}\s"; then
    warn "Environment '${CONDA_ENV_NAME}' already exists."
    read -rp "  Update it with the current environment.yml? [y/N] " answer
    if [[ "${answer,,}" == "y" ]]; then
        "${PKG_MGR}" env update --name "${CONDA_ENV_NAME}" --file "${ENV_FILE}" --prune
        info "Environment updated."
    else
        info "Skipping environment update."
    fi
else
    "${PKG_MGR}" env create --file "${ENV_FILE}"
    info "Environment created."
fi

# =============================================================================
# Step 2: Install Medaka via pip (inside the conda environment)
# Medaka is pip-installed because the conda package can conflict with system
# TensorFlow/GPU libraries. Version pinned to match the 2025 ONT clinical
# evaluation paper (PMC12890258) which used Medaka 1.11.3.
# =============================================================================
step "Installing Medaka 1.11.3 via pip into ${CONDA_ENV_NAME}"

MEDAKA_VERSION="1.11.3"
CONDA_PREFIX=$(conda run -n "${CONDA_ENV_NAME}" python -c "import sys; print(sys.prefix)")
MEDAKA_CHECK=$(conda run -n "${CONDA_ENV_NAME}" pip show medaka 2>/dev/null | grep -E "^Version:" | awk '{print $2}' || echo "none")

if [[ "${MEDAKA_CHECK}" == "${MEDAKA_VERSION}" ]]; then
    info "Medaka ${MEDAKA_VERSION} is already installed — skipping."
else
    conda run -n "${CONDA_ENV_NAME}" pip install "medaka==${MEDAKA_VERSION}"
    info "Medaka ${MEDAKA_VERSION} installed."
fi

# =============================================================================
# Step 3: Download Kraken2 8 GB Standard database
# The full Standard database is ~60 GB which is impractical for workshops.
# The pre-built 8 GB database covers bacteria, archaea, viruses, and human.
# Source: https://benlangmead.github.io/aws-indexes/k2
# Paper: Wood et al. 2019, Genome Biology (DOI: 10.1186/s13059-019-1891-0)
# =============================================================================
step "Downloading Kraken2 Standard 8 GB database"

KRAKEN2_DB_DIR="${DB_DIR}/kraken2/k2_standard_08gb"
KRAKEN2_ARCHIVE="${DB_DIR}/kraken2/k2_standard_08gb_20240904.tar.gz"
KRAKEN2_URL="https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20240904.tar.gz"

mkdir -p "${KRAKEN2_DB_DIR}"

if [[ -f "${KRAKEN2_DB_DIR}/hash.k2d" ]]; then
    info "Kraken2 database already present at: ${KRAKEN2_DB_DIR}"
    info "Skipping download."
else
    info "Downloading ~8 GB Kraken2 database — this may take several minutes..."
    info "URL: ${KRAKEN2_URL}"
    wget \
        --progress=bar:force \
        --show-progress \
        -O "${KRAKEN2_ARCHIVE}" \
        "${KRAKEN2_URL}"
    info "Extracting database..."
    tar -xzf "${KRAKEN2_ARCHIVE}" -C "${KRAKEN2_DB_DIR}"
    rm -f "${KRAKEN2_ARCHIVE}"
    info "Kraken2 database ready at: ${KRAKEN2_DB_DIR}"
fi

# Update config.sh with the database path
CONFIG_FILE="${SCRIPT_DIR}/config/config.sh"
if grep -q 'KRAKEN2_DB=' "${CONFIG_FILE}"; then
    sed -i "s|KRAKEN2_DB=.*|KRAKEN2_DB=\"${KRAKEN2_DB_DIR}\"|" "${CONFIG_FILE}"
    info "Updated KRAKEN2_DB in config/config.sh"
fi

# =============================================================================
# Step 4: Update Abricate databases
# Abricate bundles CARD, NCBI AMRFinder, ResFinder, ARG-ANNOT, VFDB, etc.
# Seemann T. GitHub: https://github.com/tseemann/abricate
# =============================================================================
step "Updating Abricate databases"

conda run -n "${CONDA_ENV_NAME}" abricate --setupdb 2>&1 | grep -v "^$"
info "Abricate databases updated."

conda run -n "${CONDA_ENV_NAME}" abricate --list
info "Abricate database list shown above."

# =============================================================================
# Done
# =============================================================================
echo ""
echo -e "${_GREEN}${_BOLD}╔══════════════════════════════════════════════════════╗${_RESET}"
echo -e "${_GREEN}${_BOLD}║         SETUP COMPLETE — UCLan Workshop 2026         ║${_RESET}"
echo -e "${_GREEN}${_BOLD}╚══════════════════════════════════════════════════════╝${_RESET}"
echo ""
echo -e "  Activate environment : ${_BOLD}conda activate nanopore-wgs-bacteria${_RESET}"
echo -e "  Edit paths for PC    : ${_BOLD}nano config/config.sh${_RESET}"
echo -e "  Run Pipeline 1       : ${_BOLD}bash pipelines/pipeline1_flye_medaka.sh${_RESET}"
echo -e "  Run Pipeline 2       : ${_BOLD}bash pipelines/pipeline2_miniasm_racon.sh${_RESET}"
echo -e "  Run Pipeline 3       : ${_BOLD}bash pipelines/pipeline3_raven.sh${_RESET}"
echo ""
