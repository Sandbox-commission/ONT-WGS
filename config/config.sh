#!/usr/bin/env bash
# =============================================================================
# config.sh — UCLan Workshop 2026: Nanopore Bacterial WGS Pipelines
# =============================================================================
# THIS IS THE ONLY FILE YOU NEED TO EDIT WHEN MOVING TO A DIFFERENT PC.
# All three pipelines (pipeline1, pipeline2, pipeline3) source this file.
# =============================================================================

# -----------------------------------------------------------------------------
# INPUT / OUTPUT PATHS
# Adjust these for your machine's directory layout.
# -----------------------------------------------------------------------------

# Directory containing per-barcode FASTQ subdirectories
# Expected structure: ${FASTQ_DIR}/{barcode-name}/*.fastq.gz
FASTQ_DIR="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/FASTQ_Pass_Files"

# Root directory where all pipeline results will be written
# Subdirectories pipeline1/, pipeline2/, pipeline3/ are created automatically
RESULTS_DIR="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/results"

# -----------------------------------------------------------------------------
# COMPUTE RESOURCES
# -----------------------------------------------------------------------------

# Number of CPU threads to use for all tools
THREADS=8

# -----------------------------------------------------------------------------
# DATABASE PATHS
# Populate these after running setup.sh (which downloads the databases).
# -----------------------------------------------------------------------------

# Path to a pre-built Kraken2 database directory.
# Recommended for workshops: 8 GB Standard DB (k2_standard_08gb).
# setup.sh downloads this automatically to databases/kraken2/k2_standard_08gb/
KRAKEN2_DB="${RESULTS_DIR%/results}/databases/kraken2/k2_standard_08gb"

# Abricate uses its own bundled database directory (updated by setup.sh).
# Leave empty to use the default location detected by abricate automatically.
ABRICATE_DATADIR=""

# -----------------------------------------------------------------------------
# READ FILTERING (applied before assembly in all three pipelines)
# Validated against: Dragonflye defaults; Wick et al. 2023 (PLOS Comp Bio)
# -----------------------------------------------------------------------------

# Discard reads shorter than this (bp)
MIN_READ_LENGTH=500

# Discard reads with mean Phred quality below this threshold
MIN_READ_QUALITY=8

# -----------------------------------------------------------------------------
# ASSEMBLY PARAMETERS
# -----------------------------------------------------------------------------

# Expected genome size — used for coverage display in logs only (not required
# by Flye since v2.8, but kept here for human-readable coverage estimates).
# Format: integer or suffix k/m/g (e.g., 5m = 5 Megabases)
GENOME_SIZE="5m"

# -----------------------------------------------------------------------------
# MEDAKA PARAMETERS (Pipeline 1 only)
# Validated against: Bouras et al. 2024 Hybracter; 2025 ONT clinical eval paper
#
# Choose the model matching your flow cell chemistry and basecaller:
#   R10.4.1 + V14 kit + Dorado HAC  → r1041_e82_400bps_hac_g632
#   R10.4.1 + V14 kit + Dorado SUP  → r1041_e82_400bps_sup_g615
#   R9.4.1  + Guppy HAC             → r941_min_hac_g507
#
# Run 'medaka tools list_models' after activating the conda environment
# to see all available models.
#
# The 2025 clinical evaluation paper (PMC12890258) used:
#   Medaka 1.11.3 with r1041_e82_400bps_hac_g632
# -----------------------------------------------------------------------------
MEDAKA_MODEL="r1041_e82_400bps_hac_g632"

# Medaka chunk parameters — leave at defaults unless you have very large contigs
MEDAKA_CHUNK_LEN=800000
MEDAKA_CHUNK_OVLP=400

# -----------------------------------------------------------------------------
# RACON PARAMETERS (Pipeline 2 only)
# Validated against: Wick et al. 2023 (PLOS Comp Bio) — recommends 4 rounds
# for Miniasm assemblies.
# -----------------------------------------------------------------------------
RACON_ROUNDS=4

# -----------------------------------------------------------------------------
# KRAKEN2 PARAMETERS (all three pipelines — taxonomy stage)
# Validated against: Bactopia (Petit & Read 2020, mSystems)
# -----------------------------------------------------------------------------

# Minimum confidence score for a classification to be reported (0.0–1.0).
# 0.05 strikes a good balance between sensitivity and specificity for isolates.
KRAKEN2_CONFIDENCE=0.05

# -----------------------------------------------------------------------------
# ABRICATE PARAMETERS (all three pipelines — AMR stage)
# Validated against: Bactopia default settings
# -----------------------------------------------------------------------------

# Minimum % nucleotide identity for an AMR gene hit to be reported
ABRICATE_MINID=80

# Minimum % coverage of the reference AMR gene sequence required
ABRICATE_MINCOV=80

# Space-separated list of Abricate databases to screen against.
# Available after running setup.sh: card ncbi resfinder argannot vfdb
ABRICATE_DATABASES="card ncbi resfinder"

# -----------------------------------------------------------------------------
# QUAST PARAMETERS (all three pipelines — assembly QC stage)
# Validated against: Gurevich et al. 2013 (Bioinformatics)
# -----------------------------------------------------------------------------

# Contigs shorter than this are excluded from QUAST statistics
QUAST_MIN_CONTIG=500
