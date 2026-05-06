#!/usr/bin/env bash
# =============================================================================
# common.sh — Shared functions for all three Nanopore WGS pipelines
# =============================================================================
# Source this file at the top of each pipeline script:
#   source "$(dirname "$0")/../lib/common.sh"
# =============================================================================

# Fail immediately on any error, unset variable, or failed pipe
set -euo pipefail

# --- Colour codes (disabled automatically if not a terminal) ----------------
if [[ -t 1 ]]; then
    _RED='\033[0;31m'; _GREEN='\033[0;32m'; _YELLOW='\033[1;33m'
    _CYAN='\033[0;36m'; _BOLD='\033[1m'; _RESET='\033[0m'
else
    _RED=''; _GREEN=''; _YELLOW=''; _CYAN=''; _BOLD=''; _RESET=''
fi

# --- Logging ----------------------------------------------------------------

log_info() {
    echo -e "${_GREEN}[INFO $(date '+%Y-%m-%d %H:%M:%S')]${_RESET} $*"
}

log_warn() {
    echo -e "${_YELLOW}[WARN $(date '+%Y-%m-%d %H:%M:%S')]${_RESET} $*" >&2
}

log_error() {
    echo -e "${_RED}[ERROR $(date '+%Y-%m-%d %H:%M:%S')]${_RESET} $*" >&2
}

die() {
    log_error "$*"
    exit 1
}

stage_banner() {
    local title="$1"
    echo ""
    echo -e "${_CYAN}${_BOLD}════════════════════════════════════════════════════════════════${_RESET}"
    echo -e "${_CYAN}${_BOLD}  STAGE: ${title}${_RESET}"
    echo -e "${_CYAN}${_BOLD}════════════════════════════════════════════════════════════════${_RESET}"
}

sample_banner() {
    local sample="$1"
    echo ""
    echo -e "${_BOLD}────────────────────────────────────────${_RESET}"
    echo -e "${_BOLD}  SAMPLE: ${sample}${_RESET}"
    echo -e "${_BOLD}────────────────────────────────────────${_RESET}"
}

# Log a command to a log file then execute it
# Usage: run_cmd <logfile> <cmd> [args...]
run_cmd() {
    local logfile="$1"; shift
    echo "[CMD $(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${logfile}"
    "$@" 2>&1 | tee -a "${logfile}"
}

# --- Environment checks -----------------------------------------------------

check_tool() {
    local tool="$1"
    command -v "${tool}" &>/dev/null || die "Tool not found: ${tool}. Is the conda environment activated?"
}

check_conda_env() {
    [[ -n "${CONDA_DEFAULT_ENV:-}" ]] || die "No conda environment is active. Run: conda activate nanopore-wgs-bacteria"
    [[ "${CONDA_DEFAULT_ENV}" == "nanopore-wgs-bacteria" ]] || \
        log_warn "Active conda env is '${CONDA_DEFAULT_ENV}', expected 'nanopore-wgs-bacteria'. Proceeding anyway."
}

check_all_tools() {
    local tools=("$@")
    local missing=0
    for tool in "${tools[@]}"; do
        if ! command -v "${tool}" &>/dev/null; then
            log_error "Missing tool: ${tool}"
            missing=1
        fi
    done
    [[ "${missing}" -eq 0 ]] || die "One or more required tools are missing. Activate the conda environment and retry."
}

# --- Version logging --------------------------------------------------------

log_tool_versions() {
    local logfile="$1"
    {
        echo "=== Pipeline Tool Versions ==="
        echo "Timestamp : $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
        echo "Hostname  : $(hostname)"
        echo "User      : $(whoami)"
        echo "Conda env : ${CONDA_DEFAULT_ENV:-none}"
        echo ""
        echo "flye       : $(flye --version 2>&1 | head -1)"
        echo "minimap2   : $(minimap2 --version 2>&1 | head -1)"
        echo "miniasm    : $(miniasm --version 2>&1 | head -1 || echo 'N/A')"
        echo "raven      : $(raven --version 2>&1 | head -1 || echo 'N/A')"
        echo "racon      : $(racon --version 2>&1 | head -1 || echo 'N/A')"
        echo "medaka     : $(medaka --version 2>&1 | head -1 || echo 'N/A')"
        echo "NanoStat   : $(NanoStat --version 2>&1 | head -1)"
        echo "NanoPlot   : $(NanoPlot --version 2>&1 | head -1)"
        echo "kraken2    : $(kraken2 --version 2>&1 | head -1)"
        echo "abricate   : $(abricate --version 2>&1 | head -1)"
        echo "quast      : $(quast.py --version 2>&1 | head -1)"
        echo "samtools   : $(samtools --version 2>&1 | head -1)"
        echo "seqkit     : $(seqkit version 2>&1 | head -1)"
        echo "==========================="
    } | tee -a "${logfile}"
}

# --- Sample detection -------------------------------------------------------

# Detect barcode subdirectories inside FASTQ_DIR.
# Prints one directory name per line (not full path).
# Usage: detect_barcodes <fastq_dir>
detect_barcodes() {
    local fastq_dir="$1"
    [[ -d "${fastq_dir}" ]] || die "FASTQ_DIR does not exist: ${fastq_dir}"
    local barcodes
    barcodes=$(find "${fastq_dir}" -maxdepth 1 -mindepth 1 -type d | sort)
    [[ -n "${barcodes}" ]] || die "No barcode directories found in: ${fastq_dir}"
    echo "${barcodes}"
}

# --- Read processing --------------------------------------------------------

# Merge all .fastq.gz files in a barcode directory into one file.
# Usage: merge_reads <barcode_dir> <output_fastq_gz>
merge_reads() {
    local barcode_dir="$1"
    local output="$2"
    local n_files
    n_files=$(find "${barcode_dir}" -name "*.fastq.gz" | wc -l)
    [[ "${n_files}" -gt 0 ]] || die "No .fastq.gz files found in: ${barcode_dir}"
    log_info "Merging ${n_files} FASTQ chunk(s) from ${barcode_dir}"
    cat "${barcode_dir}"/*.fastq.gz > "${output}"
}

# Filter reads by minimum length and minimum mean quality using seqkit.
# Usage: filter_reads <input_fastq_gz> <output_fastq> <min_length> <min_quality>
filter_reads() {
    local input="$1"
    local output="$2"
    local min_len="$3"
    local min_qual="$4"
    log_info "Filtering reads: min length=${min_len}bp, min quality=Q${min_qual}"
    seqkit seq \
        --min-len "${min_len}" \
        --min-qual "${min_qual}" \
        "${input}" \
        > "${output}"
    local n_reads
    n_reads=$(seqkit stats -T "${output}" | awk 'NR==2{print $4}')
    log_info "Reads passing filter: ${n_reads}"
    [[ "${n_reads}" -gt 0 ]] || die "No reads passed the quality/length filter. Check MIN_READ_LENGTH and MIN_READ_QUALITY in config.sh"
}

# --- QC stages (shared by all three pipelines) ------------------------------

run_nanostat() {
    local reads="$1"
    local outdir="$2"
    local threads="$3"
    local logfile="$4"
    stage_banner "Read QC — NanoStat"
    mkdir -p "${outdir}"
    run_cmd "${logfile}" NanoStat \
        --fastq "${reads}" \
        --threads "${threads}" \
        --outdir "${outdir}" \
        --name nanostat_report
}

run_nanoplot() {
    local reads="$1"
    local outdir="$2"
    local threads="$3"
    local logfile="$4"
    stage_banner "Read QC — NanoPlot"
    mkdir -p "${outdir}"
    run_cmd "${logfile}" NanoPlot \
        --fastq "${reads}" \
        --threads "${threads}" \
        --outdir "${outdir}" \
        --loglength \
        --N50 \
        --title "$(basename "$(dirname "${outdir}")")"
}

# --- Taxonomy (shared by all three pipelines) --------------------------------

run_kraken2() {
    local assembly="$1"
    local outdir="$2"
    local db="$3"
    local threads="$4"
    local confidence="$5"
    local logfile="$6"
    stage_banner "Taxonomic Classification — Kraken2"
    mkdir -p "${outdir}"
    [[ -d "${db}" ]] || die "Kraken2 database not found: ${db}. Run setup.sh first."
    run_cmd "${logfile}" kraken2 \
        --db "${db}" \
        --threads "${threads}" \
        --confidence "${confidence}" \
        --report "${outdir}/kraken2_report.txt" \
        --output "${outdir}/kraken2_output.txt" \
        "${assembly}"
    log_info "Top Kraken2 hits:"
    sort -t$'\t' -k1 -rn "${outdir}/kraken2_report.txt" | \
        awk -F'\t' '$4=="S"{printf "  %.2f%%  %s\n", $1, $6}' | head -5
}

# --- AMR detection (shared by all three pipelines) --------------------------

run_abricate() {
    local assembly="$1"
    local outdir="$2"
    local databases="$3"   # space-separated list
    local minid="$4"
    local mincov="$5"
    local logfile="$6"
    stage_banner "AMR Gene Detection — Abricate"
    mkdir -p "${outdir}"
    for db in ${databases}; do
        log_info "Screening against database: ${db}"
        run_cmd "${logfile}" abricate \
            --db "${db}" \
            --minid "${minid}" \
            --mincov "${mincov}" \
            "${assembly}" \
            > "${outdir}/abricate_${db}.tsv"
        local n_hits
        n_hits=$(grep -v "^#" "${outdir}/abricate_${db}.tsv" | wc -l)
        log_info "  ${db}: ${n_hits} AMR gene hit(s)"
    done
    # Merge all results into a single summary TSV
    abricate --summary "${outdir}"/abricate_*.tsv > "${outdir}/abricate_summary.tsv"
}

# --- Assembly QC (shared by all three pipelines) ----------------------------

run_quast() {
    local assembly="$1"
    local outdir="$2"
    local threads="$3"
    local min_contig="$4"
    local logfile="$5"
    stage_banner "Assembly QC — QUAST"
    mkdir -p "${outdir}"
    run_cmd "${logfile}" quast.py \
        "${assembly}" \
        --output-dir "${outdir}" \
        --threads "${threads}" \
        --min-contig "${min_contig}"
    log_info "QUAST summary:"
    grep -E "Total length|N50|# contigs|Largest contig" \
        "${outdir}/report.txt" 2>/dev/null | sed 's/^/  /' || true
}

# --- Genome annotation (shared by all three pipelines) ----------------------

# Annotate the assembly with Prokka, producing GenBank (.gbk) and GFF3 files.
# Reference: Seemann T. 2014, Bioinformatics DOI: 10.1093/bioinformatics/btu153
#
# Usage: run_prokka <assembly_fasta> <outdir> <sample_name> <threads> <logfile>
run_prokka() {
    local assembly="$1"
    local outdir="$2"
    local sample="$3"
    local threads="$4"
    local logfile="$5"
    stage_banner "Genome Annotation — Prokka"
    mkdir -p "${outdir}"

    local gbk="${outdir}/${sample}.gbk"
    if [[ -f "${gbk}" ]]; then
        log_info "Prokka annotation exists — skipping."
    else
        log_info "Annotating assembly: ${assembly}"
        run_cmd "${logfile}" prokka \
            --outdir    "${outdir}" \
            --prefix    "${sample}" \
            --cpus      "${threads}" \
            --centre    "UCLan" \
            --compliant \
            --mincontiglen 200 \
            --force \
            "${assembly}"
    fi

    [[ -f "${gbk}" ]] || die "Prokka did not produce a GenBank file at: ${gbk}"

    # Print annotation summary
    local n_cds n_rrna n_trna
    n_cds=$(grep -c "	CDS	" "${outdir}/${sample}.gff" 2>/dev/null || echo 0)
    n_rrna=$(grep -c "	rRNA	" "${outdir}/${sample}.gff" 2>/dev/null || echo 0)
    n_trna=$(grep -c "	tRNA	" "${outdir}/${sample}.gff" 2>/dev/null || echo 0)
    log_info "Annotation: CDS=${n_cds}  rRNA=${n_rrna}  tRNA=${n_trna}"
    log_info "GenBank file: ${gbk}"
}

# --- Circular map generation (shared by all three pipelines) ----------------

# Generate circular genome maps from a Prokka GenBank file using pyCirclize.
# Reference: Shimoyama 2023, JOSS DOI: 10.21105/joss.05186
#
# Usage: run_circular_map <gbk_file> <outdir> <sample_name> <lib_dir> <logfile>
run_circular_map() {
    local gbk_file="$1"
    local outdir="$2"
    local sample="$3"
    local lib_dir="$4"
    local logfile="$5"
    stage_banner "Circular Genome Maps — pyCirclize"
    mkdir -p "${outdir}"

    local map_script="${lib_dir}/make_circular_map.py"
    [[ -f "${map_script}" ]] || die "Circular map script not found: ${map_script}"
    [[ -f "${gbk_file}" ]]   || die "GenBank file not found: ${gbk_file}"

    log_info "Generating circular maps for: ${sample}"
    run_cmd "${logfile}" python "${map_script}" \
        "${gbk_file}" \
        "${outdir}" \
        "${sample}" \
        --max-contigs 4

    local n_maps
    n_maps=$(find "${outdir}" -name "*.png" | wc -l)
    log_info "Circular maps generated: ${n_maps} PNG file(s) in ${outdir}"
}

# --- MultiQC (shared by all three pipelines) --------------------------------

run_multiqc() {
    local results_dir="$1"
    local outdir="$2"
    local pipeline_name="$3"
    stage_banner "Aggregate Report — MultiQC"
    mkdir -p "${outdir}"
    multiqc \
        "${results_dir}" \
        --outdir "${outdir}" \
        --title "UCLan Workshop 2026 — ${pipeline_name}" \
        --force \
        --quiet
    log_info "MultiQC report: ${outdir}/multiqc_report.html"
}
