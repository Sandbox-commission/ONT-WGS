#!/usr/bin/env bash
# =============================================================================
# pipeline3_raven.sh — UCLan Workshop 2026: Nanopore Bacterial WGS
# =============================================================================
# ASSEMBLER : Raven  (Vaser & Šikić 2021, Nature Computational Science)
# POLISHER  : None   (Raven performs 2 internal Racon rounds by default)
#
# Why no external polishing?
#   Raven incorporates 2 rounds of internal Racon polishing during assembly.
#   With R10.4.1 + V14 + HAC/SUP basecalling (Q20+ reads), this built-in
#   polishing is sufficient for high-quality bacterial assemblies, as shown by:
#     - Karst et al. 2022, Nature Methods (DOI: 10.1038/s41592-022-01539-7)
#     - BMC Genomics 2025 R10.4.1 benchmarking study (PMC12392509)
#   This pipeline demonstrates the fastest, lowest-memory approach.
#
# Pipeline stages (per sample):
#   1. Merge FASTQ chunks
#   2. Filter reads (seqkit — length + quality)
#   3. Read QC (NanoStat + NanoPlot)
#   4. Assembly (Raven — includes 2 internal Racon rounds)
#   5. Taxonomic classification (Kraken2)
#   6. AMR gene detection (Abricate — CARD, NCBI, ResFinder)
#   7. Assembly QC (QUAST)
#   8. Aggregate report (MultiQC)
#
# References:
#   Raven:   DOI 10.1038/s43588-021-00073-4  (Nature Computational Science 2021)
#   R10.4.1 no-polish validated: DOI 10.1038/s41592-022-01539-7
#
# Usage:
#   conda activate nanopore-wgs-bacteria
#   bash pipelines/pipeline3_raven.sh
# =============================================================================

PIPELINE_NAME="Pipeline3_Raven_NoExternalPolish"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${ROOT_DIR}/config/config.sh"
source "${ROOT_DIR}/lib/common.sh"

check_conda_env
LIB_DIR="${ROOT_DIR}/lib"

check_all_tools raven NanoStat NanoPlot kraken2 abricate quast.py seqkit prokka python

PIPELINE_RESULTS="${RESULTS_DIR}/pipeline3_raven"
mkdir -p "${PIPELINE_RESULTS}"

echo ""
echo -e "${_BOLD}UCLan Workshop 2026 — ${PIPELINE_NAME}${_RESET}"
echo -e "${_BOLD}Assembler : Raven${_RESET} (2 internal Racon rounds)"
echo -e "${_BOLD}Polisher  : None${_RESET} (R10.4.1 Q20+ reads — no external polishing required)"
echo -e "${_BOLD}Samples   : $(detect_barcodes "${FASTQ_DIR}" | wc -l)${_RESET}"
echo ""

PIPELINE_LOG="${PIPELINE_RESULTS}/pipeline3_run.log"
log_tool_versions "${PIPELINE_LOG}"

# =============================================================================
# Process each barcode (sample)
# =============================================================================
while IFS= read -r barcode_dir; do

    SAMPLE="$(basename "${barcode_dir}")"
    sample_banner "${SAMPLE}"

    SAMPLE_DIR="${PIPELINE_RESULTS}/${SAMPLE}"
    WORK_DIR="${SAMPLE_DIR}/work"
    QC_DIR="${SAMPLE_DIR}/01_qc"
    ASSEMBLY_DIR="${SAMPLE_DIR}/02_assembly"
    TAXONOMY_DIR="${SAMPLE_DIR}/03_taxonomy"
    AMR_DIR="${SAMPLE_DIR}/04_amr"
    QA_DIR="${SAMPLE_DIR}/05_assembly_qc"
    ANNOTATION_DIR="${SAMPLE_DIR}/06_annotation"
    CIRCULAR_DIR="${SAMPLE_DIR}/07_circular_maps"
    LOG="${SAMPLE_DIR}/run.log"

    mkdir -p "${WORK_DIR}" "${QC_DIR}" "${ASSEMBLY_DIR}" \
             "${TAXONOMY_DIR}" "${AMR_DIR}" "${QA_DIR}" \
             "${ANNOTATION_DIR}" "${CIRCULAR_DIR}"

    echo "[PIPELINE3 START $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE}" >> "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 1: Merge FASTQ chunks
    # -------------------------------------------------------------------------
    stage_banner "Stage 1 — Merge FASTQ Chunks"
    MERGED="${WORK_DIR}/merged.fastq.gz"
    if [[ ! -f "${MERGED}" ]]; then
        merge_reads "${barcode_dir}" "${MERGED}"
    else
        log_info "Merged file exists — skipping."
    fi

    # -------------------------------------------------------------------------
    # Stage 2: Filter reads
    # -------------------------------------------------------------------------
    stage_banner "Stage 2 — Filter Reads (seqkit)"
    FILTERED="${WORK_DIR}/filtered.fastq"
    if [[ ! -f "${FILTERED}" ]]; then
        filter_reads "${MERGED}" "${FILTERED}" "${MIN_READ_LENGTH}" "${MIN_READ_QUALITY}"
    else
        log_info "Filtered reads exist — skipping."
    fi

    # -------------------------------------------------------------------------
    # Stage 3: Read QC
    # -------------------------------------------------------------------------
    run_nanostat "${FILTERED}" "${QC_DIR}" "${THREADS}" "${LOG}"
    run_nanoplot "${FILTERED}" "${QC_DIR}" "${THREADS}" "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 4: Assembly — Raven
    # Raven features:
    #   - Single-pass assembly using an overlap graph (based on RAM algorithm)
    #   - Performs 2 internal Racon polishing rounds by default
    #   - Outputs FASTA directly to stdout (redirected to file)
    #   - Lowest memory footprint of the three pipelines
    #   - --disable-checkpoints: prevents writing checkpoint files (cleaner run)
    #   - Checkpoint files (.cereal) are written by default; disable for clean output
    #
    # Reference: Vaser & Šikić 2021, Nature Computational Science
    #            DOI: 10.1038/s43588-021-00073-4
    # -------------------------------------------------------------------------
    stage_banner "Stage 4 — Assembly (Raven)"
    ASSEMBLY="${ASSEMBLY_DIR}/assembly.fasta"
    RAVEN_LOG="${ASSEMBLY_DIR}/raven.log"

    if [[ ! -f "${ASSEMBLY}" ]]; then
        log_info "Running Raven assembler (includes 2 internal Racon rounds)..."
        run_cmd "${LOG}" bash -c \
            "raven \
                --threads ${THREADS} \
                --disable-checkpoints \
                --graphical-fragment-assembly '${ASSEMBLY_DIR}/assembly.gfa' \
                '${FILTERED}' \
                > '${ASSEMBLY}' \
                2> '${RAVEN_LOG}'"
    else
        log_info "Raven assembly exists — skipping."
    fi

    [[ -s "${ASSEMBLY}" ]] || die "Raven produced an empty assembly. Check ${RAVEN_LOG}"
    N_CONTIGS=$(grep -c "^>" "${ASSEMBLY}")
    log_info "Assembly: ${N_CONTIGS} contig(s) (after 2 internal Racon rounds)"

    # Report assembly size
    TOTAL_BP=$(grep -v "^>" "${ASSEMBLY}" | tr -d '\n' | wc -c)
    log_info "Total assembly length: ${TOTAL_BP} bp (~$(echo "scale=1; ${TOTAL_BP}/1000000" | bc) Mb)"

    # -------------------------------------------------------------------------
    # Stage 5: Taxonomic classification — Kraken2
    # Reference: Wood et al. 2019, Genome Biology (DOI: 10.1186/s13059-019-1891-0)
    # -------------------------------------------------------------------------
    run_kraken2 \
        "${ASSEMBLY}" \
        "${TAXONOMY_DIR}" \
        "${KRAKEN2_DB}" \
        "${THREADS}" \
        "${KRAKEN2_CONFIDENCE}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 6: AMR gene detection — Abricate
    # Reference: Seemann T., github.com/tseemann/abricate
    # -------------------------------------------------------------------------
    run_abricate \
        "${ASSEMBLY}" \
        "${AMR_DIR}" \
        "${ABRICATE_DATABASES}" \
        "${ABRICATE_MINID}" \
        "${ABRICATE_MINCOV}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 7: Assembly QC — QUAST
    # Reference: Gurevich et al. 2013, Bioinformatics (DOI: 10.1093/bioinformatics/btt086)
    # -------------------------------------------------------------------------
    run_quast \
        "${ASSEMBLY}" \
        "${QA_DIR}" \
        "${THREADS}" \
        "${QUAST_MIN_CONTIG}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 8: Genome annotation — Prokka
    # -------------------------------------------------------------------------
    run_prokka \
        "${ASSEMBLY}" \
        "${ANNOTATION_DIR}" \
        "${SAMPLE}" \
        "${THREADS}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 9: Circular genome maps — pyCirclize
    # -------------------------------------------------------------------------
    run_circular_map \
        "${ANNOTATION_DIR}/${SAMPLE}.gbk" \
        "${CIRCULAR_DIR}" \
        "${SAMPLE}" \
        "${LIB_DIR}" \
        "${LOG}"

    echo "[PIPELINE3 END $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE} — COMPLETE" | tee -a "${LOG}"
    log_info "All stages complete for: ${SAMPLE}"

done < <(detect_barcodes "${FASTQ_DIR}")

# =============================================================================
# Stage 10: Aggregate MultiQC report
# =============================================================================
run_multiqc \
    "${PIPELINE_RESULTS}" \
    "${PIPELINE_RESULTS}/multiqc" \
    "${PIPELINE_NAME}"

echo ""
echo -e "${_GREEN}${_BOLD}╔══════════════════════════════════════════════════════════════╗${_RESET}"
echo -e "${_GREEN}${_BOLD}║  Pipeline 3 (Raven, no external polish) — ALL SAMPLES DONE  ║${_RESET}"
echo -e "${_GREEN}${_BOLD}╚══════════════════════════════════════════════════════════════╝${_RESET}"
echo -e "  Results : ${_BOLD}${PIPELINE_RESULTS}${_RESET}"
echo -e "  Report  : ${_BOLD}${PIPELINE_RESULTS}/multiqc/multiqc_report.html${_RESET}"
echo ""
