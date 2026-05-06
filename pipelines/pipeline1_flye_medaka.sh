#!/usr/bin/env bash
# =============================================================================
# pipeline1_flye_medaka.sh — UCLan Workshop 2026: Nanopore Bacterial WGS
# =============================================================================
# ASSEMBLER : Flye   (Kolmogorov et al. 2019, Nature Biotechnology)
# POLISHER  : Medaka (Oxford Nanopore Technologies; ONT neural network)
#
# Pipeline stages (per sample):
#   1. Merge FASTQ chunks
#   2. Filter reads (seqkit — length + quality)
#   3. Read QC (NanoStat + NanoPlot)
#   4. Assembly (Flye --nano-hq)
#   5. Polishing (Medaka 1.11.3)
#   6. Taxonomic classification (Kraken2)
#   7. AMR gene detection (Abricate — CARD, NCBI, ResFinder)
#   8. Assembly QC (QUAST)
#   9. Aggregate report (MultiQC)
#
# References:
#   Flye:    DOI 10.1038/s41587-019-0072-8
#   Medaka:  github.com/nanoporetech/medaka
#   Hybracter (same core stack): DOI 10.1099/mgen.0.001244
#   ONT clinical eval (same model): PMC12890258
#
# Usage:
#   conda activate nanopore-wgs-bacteria
#   bash pipelines/pipeline1_flye_medaka.sh
# =============================================================================

PIPELINE_NAME="Pipeline1_Flye_Medaka"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Load configuration and shared functions
source "${ROOT_DIR}/config/config.sh"
source "${ROOT_DIR}/lib/common.sh"

# --- Verify tools are available ---------------------------------------------
LIB_DIR="${ROOT_DIR}/lib"

check_conda_env
check_all_tools flye medaka NanoStat NanoPlot kraken2 abricate quast.py seqkit samtools minimap2 prokka python

PIPELINE_RESULTS="${RESULTS_DIR}/pipeline1_flye_medaka"
mkdir -p "${PIPELINE_RESULTS}"

echo ""
echo -e "${_BOLD}UCLan Workshop 2026 — ${PIPELINE_NAME}${_RESET}"
echo -e "${_BOLD}Assembler : Flye ${_RESET}(--nano-hq, R10.4.1 Q20+ reads)"
echo -e "${_BOLD}Polisher  : Medaka ${_RESET}(model: ${MEDAKA_MODEL})"
echo -e "${_BOLD}Samples   : $(detect_barcodes "${FASTQ_DIR}" | wc -l)${_RESET}"
echo ""

# Log tool versions to the pipeline-level log
PIPELINE_LOG="${PIPELINE_RESULTS}/pipeline1_run.log"
log_tool_versions "${PIPELINE_LOG}"

# =============================================================================
# Process each barcode (sample)
# =============================================================================
while IFS= read -r barcode_dir; do

    SAMPLE="$(basename "${barcode_dir}")"
    sample_banner "${SAMPLE}"

    SAMPLE_DIR="${PIPELINE_RESULTS}/${SAMPLE}"
    WORK_DIR="${SAMPLE_DIR}/work"          # intermediate files
    QC_DIR="${SAMPLE_DIR}/01_qc"
    ASSEMBLY_DIR="${SAMPLE_DIR}/02_assembly"
    POLISH_DIR="${SAMPLE_DIR}/03_polishing"
    TAXONOMY_DIR="${SAMPLE_DIR}/04_taxonomy"
    AMR_DIR="${SAMPLE_DIR}/05_amr"
    QA_DIR="${SAMPLE_DIR}/06_assembly_qc"
    ANNOTATION_DIR="${SAMPLE_DIR}/07_annotation"
    CIRCULAR_DIR="${SAMPLE_DIR}/08_circular_maps"
    LOG="${SAMPLE_DIR}/run.log"

    mkdir -p "${WORK_DIR}" "${QC_DIR}" "${ASSEMBLY_DIR}" \
             "${POLISH_DIR}" "${TAXONOMY_DIR}" "${AMR_DIR}" \
             "${QA_DIR}" "${ANNOTATION_DIR}" "${CIRCULAR_DIR}"

    echo "[PIPELINE1 START $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE}" >> "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 1: Merge FASTQ chunks
    # -------------------------------------------------------------------------
    stage_banner "Stage 1 — Merge FASTQ Chunks"
    MERGED="${WORK_DIR}/merged.fastq.gz"
    if [[ ! -f "${MERGED}" ]]; then
        merge_reads "${barcode_dir}" "${MERGED}"
    else
        log_info "Merged file exists — skipping merge."
    fi

    # -------------------------------------------------------------------------
    # Stage 2: Filter reads by length and quality
    # -------------------------------------------------------------------------
    stage_banner "Stage 2 — Filter Reads (seqkit)"
    FILTERED="${WORK_DIR}/filtered.fastq"
    if [[ ! -f "${FILTERED}" ]]; then
        filter_reads "${MERGED}" "${FILTERED}" "${MIN_READ_LENGTH}" "${MIN_READ_QUALITY}"
    else
        log_info "Filtered reads file exists — skipping filter."
    fi

    # -------------------------------------------------------------------------
    # Stage 3: Read QC
    # -------------------------------------------------------------------------
    run_nanostat "${FILTERED}" "${QC_DIR}" "${THREADS}" "${LOG}"
    run_nanoplot "${FILTERED}" "${QC_DIR}" "${THREADS}" "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 4: Assembly — Flye
    # Flags:
    #   --nano-hq : for R10.4.1 reads with Q≥20 (V14 kit + HAC/SUP basecalling)
    #   --threads : parallel CPU threads
    # --genome-size is optional since Flye 2.8 but kept for coverage display.
    # Reference: Kolmogorov et al. 2019, Nature Biotechnology
    # -------------------------------------------------------------------------
    stage_banner "Stage 4 — Assembly (Flye)"
    FLYE_OUTDIR="${ASSEMBLY_DIR}/flye"
    DRAFT_ASSEMBLY="${FLYE_OUTDIR}/assembly.fasta"

    if [[ ! -f "${DRAFT_ASSEMBLY}" ]]; then
        run_cmd "${LOG}" flye \
            --nano-hq "${FILTERED}" \
            --out-dir "${FLYE_OUTDIR}" \
            --threads "${THREADS}" \
            --genome-size "${GENOME_SIZE}"
    else
        log_info "Flye assembly exists — skipping."
    fi

    [[ -f "${DRAFT_ASSEMBLY}" ]] || die "Flye assembly not found: ${DRAFT_ASSEMBLY}"
    log_info "Draft assembly: ${DRAFT_ASSEMBLY}"

    # Report basic assembly stats
    FLYE_INFO="${FLYE_OUTDIR}/assembly_info.txt"
    [[ -f "${FLYE_INFO}" ]] && log_info "Flye assembly info:" && \
        awk 'NR<=6' "${FLYE_INFO}" | sed 's/^/  /'

    # -------------------------------------------------------------------------
    # Stage 5: Polishing — Medaka
    # Two-step process:
    #   5a. Map filtered reads back to the Flye draft (mini_align → BAM)
    #   5b. Run Medaka consensus to correct the draft assembly
    # Reference: github.com/nanoporetech/medaka; Bouras et al. 2024 (Hybracter)
    # Model: r1041_e82_400bps_hac_g632 (R10.4.1, V14, HAC)
    # -------------------------------------------------------------------------
    stage_banner "Stage 5 — Polishing (Medaka)"
    POLISHED_ASSEMBLY="${POLISH_DIR}/consensus.fasta"

    if [[ ! -f "${POLISHED_ASSEMBLY}" ]]; then
        log_info "Mapping reads to draft assembly (mini_align)..."
        run_cmd "${LOG}" mini_align \
            -i "${FILTERED}" \
            -r "${DRAFT_ASSEMBLY}" \
            -m \
            -p "${POLISH_DIR}/reads_to_draft" \
            -t "${THREADS}"

        log_info "Running Medaka consensus (model: ${MEDAKA_MODEL})..."
        run_cmd "${LOG}" medaka consensus \
            "${POLISH_DIR}/reads_to_draft.bam" \
            "${POLISH_DIR}/consensus.hdf" \
            --model "${MEDAKA_MODEL}" \
            --threads "${THREADS}" \
            --chunk_len "${MEDAKA_CHUNK_LEN}" \
            --chunk_ovlp "${MEDAKA_CHUNK_OVLP}"

        log_info "Stitching Medaka consensus..."
        run_cmd "${LOG}" medaka stitch \
            "${POLISH_DIR}/consensus.hdf" \
            "${DRAFT_ASSEMBLY}" \
            "${POLISHED_ASSEMBLY}"

        # Clean up large intermediate BAM to save disk space
        rm -f "${POLISH_DIR}/reads_to_draft.bam" \
               "${POLISH_DIR}/reads_to_draft.bam.bai"
    else
        log_info "Polished assembly exists — skipping Medaka."
    fi

    [[ -f "${POLISHED_ASSEMBLY}" ]] || die "Medaka polishing failed — no output at: ${POLISHED_ASSEMBLY}"
    log_info "Polished assembly: ${POLISHED_ASSEMBLY}"

    # -------------------------------------------------------------------------
    # Stage 6: Taxonomic classification — Kraken2 (on polished assembly)
    # Reference: Wood et al. 2019, Genome Biology (DOI: 10.1186/s13059-019-1891-0)
    # -------------------------------------------------------------------------
    run_kraken2 \
        "${POLISHED_ASSEMBLY}" \
        "${TAXONOMY_DIR}" \
        "${KRAKEN2_DB}" \
        "${THREADS}" \
        "${KRAKEN2_CONFIDENCE}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 7: AMR gene detection — Abricate
    # Screens against CARD, NCBI AMRFinderPlus, and ResFinder databases.
    # Reference: Seemann T., github.com/tseemann/abricate
    # -------------------------------------------------------------------------
    run_abricate \
        "${POLISHED_ASSEMBLY}" \
        "${AMR_DIR}" \
        "${ABRICATE_DATABASES}" \
        "${ABRICATE_MINID}" \
        "${ABRICATE_MINCOV}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 8: Assembly quality assessment — QUAST
    # Reference: Gurevich et al. 2013, Bioinformatics (DOI: 10.1093/bioinformatics/btt086)
    # -------------------------------------------------------------------------
    run_quast \
        "${POLISHED_ASSEMBLY}" \
        "${QA_DIR}" \
        "${THREADS}" \
        "${QUAST_MIN_CONTIG}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 9: Genome annotation — Prokka
    # Annotates the polished assembly; produces GenBank (.gbk) required by
    # Stage 10. The .gff file is compatible with downstream tools (e.g. Roary
    # for pangenomics).
    # Reference: Seemann T. 2014, Bioinformatics (DOI: 10.1093/bioinformatics/btu153)
    # -------------------------------------------------------------------------
    run_prokka \
        "${POLISHED_ASSEMBLY}" \
        "${ANNOTATION_DIR}" \
        "${SAMPLE}" \
        "${THREADS}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 10: Circular genome maps — pyCirclize
    # Reads the Prokka .gbk file and produces per-contig circular maps showing:
    # CDS (+/-), rRNA, tRNA, GC content, and GC skew (PNG 300 DPI + SVG).
    # Reference: Shimoyama 2023, JOSS (DOI: 10.21105/joss.05186)
    # -------------------------------------------------------------------------
    run_circular_map \
        "${ANNOTATION_DIR}/${SAMPLE}.gbk" \
        "${CIRCULAR_DIR}" \
        "${SAMPLE}" \
        "${LIB_DIR}" \
        "${LOG}"

    echo "[PIPELINE1 END $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE} — COMPLETE" | tee -a "${LOG}"
    log_info "All stages complete for: ${SAMPLE}"
    log_info "Results at: ${SAMPLE_DIR}"

done < <(detect_barcodes "${FASTQ_DIR}")

# =============================================================================
# Stage 11: Aggregate MultiQC report across all samples
# =============================================================================
run_multiqc \
    "${PIPELINE_RESULTS}" \
    "${PIPELINE_RESULTS}/multiqc" \
    "${PIPELINE_NAME}"

echo ""
echo -e "${_GREEN}${_BOLD}╔═════════════════════════════════════════════════════╗${_RESET}"
echo -e "${_GREEN}${_BOLD}║  Pipeline 1 (Flye + Medaka) — ALL SAMPLES COMPLETE  ║${_RESET}"
echo -e "${_GREEN}${_BOLD}╚═════════════════════════════════════════════════════╝${_RESET}"
echo -e "  Results : ${_BOLD}${PIPELINE_RESULTS}${_RESET}"
echo -e "  Report  : ${_BOLD}${PIPELINE_RESULTS}/multiqc/multiqc_report.html${_RESET}"
echo ""
