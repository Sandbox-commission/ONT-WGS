#!/usr/bin/env bash
# =============================================================================
# pipeline2_miniasm_racon.sh — UCLan Workshop 2026: Nanopore Bacterial WGS
# =============================================================================
# ASSEMBLER : Miniasm + Minimap2  (Li H. 2016, Bioinformatics)
# POLISHER  : Racon × 4 rounds   (Vaser et al. 2017, Genome Research)
#
# Pipeline stages (per sample):
#   1. Merge FASTQ chunks
#   2. Filter reads (seqkit — length + quality)
#   3. Read QC (NanoStat + NanoPlot)
#   4. Read overlap (Minimap2 ava-ont)
#   5. Assembly layout (Miniasm → GFA)
#   6. GFA → FASTA conversion
#   7. Racon polishing × 4 rounds (Minimap2 map-ont → Racon)
#   8. Taxonomic classification (Kraken2)
#   9. AMR gene detection (Abricate — CARD, NCBI, ResFinder)
#  10. Assembly QC (QUAST)
#  11. Aggregate report (MultiQC)
#
# Key design decisions (validated against Dragonflye + Wick et al. 2023):
#   - 4 Racon rounds: Wick et al. 2023 (PLOS Comp Bio, DOI 10.1371/journal.pcbi.1010905)
#     recommends ≥4 rounds for Miniasm assemblies to approach Flye-level accuracy.
#   - GFA→FASTA: awk '/^S/{print ">"$2"\n"$3}' — Dragonflye implementation.
#   - ava-ont preset for overlap; map-ont for Racon mapping rounds.
#
# References:
#   Miniasm/Minimap2: DOI 10.1093/bioinformatics/btw152
#   Racon:            DOI 10.1101/gr.214270.116
#   Dragonflye:       github.com/rpetit3/dragonflye
#
# Usage:
#   conda activate nanopore-wgs-bacteria
#   bash pipelines/pipeline2_miniasm_racon.sh
# =============================================================================

PIPELINE_NAME="Pipeline2_Miniasm_Racon"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

source "${ROOT_DIR}/config/config.sh"
source "${ROOT_DIR}/lib/common.sh"

check_conda_env
LIB_DIR="${ROOT_DIR}/lib"

check_all_tools minimap2 miniasm racon NanoStat NanoPlot kraken2 abricate quast.py seqkit prokka python

PIPELINE_RESULTS="${RESULTS_DIR}/pipeline2_miniasm_racon"
mkdir -p "${PIPELINE_RESULTS}"

echo ""
echo -e "${_BOLD}UCLan Workshop 2026 — ${PIPELINE_NAME}${_RESET}"
echo -e "${_BOLD}Assembler : Miniasm + Minimap2${_RESET}"
echo -e "${_BOLD}Polisher  : Racon ×${RACON_ROUNDS} rounds${_RESET}"
echo -e "${_BOLD}Samples   : $(detect_barcodes "${FASTQ_DIR}" | wc -l)${_RESET}"
echo ""

PIPELINE_LOG="${PIPELINE_RESULTS}/pipeline2_run.log"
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

    echo "[PIPELINE2 START $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE}" >> "${LOG}"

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
    # Stage 4: Read overlap detection — Minimap2 (ava-ont preset)
    # The all-vs-all overlap file is the input to Miniasm.
    # ava-ont: overlap preset optimised for ONT reads (lower error sensitivity)
    # Reference: Li H. 2016, Bioinformatics (DOI: 10.1093/bioinformatics/btw152)
    # -------------------------------------------------------------------------
    stage_banner "Stage 4 — Read Overlap (Minimap2 ava-ont)"
    OVERLAPS="${WORK_DIR}/overlaps.paf.gz"

    if [[ ! -f "${OVERLAPS}" ]]; then
        log_info "Computing all-vs-all overlaps (minimap2 ava-ont)..."
        run_cmd "${LOG}" bash -c \
            "minimap2 -x ava-ont -t ${THREADS} '${FILTERED}' '${FILTERED}' | gzip -1 > '${OVERLAPS}'"
    else
        log_info "Overlaps file exists — skipping."
    fi

    # -------------------------------------------------------------------------
    # Stage 5: Assembly layout — Miniasm → GFA
    # Miniasm uses the overlaps to build a string graph and outputs GFA format.
    # Note: Miniasm has NO internal consensus — Racon polishing is essential.
    # Reference: Li H. 2016, Bioinformatics (DOI: 10.1093/bioinformatics/btw152)
    # -------------------------------------------------------------------------
    stage_banner "Stage 5 — Assembly Layout (Miniasm → GFA)"
    GFA="${ASSEMBLY_DIR}/assembly.gfa"

    if [[ ! -f "${GFA}" ]]; then
        log_info "Running Miniasm to produce assembly graph..."
        run_cmd "${LOG}" bash -c \
            "miniasm -f '${FILTERED}' '${OVERLAPS}' > '${GFA}'"
    else
        log_info "Assembly GFA exists — skipping."
    fi

    [[ -s "${GFA}" ]] || die "Miniasm produced an empty GFA. Check read quality and coverage."

    # -------------------------------------------------------------------------
    # Stage 6: GFA → FASTA conversion
    # Miniasm outputs a GFA (graph); Racon requires FASTA input.
    # The awk command extracts Segment (S) lines and formats them as FASTA.
    # This is the canonical conversion used by Dragonflye and Minipolish.
    # -------------------------------------------------------------------------
    stage_banner "Stage 6 — GFA to FASTA conversion"
    DRAFT_ASSEMBLY="${ASSEMBLY_DIR}/assembly.fasta"

    if [[ ! -f "${DRAFT_ASSEMBLY}" ]]; then
        log_info "Converting GFA to FASTA..."
        awk '/^S/{print ">"$2"\n"$3}' "${GFA}" > "${DRAFT_ASSEMBLY}"
    else
        log_info "Draft FASTA exists — skipping."
    fi

    [[ -s "${DRAFT_ASSEMBLY}" ]] || die "GFA→FASTA conversion produced an empty file."
    N_CONTIGS=$(grep -c "^>" "${DRAFT_ASSEMBLY}")
    log_info "Draft assembly: ${N_CONTIGS} contig(s)"

    # -------------------------------------------------------------------------
    # Stage 7: Racon polishing — 4 rounds
    # Each round:
    #   a. Map filtered reads to current assembly (minimap2 map-ont)
    #   b. Polish with Racon using the read-to-assembly mappings
    # 4 rounds validated by Wick et al. 2023 for Miniasm assemblies.
    # Reference: Vaser et al. 2017, Genome Research (DOI: 10.1101/gr.214270.116)
    # -------------------------------------------------------------------------
    stage_banner "Stage 7 — Racon Polishing (${RACON_ROUNDS} rounds)"
    CURRENT_ASSEMBLY="${DRAFT_ASSEMBLY}"

    for ROUND in $(seq 1 "${RACON_ROUNDS}"); do
        log_info "Racon round ${ROUND} of ${RACON_ROUNDS}..."
        ROUND_MAPPINGS="${POLISH_DIR}/round${ROUND}_mappings.paf"
        ROUND_POLISHED="${POLISH_DIR}/round${ROUND}_polished.fasta"

        if [[ ! -f "${ROUND_POLISHED}" ]]; then
            log_info "  Mapping reads (minimap2 map-ont) — round ${ROUND}..."
            run_cmd "${LOG}" minimap2 \
                -x map-ont \
                -t "${THREADS}" \
                "${CURRENT_ASSEMBLY}" \
                "${FILTERED}" \
                > "${ROUND_MAPPINGS}"

            log_info "  Running Racon — round ${ROUND}..."
            run_cmd "${LOG}" racon \
                --threads "${THREADS}" \
                "${FILTERED}" \
                "${ROUND_MAPPINGS}" \
                "${CURRENT_ASSEMBLY}" \
                > "${ROUND_POLISHED}"

            # Remove intermediate PAF (large) after each round
            rm -f "${ROUND_MAPPINGS}"
        else
            log_info "  Round ${ROUND} polished file exists — skipping."
        fi

        [[ -s "${ROUND_POLISHED}" ]] || die "Racon round ${ROUND} produced empty output."
        CURRENT_ASSEMBLY="${ROUND_POLISHED}"
    done

    # Final polished assembly
    POLISHED_ASSEMBLY="${POLISH_DIR}/final_polished.fasta"
    cp "${CURRENT_ASSEMBLY}" "${POLISHED_ASSEMBLY}"
    log_info "Final polished assembly (after ${RACON_ROUNDS} rounds): ${POLISHED_ASSEMBLY}"

    # -------------------------------------------------------------------------
    # Stage 8: Taxonomic classification — Kraken2
    # -------------------------------------------------------------------------
    run_kraken2 \
        "${POLISHED_ASSEMBLY}" \
        "${TAXONOMY_DIR}" \
        "${KRAKEN2_DB}" \
        "${THREADS}" \
        "${KRAKEN2_CONFIDENCE}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 9: AMR gene detection — Abricate
    # -------------------------------------------------------------------------
    run_abricate \
        "${POLISHED_ASSEMBLY}" \
        "${AMR_DIR}" \
        "${ABRICATE_DATABASES}" \
        "${ABRICATE_MINID}" \
        "${ABRICATE_MINCOV}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 10: Assembly QC — QUAST
    # -------------------------------------------------------------------------
    run_quast \
        "${POLISHED_ASSEMBLY}" \
        "${QA_DIR}" \
        "${THREADS}" \
        "${QUAST_MIN_CONTIG}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 11: Genome annotation — Prokka
    # -------------------------------------------------------------------------
    run_prokka \
        "${POLISHED_ASSEMBLY}" \
        "${ANNOTATION_DIR}" \
        "${SAMPLE}" \
        "${THREADS}" \
        "${LOG}"

    # -------------------------------------------------------------------------
    # Stage 12: Circular genome maps — pyCirclize
    # -------------------------------------------------------------------------
    run_circular_map \
        "${ANNOTATION_DIR}/${SAMPLE}.gbk" \
        "${CIRCULAR_DIR}" \
        "${SAMPLE}" \
        "${LIB_DIR}" \
        "${LOG}"

    echo "[PIPELINE2 END $(date '+%Y-%m-%d %H:%M:%S')] Sample: ${SAMPLE} — COMPLETE" | tee -a "${LOG}"
    log_info "All stages complete for: ${SAMPLE}"

done < <(detect_barcodes "${FASTQ_DIR}")

# =============================================================================
# Stage 13: Aggregate MultiQC report
# =============================================================================
run_multiqc \
    "${PIPELINE_RESULTS}" \
    "${PIPELINE_RESULTS}/multiqc" \
    "${PIPELINE_NAME}"

echo ""
echo -e "${_GREEN}${_BOLD}╔═══════════════════════════════════════════════════════════╗${_RESET}"
echo -e "${_GREEN}${_BOLD}║  Pipeline 2 (Miniasm + Racon) — ALL SAMPLES COMPLETE      ║${_RESET}"
echo -e "${_GREEN}${_BOLD}╚═══════════════════════════════════════════════════════════╝${_RESET}"
echo -e "  Results : ${_BOLD}${PIPELINE_RESULTS}${_RESET}"
echo -e "  Report  : ${_BOLD}${PIPELINE_RESULTS}/multiqc/multiqc_report.html${_RESET}"
echo ""
