# UCLan Workshop 2026 — Nanopore Bacterial Whole Genome Sequencing

Three reproducible bash pipelines for end-to-end analysis of Oxford Nanopore bacterial WGS data, comparing three assembly strategies side by side.

---

## Contents

- [Overview](#overview)
- [Dataset](#dataset)
- [Prerequisites](#prerequisites)
- [One-time Setup](#one-time-setup)
- [Configuration](#configuration)
- [Running the Pipelines](#running-the-pipelines)
- [Run Example](#run-example)
- [Output Structure](#output-structure)
- [Pipeline Comparison](#pipeline-comparison)
- [Troubleshooting](#troubleshooting)
- [References](#references)

---

## Overview

This workshop compares **three Nanopore bacterial genome assembly strategies**, all sharing the same QC, taxonomy, AMR, annotation, and reporting stages. Only the assembly and polishing tools differ.

| | Pipeline 1 | Pipeline 2 | Pipeline 3 |
|---|---|---|---|
| **Assembler** | Flye | Miniasm + Minimap2 | Raven |
| **Polisher** | Medaka | Racon × 4 | None (internal) |
| **Speed** | Medium | Fastest | Fast |
| **Accuracy** | Highest | Medium | High |
| **Memory** | Medium | Low | Lowest |
| **Best for** | Complete genomes | Rapid/low-resource | R10.4.1 Q20+ reads |

**Shared stages across all three pipelines:**

```
Read QC  →  Assembly  →  Polishing  →  Taxonomy  →  AMR  →  Assembly QC  →  Annotation  →  Circular Maps  →  Report
(NanoStat    (varies)     (varies)    (Kraken2)   (Abric.)    (QUAST)       (Prokka)      (pyCirclize)     (MultiQC)
 NanoPlot)
```

---

## Dataset

| Property | Value |
|---|---|
| Flow cell | FBD09299 (R10.4.1) |
| Chemistry | V14 kit, HAC basecalling |
| Format | FASTQ (gzipped chunks per barcode) |
| Samples | 4 bacterial isolates |

**Samples:**

| Barcode | Sample ID |
|---|---|
| barcode01 | SKLC15 |
| barcode02 | SKSDP7 |
| barcode03 | SKSWH8 |
| barcode04 | SKCCM3 |

---

## Prerequisites

**Required before setup:**

- Linux or macOS (tested on Linux 5.15+)
- [Mambaforge](https://github.com/conda-forge/miniforge/releases) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html) installed
- ~15 GB free disk space (8 GB Kraken2 database + results)
- Internet connection for `setup.sh`

**Check mamba is available:**

```bash
mamba --version
# If not found, install Mambaforge:
# wget https://github.com/conda-forge/miniforge/releases/latest/download/Mambaforge-Linux-x86_64.sh
# bash Mambaforge-Linux-x86_64.sh
```

---

## One-time Setup

Run **once** on each new PC. This creates the conda environment, installs all tools (pinned versions), downloads the Kraken2 database, and updates Abricate databases.

```bash
cd /mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore
bash setup.sh
```

`setup.sh` will:

1. Create the `nanopore-wgs-bacteria` conda environment from `envs/environment.yml`
2. Install Medaka 1.11.3 and pyCirclize 1.7.1 via pip (inside the environment)
3. Download the **Kraken2 Standard 8 GB** pre-built database (~8 GB)
4. Update all Abricate databases (CARD, NCBI, ResFinder, etc.)
5. Write the Kraken2 database path into `config/config.sh` automatically

Expected runtime: **10–30 minutes** depending on internet speed (mostly database download).

---

## Configuration

**`config/config.sh` is the only file you need to edit when moving to a different PC.**

```bash
nano config/config.sh
```

Key settings:

```bash
# Input data location
FASTQ_DIR="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/FASTQ_Pass_Files"

# Where results are written
RESULTS_DIR="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/results"

# CPU threads (set to number of available cores)
THREADS=8

# Kraken2 database (auto-set by setup.sh — change if DB is elsewhere)
KRAKEN2_DB="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/databases/kraken2/k2_standard_08gb"

# Medaka model — must match your flow cell + basecaller
# R10.4.1 + V14 + HAC  → r1041_e82_400bps_hac_g632
# R10.4.1 + V14 + SUP  → r1041_e82_400bps_sup_g615
# R9.4.1  + HAC        → r941_min_hac_g507
MEDAKA_MODEL="r1041_e82_400bps_hac_g632"
```

**To check which Medaka models are available:**

```bash
conda activate nanopore-wgs-bacteria
medaka tools list_models
```

---

## Running the Pipelines

**Always activate the conda environment first:**

```bash
conda activate nanopore-wgs-bacteria
```

**Then run any or all three pipelines:**

```bash
# Pipeline 1: Flye + Medaka  (recommended — highest accuracy)
bash pipelines/pipeline1_flye_medaka.sh

# Pipeline 2: Miniasm + Racon  (fastest — good for rapid screening)
bash pipelines/pipeline2_miniasm_racon.sh

# Pipeline 3: Raven  (no external polishing — lowest memory use)
bash pipelines/pipeline3_raven.sh
```

Pipelines are independent and can be run in any order. Each writes to its own subdirectory under `results/`.

---

## Run Example

The following is a complete walkthrough running Pipeline 1 on the four workshop samples.

### Step 1 — Activate environment

```bash
conda activate nanopore-wgs-bacteria
```

### Step 2 — Verify your config

```bash
cat config/config.sh
```

Expected output (key lines):

```
FASTQ_DIR="/mnt/SP/uclan/workshop-2026/SK-WGS-Bacteria-Nanopore/FASTQ_Pass_Files"
THREADS=8
KRAKEN2_DB="...../databases/kraken2/k2_standard_08gb"
MEDAKA_MODEL="r1041_e82_400bps_hac_g632"
```

### Step 3 — Run Pipeline 1

```bash
bash pipelines/pipeline1_flye_medaka.sh
```

**Expected console output (abbreviated):**

```
UCLan Workshop 2026 — Pipeline1_Flye_Medaka
Assembler : Flye (--nano-hq, R10.4.1 Q20+ reads)
Polisher  : Medaka (model: r1041_e82_400bps_hac_g632)
Samples   : 4

────────────────────────────────────────
  SAMPLE: barcode01-SKLC15
────────────────────────────────────────

════════════════════════════════════════
  STAGE: Stage 1 — Merge FASTQ Chunks
════════════════════════════════════════
[INFO 2026-05-06 10:02:11] Merging 20 FASTQ chunk(s) from .../barcode01-SKLC15

════════════════════════════════════════
  STAGE: Stage 2 — Filter Reads (seqkit)
════════════════════════════════════════
[INFO 2026-05-06 10:02:45] Filtering reads: min length=500bp, min quality=Q8
[INFO 2026-05-06 10:02:58] Reads passing filter: 124382

════════════════════════════════════════
  STAGE: Stage 4 — Assembly (Flye)
════════════════════════════════════════
[CMD 2026-05-06 10:03:01] flye --nano-hq filtered.fastq --out-dir flye/ --threads 8 --genome-size 5m
...
[INFO 2026-05-06 10:14:33] Draft assembly: .../02_assembly/flye/assembly.fasta

════════════════════════════════════════
  STAGE: Stage 5 — Polishing (Medaka)
════════════════════════════════════════
[INFO 2026-05-06 10:14:34] Mapping reads to draft assembly (mini_align)...
[INFO 2026-05-06 10:17:22] Running Medaka consensus (model: r1041_e82_400bps_hac_g632)...
[INFO 2026-05-06 10:24:10] Stitching Medaka consensus...
[INFO 2026-05-06 10:24:18] Polished assembly: .../03_polishing/consensus.fasta

════════════════════════════════════════
  STAGE: Taxonomic Classification — Kraken2
════════════════════════════════════════
[INFO] Top Kraken2 hits:
  94.21%  Klebsiella pneumoniae
   3.12%  Klebsiella variicola

════════════════════════════════════════
  STAGE: AMR Gene Detection — Abricate
════════════════════════════════════════
[INFO] card:   12 AMR gene hit(s)
[INFO] ncbi:    9 AMR gene hit(s)
[INFO] resfinder: 11 AMR gene hit(s)

════════════════════════════════════════
  STAGE: Assembly QC — QUAST
════════════════════════════════════════
[INFO] QUAST summary:
  # contigs       1
  Total length    5,412,891
  N50             5,412,891
  Largest contig  5,412,891

════════════════════════════════════════
  STAGE: Genome Annotation — Prokka
════════════════════════════════════════
[INFO] Annotation: CDS=5124  rRNA=22  tRNA=86

════════════════════════════════════════
  STAGE: Circular Genome Maps — pyCirclize
════════════════════════════════════════
[INFO] PNG: .../08_circular_maps/circular_map_01_contig_1.png
[INFO] SVG: .../08_circular_maps/circular_map_01_contig_1.svg

[PIPELINE1 END 2026-05-06 10:31:04] Sample: barcode01-SKLC15 — COMPLETE

... (repeats for barcode02, barcode03, barcode04)

╔═════════════════════════════════════════════════════╗
║  Pipeline 1 (Flye + Medaka) — ALL SAMPLES COMPLETE  ║
╚═════════════════════════════════════════════════════╝
  Results : .../results/pipeline1_flye_medaka
  Report  : .../results/pipeline1_flye_medaka/multiqc/multiqc_report.html
```

### Step 4 — View the MultiQC report

```bash
# Open in browser (if running on a desktop Linux)
xdg-open results/pipeline1_flye_medaka/multiqc/multiqc_report.html

# Or copy to a local machine for viewing
scp user@server:".../results/pipeline1_flye_medaka/multiqc/multiqc_report.html" ~/Desktop/
```

### Step 5 — View circular genome maps

```bash
ls results/pipeline1_flye_medaka/barcode01-SKLC15/08_circular_maps/

# circular_map_01_contig_1.png      ← 300 DPI PNG (for publications)
# circular_map_01_contig_1.svg      ← Scalable SVG (for editing in Inkscape)
```

### Step 6 — Run Pipelines 2 and 3 for comparison

```bash
bash pipelines/pipeline2_miniasm_racon.sh
bash pipelines/pipeline3_raven.sh
```

---

## Output Structure

After running all three pipelines, results are organised as follows:

```
results/
├── pipeline1_flye_medaka/
│   ├── pipeline1_run.log                    ← tool versions + timestamps
│   ├── barcode01-SKLC15/
│   │   ├── run.log                          ← all commands + output for this sample
│   │   ├── work/
│   │   │   ├── merged.fastq.gz              ← merged FASTQ chunks
│   │   │   └── filtered.fastq               ← reads after length/quality filter
│   │   ├── 01_qc/
│   │   │   ├── nanostat_report.txt          ← read summary statistics
│   │   │   └── NanoPlot-report.html         ← interactive QC plots
│   │   ├── 02_assembly/
│   │   │   └── flye/
│   │   │       ├── assembly.fasta           ← Flye draft assembly
│   │   │       └── assembly_info.txt        ← contig coverage + circularity
│   │   ├── 03_polishing/
│   │   │   └── consensus.fasta              ← Medaka-polished final assembly
│   │   ├── 04_taxonomy/
│   │   │   ├── kraken2_report.txt           ← per-taxon read counts
│   │   │   └── kraken2_output.txt           ← per-contig classification
│   │   ├── 05_amr/
│   │   │   ├── abricate_card.tsv            ← CARD AMR hits
│   │   │   ├── abricate_ncbi.tsv            ← NCBI AMRFinder hits
│   │   │   ├── abricate_resfinder.tsv       ← ResFinder hits
│   │   │   └── abricate_summary.tsv         ← merged summary across databases
│   │   ├── 06_assembly_qc/
│   │   │   ├── report.txt                   ← QUAST text summary
│   │   │   └── report.html                  ← QUAST interactive report
│   │   ├── 07_annotation/
│   │   │   ├── barcode01-SKLC15.gbk         ← GenBank (input to circular maps)
│   │   │   ├── barcode01-SKLC15.gff         ← GFF3 feature annotations
│   │   │   ├── barcode01-SKLC15.faa         ← protein FASTA
│   │   │   └── barcode01-SKLC15.txt         ← Prokka annotation summary
│   │   └── 08_circular_maps/
│   │       ├── circular_map_01_contig_1.png ← 300 DPI publication figure
│   │       └── circular_map_01_contig_1.svg ← editable SVG
│   ├── barcode02-SKSDP7/  ...
│   ├── barcode03-SKSWH8/  ...
│   ├── barcode04-SKCCM3/  ...
│   └── multiqc/
│       └── multiqc_report.html              ← aggregate report for all samples
│
├── pipeline2_miniasm_racon/   (same structure — draft assemblies may have multiple contigs)
└── pipeline3_raven/           (same structure — no 03_polishing directory)
```

**Key output files per sample:**

| File | Description |
|---|---|
| `03_polishing/consensus.fasta` | Final assembly (P1) — use for downstream analysis |
| `03_polishing/final_polished.fasta` | Final assembly (P2) — Racon × 4 rounds |
| `02_assembly/assembly.fasta` | Final assembly (P3) — Raven with internal polish |
| `05_amr/abricate_summary.tsv` | All AMR hits across databases in one table |
| `07_annotation/*.gbk` | GenBank file — open in Artemis, Geneious, or SnapGene |
| `08_circular_maps/*.png` | Circular genome map — ready for publication |
| `multiqc/multiqc_report.html` | Open in browser — interactive summary of all QC |

---

## Pipeline Comparison

After running all three pipelines, compare assembly quality with:

```bash
# Compare N50, total length, and contig count across pipelines for one sample
for p in pipeline1_flye_medaka pipeline2_miniasm_racon pipeline3_raven; do
    echo "=== ${p} — barcode01-SKLC15 ==="
    grep -E "N50|Total length|# contigs" \
        "results/${p}/barcode01-SKLC15/06_assembly_qc/report.txt" 2>/dev/null || \
    grep -E "N50|Total length|# contigs" \
        "results/${p}/barcode01-SKLC15/05_assembly_qc/report.txt" 2>/dev/null
    echo ""
done
```

**Interpreting results:**

| Metric | What to look for |
|---|---|
| `# contigs = 1` | Complete circular chromosome — ideal |
| `N50 ≈ genome size` | Complete assembly — all sequence in one contig |
| `Total length` | Should be ~5 Mb for most bacteria |
| `Largest contig` | Should match total length for a complete genome |

**AMR comparison across pipelines:**

```bash
# See if all three pipelines agree on AMR gene calls
for p in pipeline1_flye_medaka pipeline2_miniasm_racon pipeline3_raven; do
    echo "=== ${p} — barcode01-SKLC15 (CARD) ==="
    awk -F'\t' 'NR>1 {print $6}' \
        "results/${p}/barcode01-SKLC15/05_amr/abricate_card.tsv" | sort
    echo ""
done
```

---

## Troubleshooting

**`conda activate nanopore-wgs-bacteria` fails**

```bash
# Re-run setup.sh — the environment may not have been created
bash setup.sh
```

**`medaka: command not found` after activation**

```bash
# Medaka is installed via pip — reinstall inside the environment
conda activate nanopore-wgs-bacteria
pip install medaka==1.11.3
```

**`Kraken2 database not found`**

```bash
# Check the path in config.sh matches where setup.sh downloaded the database
ls databases/kraken2/k2_standard_08gb/hash.k2d
# If missing, re-run: bash setup.sh
```

**`No reads passed the quality/length filter`**

```bash
# Relax the filter thresholds in config/config.sh:
MIN_READ_LENGTH=200   # default 500
MIN_READ_QUALITY=5    # default 8
```

**`Miniasm produced an empty GFA`** (Pipeline 2 only)

Low coverage is the most common cause. Check read count after filtering:

```bash
seqkit stats results/pipeline2_miniasm_racon/barcode02-SKSDP7/work/filtered.fastq
```

Minimum ~40× coverage is needed (for a 5 Mb genome: ~200,000 reads × mean 1 kb = 40×).

**Raven checkpoint files left in working directory**

```bash
# Raven checkpoint files (.cereal) are disabled in the pipeline.
# If you see them from a manual run, delete with:
rm -f *.cereal
```

**pyCirclize fails with `ImportError`**

```bash
conda activate nanopore-wgs-bacteria
pip install pycirclize==1.7.1 biopython==1.84
```

**Resuming a partially completed pipeline**

All stages check for existing output files before running — simply re-run the same pipeline script. Completed stages are skipped automatically:

```bash
bash pipelines/pipeline1_flye_medaka.sh
# "[INFO] Flye assembly exists — skipping."
```

**Running on a new PC**

1. Edit `config/config.sh` — update `FASTQ_DIR`, `RESULTS_DIR`, and `THREADS`
2. Run `bash setup.sh` — recreates the environment and downloads databases
3. Run pipelines as normal

---

## References

Full citations with DOIs are in [`docs/references/pipeline_literature_review.md`](docs/references/pipeline_literature_review.md).

**Key tools:**

| Tool | Reference |
|---|---|
| Flye | Kolmogorov et al. 2019, *Nature Biotechnology* — DOI: [10.1038/s41587-019-0072-8](https://doi.org/10.1038/s41587-019-0072-8) |
| Medaka | Oxford Nanopore Technologies — [github.com/nanoporetech/medaka](https://github.com/nanoporetech/medaka) |
| Miniasm + Minimap2 | Li 2016, *Bioinformatics* — DOI: [10.1093/bioinformatics/btw152](https://doi.org/10.1093/bioinformatics/btw152) |
| Racon | Vaser et al. 2017, *Genome Research* — DOI: [10.1101/gr.214270.116](https://doi.org/10.1101/gr.214270.116) |
| Raven | Vaser & Šikić 2021, *Nature Computational Science* — DOI: [10.1038/s43588-021-00073-4](https://doi.org/10.1038/s43588-021-00073-4) |
| NanoStat / NanoPlot | De Coster et al. 2023, *Bioinformatics* — DOI: [10.1093/bioinformatics/btad311](https://doi.org/10.1093/bioinformatics/btad311) |
| Kraken2 | Wood et al. 2019, *Genome Biology* — DOI: [10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0) |
| Abricate | Seemann T. — [github.com/tseemann/abricate](https://github.com/tseemann/abricate) |
| QUAST | Gurevich et al. 2013, *Bioinformatics* — DOI: [10.1093/bioinformatics/btt086](https://doi.org/10.1093/bioinformatics/btt086) |
| Prokka | Seemann 2014, *Bioinformatics* — DOI: [10.1093/bioinformatics/btu153](https://doi.org/10.1093/bioinformatics/btu153) |
| pyCirclize | Shimoyama 2023, *JOSS* — DOI: [10.21105/joss.05186](https://doi.org/10.21105/joss.05186) |
| MultiQC | Ewels et al. 2016, *Bioinformatics* — DOI: [10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) |

---

*UCLan Workshop 2026 · Nanopore Bacterial WGS · Pipeline design validated against Hybracter (DOI: 10.1099/mgen.0.001244), Dragonflye (github.com/rpetit3/dragonflye), and Wick et al. 2023 (DOI: 10.1371/journal.pcbi.1010905)*
# ONT-WGS
