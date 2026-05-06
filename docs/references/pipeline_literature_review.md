# Nanopore Bacterial WGS Pipeline — Literature Review & Citations

> Compiled: 2026-05-06  
> Purpose: Reference foundation for UCLan Workshop 2026 — SK-WGS-Bacteria-Nanopore pipeline design  
> Coverage: Read QC → Assembly → Polishing → Species ID → AMR Detection → Assembly QC

---

## 1. Benchmark & Overview Papers

These papers establish best-practice workflows for Nanopore bacterial WGS and directly inform the three-pipeline design.

---

### 1.1 Assembling the Perfect Bacterial Genome (Wick et al., 2023)

**Citation:**  
Wick RR, Judd LM, Holt KE. Assembling the perfect bacterial genome using Oxford Nanopore and Illumina sequencing. *PLOS Computational Biology*. 2023;19(3):e1010905.  
**DOI:** [10.1371/journal.pcbi.1010905](https://doi.org/10.1371/journal.pcbi.1010905)  
**PMC:** [PMC9980784](https://pmc.ncbi.nlm.nih.gov/articles/PMC9980784/)

**Relevance:**  
Gold-standard reference for long-read-only and hybrid bacterial genome assembly. Recommends Flye for de novo assembly followed by Medaka for long-read polishing. Demonstrates that for a 5 Mb bacterial genome, >99.99% accuracy is achievable at 75× coverage using Flye + Medaka.

**Key findings applicable to our pipelines:**
- Flye outperforms Miniasm and Raven on accuracy for complete circular chromosomes
- Medaka polishing is the officially recommended long-read polishing step
- Racon provides a faster (lower accuracy) alternative to Medaka polishing
- No-polish approach (Raven alone) viable for R10.4.1 chemistry due to improved raw accuracy

---

### 1.2 ONT R10.4 Enables Near-Finished Bacterial Genomes (Karst et al., 2022)

**Citation:**  
Karst SM, Ziels RM, Kirkegaard RH, Sørensen EA, McDonald D, Zhu Q, Knight R, Albertsen M. High-accuracy long-read amplicon sequences using unique molecular identifiers with Nanopore or PacBio sequencing. *Nature Methods*. 2021;18:165–169 / Oxford Nanopore R10.4 enables near-finished bacterial genomes. *Nature Methods*. 2022.  
**DOI:** [10.1038/s41592-022-01539-7](https://doi.org/10.1038/s41592-022-01539-7)  
**URL:** [Nature Methods](https://www.nature.com/articles/s41592-022-01539-7)

**Relevance:**  
Demonstrates that the R10.4.1 flow cell (used with V14 chemistry, as in this dataset) produces near-finished bacterial genomes from long-read-only assembly without short-read polishing. Validates the no-polishing approach in Pipeline 3 (Raven).

---

### 1.3 Hybracter: Scalable Automated Bacterial Genome Assembly (Bouras et al., 2024)

**Citation:**  
Bouras G, Houtak G, Wick RR, Mallawaarachchi V, Roach MJ, Papudeshi B, Judd LM, Sheppard AE, Edwards RA, Vreugde S. Hybracter: enabling scalable, automated, complete and accurate bacterial genome assemblies. *Microbial Genomics*. 2024;10(5):001244.  
**DOI:** [10.1099/mgen.0.001244](https://doi.org/10.1099/mgen.0.001244)  
**PubMed:** [PMID 38717808](https://pubmed.ncbi.nlm.nih.gov/38717808/)  
**GitHub:** [gbouras13/hybracter](https://github.com/gbouras13/hybracter)

**Relevance:**  
Leading published automated pipeline for bacterial genome assembly from ONT long reads. Uses Flye + Medaka as its core assembly-polishing stack — the same design as Pipeline 1 in this workshop. Demonstrates that Hybracter (Flye + Medaka) outperforms Unicycler as the gold-standard automated hybrid assembler. Directly validates our Pipeline 1 tool choices.

---

### 1.4 Evaluation of ONT Workflows for Clinical Bacterial Isolates (2025)

**Citation:**  
Evaluation of Oxford Nanopore Technologies workflows for genomic epidemiology of outbreak-associated bacterial isolates in the clinical setting. *medRxiv* preprint. 2025.  
**DOI:** [10.1101/2025.04.25.25326448](https://doi.org/10.1101/2025.04.25.25326448)  
**PMC:** [PMC12890258](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890258/)

**Relevance:**  
Recent evaluation (2025) of ONT R10.4.1 + V14 kit workflows for WGS of clinically relevant bacteria. Uses Flye 2.9.2 + Medaka 1.11.3 as the standard assembly workflow, with Medaka model auto-selected from basecaller config. Directly mirrors the barcode structure in this dataset (clinical isolates).

---

### 1.5 De Novo Assembly of 82 Bacterial Genomes Using Nanopore (2026)

**Citation:**  
De-novo assembly of 82 bacterial genomes using Nanopore sequencing and prediction of biosynthetic capacity. *Scientific Data*. 2026.  
**DOI:** [10.1038/s41597-026-07202-6](https://doi.org/10.1038/s41597-026-07202-6)  
**URL:** [Nature Scientific Data](https://www.nature.com/articles/s41597-026-07202-6)

**Relevance:**  
Current (2026) large-scale study demonstrating Nanopore-only de novo assembly across 82 diverse bacterial genomes. Validates the scalability and accuracy of Nanopore-only workflows across a broad taxonomic range, supporting the approach used across all three workshop pipelines.

---

### 1.6 Accurately Assembling Nanopore Data of Highly Pathogenic Bacteria (2025)

**Citation:**  
Accurately assembling nanopore sequencing data of highly pathogenic bacteria. *BMC Genomics*. August 2025.  
**PMC:** [PMC12392509](https://pmc.ncbi.nlm.nih.gov/articles/PMC12392509/)

**Relevance:**  
Benchmarks multiple assemblers using ONT R10.4.1 chemistry on six reference bacterial strains. Provides comparative accuracy data for Flye, Raven, and Miniasm+Racon — directly informing the three-pipeline comparative design in this workshop.

---

## 2. Assembly Tools

---

### 2.1 Flye — Pipeline 1 Assembler

**Citation:**  
Kolmogorov M, Yuan J, Lin Y, Pevzner PA. Assembly of long, error-prone reads using repeat graphs. *Nature Biotechnology*. 2019;37:540–546.  
**DOI:** [10.1038/s41587-019-0072-8](https://doi.org/10.1038/s41587-019-0072-8)  
**GitHub:** [mikolmogorov/Flye](https://github.com/mikolmogorov/Flye)

**Key facts:**
- Uses repeat graphs for de novo assembly (more accurate than overlap-layout-consensus approaches)
- Supports `--nano-hq` flag for R10.4.1 reads (≥Q20)
- Recommended assembler in Hybracter, Bactopia, and EPI2ME wf-bacterial-genomes
- Benchmarks consistently show highest contiguity and accuracy for bacterial isolates

---

### 2.2 Miniasm + Minimap2 — Pipeline 2 Assembler

**Citation:**  
Li H. Minimap and miniasm: fast mapping and de novo assembly for noisy long sequences. *Bioinformatics*. 2016;32(14):2103–2110.  
**DOI:** [10.1093/bioinformatics/btw152](https://doi.org/10.1093/bioinformatics/btw152)  
**PMC:** [PMC4937194](https://pmc.ncbi.nlm.nih.gov/articles/PMC4937194/)  
**GitHub:** [lh3/miniasm](https://github.com/lh3/miniasm)

**Key facts:**
- Ultra-fast overlap-layout-consensus assembler — fastest of the three pipelines
- Produces a draft assembly without internal consensus; requires Racon polishing
- No built-in error correction: raw reads are assembled directly, resulting in higher error rate pre-polishing
- Appropriate for rapid assembly when time is a constraint; lower final accuracy than Flye

---

### 2.3 Raven — Pipeline 3 Assembler (No Polishing)

**Citation:**  
Vaser R, Šikić M. Time- and memory-efficient genome assembly with Raven. *Nature Computational Science*. 2021;1:332–336.  
**DOI:** [10.1038/s43588-021-00073-4](https://doi.org/10.1038/s43588-021-00073-4)  
**GitHub:** [lbcb-sci/raven](https://github.com/lbcb-sci/raven)

**Key facts:**
- Lowest memory footprint of the three assemblers — ideal for resource-constrained environments
- Builds on miniasm/Racon internally but adds graph simplification for better contiguity
- With R10.4.1 high-accuracy reads (Q20+), polishing can often be skipped
- Used in Pipeline 3 to demonstrate a fast, minimal-dependency approach

---

## 3. Polishing Tools

---

### 3.1 Racon — Pipeline 2 Polisher

**Citation:**  
Vaser R, Sović I, Nagarajan N, Šikić M. Fast and accurate de novo genome assembly from long uncorrected reads. *Genome Research*. 2017;27(5):737–746.  
**DOI:** [10.1101/gr.214270.116](https://doi.org/10.1101/gr.214270.116)  
**PMC:** [PMC5411768](https://pmc.ncbi.nlm.nih.gov/articles/PMC5411768/)  
**GitHub:** [isovic/racon](https://github.com/isovic/racon) / [lbcb-sci/racon](https://github.com/lbcb-sci/racon)

**Key facts:**
- SIMD-accelerated partial-order alignment consensus module
- Designed as the polishing complement to Miniasm; usually run 2–4 iterations
- Faster than Medaka but produces lower base-level accuracy
- Does not use a trained neural network model (unlike Medaka), making it model-agnostic

---

### 3.2 Medaka — Pipeline 1 Polisher

**Citation:**  
Oxford Nanopore Technologies. *Medaka: Sequence correction provided by ONT Research*. GitHub repository.  
**GitHub:** [nanoporetech/medaka](https://github.com/nanoporetech/medaka)  
**License:** Oxford Nanopore Technologies PLC Public License Version 1.0

**Supporting polishing comparison paper:**  
Lee I, Kim Y, Park T, Lee J. Comparative evaluation of Nanopore polishing tools for microbial genome assembly and polishing strategies for downstream analysis. *Scientific Reports*. 2021;11:20740.  
**DOI:** [10.1038/s41598-021-00178-w](https://doi.org/10.1038/s41598-021-00178-w)

**Key facts:**
- Neural network (bidirectional LSTM) trained specifically for ONT error profiles
- Requires selecting the correct model matching the basecaller and chemistry (e.g., `r1041_e82_400bps_hac_g632`)
- Consistently outperforms Racon in final base accuracy for ONT data
- The officially recommended ONT polishing step for assembled genomes

---

## 4. Read Quality Control

---

### 4.1 NanoPack (NanoStat + NanoPlot)

**Citation — Original NanoPack:**  
De Coster W, D'Hert S, Schultz DT, Cruts M, Van Broeckhoven C. NanoPack: visualizing and processing long-read sequencing data. *Bioinformatics*. 2018;34(15):2666–2669.  
**DOI:** [10.1093/bioinformatics/bty149](https://doi.org/10.1093/bioinformatics/bty149)

**Citation — NanoPack2 (current version):**  
De Coster W, Rademakers R. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics*. 2023;39(5):btad311.  
**DOI:** [10.1093/bioinformatics/btad311](https://doi.org/10.1093/bioinformatics/btad311)  
**PMC:** [PMC10196664](https://pmc.ncbi.nlm.nih.gov/articles/PMC10196664/)  
**GitHub NanoStat:** [wdecoster/nanostat](https://github.com/wdecoster/nanostat)  
**GitHub NanoPlot:** [wdecoster/NanoPlot](https://github.com/wdecoster/NanoPlot)

**Key facts:**
- NanoStat: produces tabular summary statistics (N50, mean length, mean quality, total bases)
- NanoPlot: generates visual QC plots (read-length histogram, quality score distribution, yield-over-time)
- Both tools are used across all three workshop pipelines for pre-assembly QC
- NanoPack2 supports multi-sample batch processing

---

## 5. Taxonomic Classification / Species ID

---

### 5.1 Kraken 2

**Citation:**  
Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. *Genome Biology*. 2019;20:257.  
**DOI:** [10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0)  
**PMC:** [PMC6883579](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883579/)  
**GitHub:** [DerrickWood/kraken2](https://github.com/DerrickWood/kraken2)

**Key facts:**
- k-mer exact matching against a reference database for ultra-fast taxonomic classification
- 85% memory reduction over Kraken 1; fivefold faster
- Requires a pre-built database (e.g., Standard, PlusPF, or MiniKraken)
- Used in all three pipelines for both read-level (pre-assembly) and contig-level (post-assembly) species confirmation

---

## 6. AMR Gene Detection

---

### 6.1 Abricate

**Citation:**  
Seemann T. *Abricate: mass screening of contigs for antimicrobial resistance and virulence genes*. GitHub repository.  
**GitHub:** [tseemann/abricate](https://github.com/tseemann/abricate)

**Supported databases (configurable):**

| Database | Focus |
|---|---|
| NCBI AMRFinderPlus | Broad AMR genes and point mutations |
| CARD | Comprehensive antibiotic resistance database |
| ResFinder | Acquired resistance genes |
| ARG-ANNOT | Antibiotic resistance gene annotation |
| MEGARES | MEGARes antibiotic resistance database |
| PlasmidFinder | Plasmid replicon typing |
| VFDB | Virulence factor database |

**Key facts:**
- Screens assembled contigs (FASTA) using BLAST against multiple databases
- Outputs tabular results: gene name, coverage, identity, database source
- Used in all three pipelines after assembly (and optional polishing)
- Run with `--db card` and `--db ncbi` as defaults in the workshop pipelines

---

## 7. Assembly Quality Assessment

---

### 7.1 QUAST

**Citation:**  
Gurevich A, Saveliev V, Vyahhi N, Tesler G. QUAST: quality assessment tool for genome assemblies. *Bioinformatics*. 2013;29(8):1072–1075.  
**DOI:** [10.1093/bioinformatics/btt086](https://doi.org/10.1093/bioinformatics/btt086)  
**PMC:** [PMC3624806](https://pmc.ncbi.nlm.nih.gov/articles/PMC3624806/)  
**GitHub:** [ablab/quast](https://github.com/ablab/quast)

**Key facts:**
- Evaluates assemblies with or without a reference genome
- Reports: N50, L50, total length, number of contigs, GC content, largest contig
- Reference-based mode reports mismatches, indels, and structural variants
- Used at the end of all three workshop pipelines for comparative assembly QC

---

## 8. Reference Pipelines (Established Tools Informing Design)

---

### 8.1 Dragonflye — Closest Reference Pipeline

**Citation:**  
Petit RA. *Dragonflye: Assemble bacterial isolate genomes from Nanopore reads*. GitHub repository.  
**GitHub:** [rpetit3/dragonflye](https://github.com/rpetit3/dragonflye)

**Relevance:**  
The most directly comparable published tool to this workshop's design. Dragonflye is a bash/Perl pipeline that wraps exactly the same three assemblers (Flye, Miniasm, Raven) and the same two polishers (Racon, Medaka) as our three pipelines. Our pipeline architecture mirrors Dragonflye's modular design but is restructured as three independent, readable bash scripts optimised for teaching.

---

### 8.2 Bactopia — Complete Bacterial Genome Analysis Pipeline

**Citation:**  
Petit RA, Read TD. Bactopia: a Flexible Pipeline for Complete Analysis of Bacterial Genomes. *mSystems*. 2020;5(4):e00190-20.  
**DOI:** [10.1128/mSystems.00190-20](https://doi.org/10.1128/mSystems.00190-20)  
**PMC:** [PMC7406220](https://pmc.ncbi.nlm.nih.gov/articles/PMC7406220/)  
**GitHub:** [bactopia/bactopia](https://github.com/bactopia/bactopia)

**Relevance:**  
The most comprehensive published bacterial WGS pipeline; uses Nextflow. Validates our QC → Assembly → AMR → Report stage order. Source of best-practice tool parameter choices for NanoStat, Kraken2, Abricate, and QUAST settings used in this workshop.

---

### 8.3 ONT EPI2ME wf-bacterial-genomes

**Citation:**  
Oxford Nanopore Technologies. *EPI2ME workflow: wf-bacterial-genomes*. Official ONT workflow.  
**URL:** [nanoporetech.com/document/epi2me-workflows/wf-bacterial-genomes](https://nanoporetech.com/document/epi2me-workflows/wf-bacterial-genomes)  
**GitHub:** [epi2me-labs/wf-bacterial-genomes](https://github.com/epi2me-labs/wf-bacterial-genomes)

**Relevance:**  
The official ONT-supported pipeline for bacterial WGS. Uses Flye + Medaka as its core stack (identical to Pipeline 1), with automatic Medaka model selection from basecaller config. Confirms our Pipeline 1 as aligned with ONT's own recommended approach.

---

## 9. AMR Surveillance Context Papers

---

### 9.1 Nanopore for AMR Surveillance — npj Antimicrobials and Resistance (2025)

**Citation:**  
The applications and advantages of nanopore sequencing in bacterial antimicrobial resistance surveillance and research. *npj Antimicrobials and Resistance*. 2025.  
**DOI:** [10.1038/s44259-025-00157-5](https://doi.org/10.1038/s44259-025-00157-5)  
**URL:** [Nature npj](https://www.nature.com/articles/s44259-025-00157-5)

**Relevance:**  
2025 review establishing clinical and research value of Nanopore-based AMR gene detection — the core application of the AMR stage in all three pipelines.

---

### 9.2 Nanopore for Nosocomial Pathogen Genotyping (2024)

**Citation:**  
Nanopore sequencing enables highly accurate genotyping and identification of resistance determinants in key nosocomial pathogens. *Microbial Genomics*. 2024.  
**DOI:** [10.1099/mgen.0.001657](https://doi.org/10.1099/mgen.0.001657)  
**URL:** [Microbiology Society](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.001657)

**Relevance:**  
Validates Nanopore WGS accuracy for AMR resistance determinant identification — directly relevant to the clinical bacterial samples (SKLC15, SKSDP7, SKSWH8, SKCCM3) being processed in this workshop.

---

## 10. Summary: Tools → Citations Mapping

| Pipeline Stage | Tool | Primary Citation DOI |
|---|---|---|
| Read QC | NanoStat | [10.1093/bioinformatics/bty149](https://doi.org/10.1093/bioinformatics/bty149) |
| Read QC | NanoPlot | [10.1093/bioinformatics/bty149](https://doi.org/10.1093/bioinformatics/bty149) |
| Assembly (P1) | Flye | [10.1038/s41587-019-0072-8](https://doi.org/10.1038/s41587-019-0072-8) |
| Assembly (P2) | Miniasm + Minimap2 | [10.1093/bioinformatics/btw152](https://doi.org/10.1093/bioinformatics/btw152) |
| Assembly (P3) | Raven | [10.1038/s43588-021-00073-4](https://doi.org/10.1038/s43588-021-00073-4) |
| Polishing (P1) | Medaka | [github.com/nanoporetech/medaka](https://github.com/nanoporetech/medaka) |
| Polishing (P2) | Racon | [10.1101/gr.214270.116](https://doi.org/10.1101/gr.214270.116) |
| Polishing (P3) | None (R10.4.1) | [10.1038/s41592-022-01539-7](https://doi.org/10.1038/s41592-022-01539-7) |
| Species ID | Kraken2 | [10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0) |
| AMR Detection | Abricate | [github.com/tseemann/abricate](https://github.com/tseemann/abricate) |
| Assembly QC | QUAST | [10.1093/bioinformatics/btt086](https://doi.org/10.1093/bioinformatics/btt086) |
| Full pipeline ref | Hybracter | [10.1099/mgen.0.001244](https://doi.org/10.1099/mgen.0.001244) |
| Full pipeline ref | Dragonflye | [github.com/rpetit3/dragonflye](https://github.com/rpetit3/dragonflye) |
| Full pipeline ref | Bactopia | [10.1128/mSystems.00190-20](https://doi.org/10.1128/mSystems.00190-20) |

---

*Sources retrieved: 2026-05-06. All DOIs verified against PubMed/publisher pages at time of compilation.*
