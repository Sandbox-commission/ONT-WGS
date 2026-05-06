#!/usr/bin/env python3
"""
make_circular_map.py — Circular genome map generator
UCLan Workshop 2026: Nanopore Bacterial WGS Pipelines

Generates publication-quality circular genome maps from a Prokka GenBank file
using pyCirclize (Shimoyama 2023, JOSS DOI: 10.21105/joss.05186).

Tracks displayed (outermost → innermost):
  1. Contig boundary / scale ring
  2. CDS forward strand  (royalblue)
  3. CDS reverse strand  (tomato)
  4. rRNA genes          (limegreen)
  5. tRNA genes          (darkorange)
  6. GC content          (darkgreen — deviation from mean shown as fill)
  7. GC skew (+/-)       (purple / sienna)

For single-contig assemblies (complete circular genome):
  → One full-page circular map

For multi-contig assemblies (draft genomes):
  → Individual map per contig (up to 4 largest)
  → Combined grid figure (all contigs on one page)

Output per sample:
  circular_map_contig01_{name}.png   (300 DPI)
  circular_map_contig01_{name}.svg
  ... (one pair per contig, up to 4)
  circular_map_combined.png          (all contigs in a grid)

Usage:
  python lib/make_circular_map.py <prokka.gbk> <output_dir> <sample_name>

Dependencies (all in environment.yml):
  - pycirclize==1.7.1  (pip)
  - biopython==1.84    (conda)
  - matplotlib==3.9.2  (conda)
"""

import sys
import os
import math
import argparse
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=UserWarning)


def _gc_window(seq, window, step):
    """Calculate GC content in sliding windows. Returns (positions, gc_values)."""
    positions, values = [], []
    seq = seq.upper()
    for i in range(0, len(seq) - window + 1, step):
        chunk = seq[i:i + window]
        gc = (chunk.count("G") + chunk.count("C")) / len(chunk)
        positions.append(i + window // 2)
        values.append(gc)
    if not positions:
        positions, values = [len(seq) // 2], [0.5]
    return positions, values


def _gc_skew_window(seq, window, step):
    """Calculate GC skew (G-C)/(G+C) in sliding windows."""
    positions, values = [], []
    seq = seq.upper()
    for i in range(0, len(seq) - window + 1, step):
        chunk = seq[i:i + window]
        g = chunk.count("G")
        c = chunk.count("C")
        skew = (g - c) / (g + c) if (g + c) > 0 else 0.0
        positions.append(i + window // 2)
        values.append(skew)
    if not positions:
        positions, values = [len(seq) // 2], [0.0]
    return positions, values


def make_single_map(record, output_prefix, title, figsize=(10, 10)):
    """
    Generate a circular map for one BioPython SeqRecord.

    Parameters
    ----------
    record       : Bio.SeqRecord.SeqRecord
    output_prefix: str  — path without extension
    title        : str  — displayed at centre of figure
    figsize      : tuple
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from pycirclize import Circos

    seq_str = str(record.seq)
    genome_size = len(seq_str)
    sector_name = record.id

    if genome_size < 1000:
        print(f"  Skipping {sector_name}: too short ({genome_size} bp)")
        return False

    # --- Window size scales with genome size --------------------------------
    window = max(1000, genome_size // 500)
    step   = max(200,  genome_size // 2500)

    # --- Initialise Circos --------------------------------------------------
    circos = Circos(sectors={sector_name: genome_size})
    circos.text(title, r=5, size=9, fontweight="bold", ha="center")

    sector = circos.get_sector(sector_name)

    # --- Track 1: Scale ring (outermost) ------------------------------------
    scale_track = sector.add_track((97, 100))
    scale_track.axis(fc="black", ec="none")
    # Major ticks every ~10% of genome
    tick_interval = max(10_000, round(genome_size / 10 / 10_000) * 10_000)
    for pos in range(0, genome_size, tick_interval):
        label_kb = f"{pos // 1_000}k" if pos > 0 else "0"
        sector.text(label_kb, x=pos, r=103, size=6, rotation=True)

    # --- Track 2: Forward CDS -----------------------------------------------
    fwd_track = sector.add_track((87, 96), r_pad_ratio=0.1)
    fwd_track.axis(fc="#e8e8e8", ec="none")
    fwd_cds = [f for f in record.features
               if f.type == "CDS" and f.location.strand == 1]
    if fwd_cds:
        fwd_track.genomic_features(fwd_cds, fc="royalblue", lw=0, alpha=0.85)

    # --- Track 3: Reverse CDS -----------------------------------------------
    rev_track = sector.add_track((78, 87), r_pad_ratio=0.1)
    rev_track.axis(fc="#e8e8e8", ec="none")
    rev_cds = [f for f in record.features
               if f.type == "CDS" and f.location.strand == -1]
    if rev_cds:
        rev_track.genomic_features(rev_cds, fc="tomato", lw=0, alpha=0.85)

    # --- Track 4: rRNA ------------------------------------------------------
    rrna_track = sector.add_track((71, 78), r_pad_ratio=0.1)
    rrna_feats = [f for f in record.features if f.type == "rRNA"]
    if rrna_feats:
        rrna_track.genomic_features(rrna_feats, fc="limegreen", lw=0)

    # --- Track 5: tRNA ------------------------------------------------------
    trna_track = sector.add_track((64, 71), r_pad_ratio=0.1)
    trna_feats = [f for f in record.features if f.type == "tRNA"]
    if trna_feats:
        trna_track.genomic_features(trna_feats, fc="darkorange", lw=0)

    # --- Track 6: GC content ------------------------------------------------
    gc_track = sector.add_track((44, 62))
    gc_track.axis(fc="#e8e8e8", ec="none")
    gc_pos, gc_vals = _gc_window(seq_str, window, step)
    mean_gc = sum(gc_vals) / len(gc_vals)
    # Colour above mean green, below mean grey
    above = [v if v >= mean_gc else mean_gc for v in gc_vals]
    below = [v if v <= mean_gc else mean_gc for v in gc_vals]
    gc_track.fill_between(gc_pos, above, vmin=mean_gc, fc="darkgreen", alpha=0.75)
    gc_track.fill_between(gc_pos, below, vmin=min(gc_vals), fc="#bbbbbb", alpha=0.5)
    gc_track.line(gc_pos, [mean_gc] * len(gc_pos), lw=0.6, ls="--", color="black")

    # --- Track 7: GC skew ---------------------------------------------------
    skew_track = sector.add_track((25, 43))
    skew_track.axis(fc="#e8e8e8", ec="none")
    sk_pos, sk_vals = _gc_skew_window(seq_str, window, step)
    pos_skew = [max(v, 0) for v in sk_vals]
    neg_skew = [min(v, 0) for v in sk_vals]
    skew_track.fill_between(sk_pos, pos_skew, fc="purple",  alpha=0.75)
    skew_track.fill_between(sk_pos, neg_skew, fc="sienna",  alpha=0.75)
    skew_track.line(sk_pos, [0] * len(sk_pos), lw=0.6, ls="--", color="black")

    # --- Render figure ------------------------------------------------------
    fig = circos.plotfig(figsize=figsize)

    # Legend
    legend_handles = [
        mpatches.Patch(fc="royalblue",  label=f"CDS forward ({len(fwd_cds)})"),
        mpatches.Patch(fc="tomato",     label=f"CDS reverse ({len(rev_cds)})"),
        mpatches.Patch(fc="limegreen",  label=f"rRNA ({len(rrna_feats)})"),
        mpatches.Patch(fc="darkorange", label=f"tRNA ({len(trna_feats)})"),
        mpatches.Patch(fc="darkgreen",  label=f"GC content (mean {mean_gc:.1%})"),
        mpatches.Patch(fc="purple",     label="GC skew (+)"),
        mpatches.Patch(fc="sienna",     label="GC skew (−)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        fontsize=7,
        bbox_to_anchor=(0.5, -0.03),
        frameon=True,
        fancybox=True,
        framealpha=0.9,
    )

    png_path = f"{output_prefix}.png"
    svg_path = f"{output_prefix}.svg"
    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(svg_path, format="svg", bbox_inches="tight")
    plt.close(fig)
    print(f"  PNG: {png_path}")
    print(f"  SVG: {svg_path}")
    return True


def make_combined_grid(records, output_path, sample_name, max_contigs=4):
    """
    Create a grid figure showing multiple contigs side by side.
    Used for draft (multi-contig) assemblies.
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from pycirclize import Circos

    n = min(len(records), max_contigs)
    ncols = 2 if n > 1 else 1
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(ncols * 8, nrows * 8),
                             squeeze=False)
    fig.suptitle(f"Circular genome maps — {sample_name}", fontsize=14, fontweight="bold")

    for idx, record in enumerate(records[:n]):
        row, col = divmod(idx, ncols)
        ax = axes[row][col]

        seq_str = str(record.seq)
        genome_size = len(seq_str)
        if genome_size < 1000:
            ax.set_visible(False)
            continue

        window = max(1000, genome_size // 500)
        step   = max(200,  genome_size // 2500)

        circos = Circos(sectors={record.id: genome_size})
        title = f"{record.id}\n({genome_size:,} bp)"
        circos.text(title, r=5, size=8, fontweight="bold")

        sector = circos.get_sector(record.id)

        # Scale ring
        scale_track = sector.add_track((97, 100))
        scale_track.axis(fc="black", ec="none")

        # CDS tracks
        fwd_track = sector.add_track((87, 96), r_pad_ratio=0.1)
        fwd_track.axis(fc="#e8e8e8", ec="none")
        fwd_cds = [f for f in record.features if f.type == "CDS" and f.location.strand == 1]
        if fwd_cds:
            fwd_track.genomic_features(fwd_cds, fc="royalblue", lw=0, alpha=0.85)

        rev_track = sector.add_track((78, 87), r_pad_ratio=0.1)
        rev_track.axis(fc="#e8e8e8", ec="none")
        rev_cds = [f for f in record.features if f.type == "CDS" and f.location.strand == -1]
        if rev_cds:
            rev_track.genomic_features(rev_cds, fc="tomato", lw=0, alpha=0.85)

        # GC content
        gc_track = sector.add_track((55, 74))
        gc_track.axis(fc="#e8e8e8", ec="none")
        gc_pos, gc_vals = _gc_window(seq_str, window, step)
        mean_gc = sum(gc_vals) / len(gc_vals)
        above = [v if v >= mean_gc else mean_gc for v in gc_vals]
        below = [v if v <= mean_gc else mean_gc for v in gc_vals]
        gc_track.fill_between(gc_pos, above, vmin=mean_gc, fc="darkgreen", alpha=0.75)
        gc_track.fill_between(gc_pos, below, vmin=min(gc_vals), fc="#bbbbbb", alpha=0.5)

        # GC skew
        skew_track = sector.add_track((35, 53))
        skew_track.axis(fc="#e8e8e8", ec="none")
        sk_pos, sk_vals = _gc_skew_window(seq_str, window, step)
        skew_track.fill_between(sk_pos, [max(v, 0) for v in sk_vals], fc="purple",  alpha=0.75)
        skew_track.fill_between(sk_pos, [min(v, 0) for v in sk_vals], fc="sienna",  alpha=0.75)

        circos.plotfig(ax=ax)

    # Hide unused axes
    for idx in range(n, nrows * ncols):
        row, col = divmod(idx, ncols)
        axes[row][col].set_visible(False)

    # Shared legend
    legend_handles = [
        mpatches.Patch(fc="royalblue",  label="CDS forward"),
        mpatches.Patch(fc="tomato",     label="CDS reverse"),
        mpatches.Patch(fc="darkgreen",  label="GC content (above mean)"),
        mpatches.Patch(fc="#bbbbbb",    label="GC content (below mean)"),
        mpatches.Patch(fc="purple",     label="GC skew (+)"),
        mpatches.Patch(fc="sienna",     label="GC skew (−)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center",
               ncol=3, fontsize=9, bbox_to_anchor=(0.5, -0.02),
               frameon=True, framealpha=0.9)

    plt.tight_layout(rect=[0, 0.04, 1, 1])
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Combined grid: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Generate circular genome maps from a Prokka GenBank file"
    )
    parser.add_argument("gbk_file",    help="Prokka output GenBank file (.gbk)")
    parser.add_argument("output_dir",  help="Directory to write PNG/SVG maps")
    parser.add_argument("sample_name", help="Sample name shown on each map")
    parser.add_argument("--max-contigs", type=int, default=4,
                        help="Maximum number of contigs to map individually (default: 4)")
    args = parser.parse_args()

    gbk_file    = args.gbk_file
    output_dir  = args.output_dir
    sample_name = args.sample_name
    max_contigs = args.max_contigs

    os.makedirs(output_dir, exist_ok=True)

    if not os.path.isfile(gbk_file):
        print(f"ERROR: GenBank file not found: {gbk_file}", file=sys.stderr)
        sys.exit(1)

    try:
        from Bio import SeqIO
    except ImportError:
        print("ERROR: Biopython not installed. Run: conda install -c conda-forge biopython", file=sys.stderr)
        sys.exit(1)

    try:
        from pycirclize import Circos  # noqa: F401 — verify import works
    except ImportError:
        print("ERROR: pyCirclize not installed. Run: pip install pycirclize", file=sys.stderr)
        sys.exit(1)

    # Parse GenBank — collect all records (contigs)
    records = list(SeqIO.parse(gbk_file, "genbank"))
    if not records:
        print(f"ERROR: No records found in {gbk_file}", file=sys.stderr)
        sys.exit(1)

    # Sort largest contig first
    records.sort(key=lambda r: len(r.seq), reverse=True)

    n_contigs = len(records)
    n_map     = min(n_contigs, max_contigs)
    print(f"\nSample     : {sample_name}")
    print(f"GenBank    : {gbk_file}")
    print(f"Contigs    : {n_contigs} total, mapping largest {n_map}")
    print(f"Output dir : {output_dir}\n")

    # --- Individual maps per contig -----------------------------------------
    maps_generated = 0
    for i, record in enumerate(records[:n_map]):
        contig_id  = record.id
        contig_len = len(record.seq)
        print(f"Contig {i+1}/{n_map}: {contig_id}  ({contig_len:,} bp)")

        safe_id     = contig_id.replace("/", "_").replace(" ", "_")
        out_prefix  = os.path.join(output_dir, f"circular_map_{i+1:02d}_{safe_id}")
        title_text  = f"{sample_name}\n{contig_id}  ({contig_len:,} bp)"

        ok = make_single_map(record, out_prefix, title_text, figsize=(10, 10))
        if ok:
            maps_generated += 1

    # --- Combined grid (only if more than 1 contig) -------------------------
    if n_map > 1:
        print(f"\nGenerating combined grid ({n_map} contigs)...")
        combined_path = os.path.join(output_dir, "circular_map_combined.png")
        make_combined_grid(records, combined_path, sample_name, max_contigs=n_map)

    print(f"\nDone — {maps_generated} circular map(s) written to: {output_dir}")


if __name__ == "__main__":
    main()
