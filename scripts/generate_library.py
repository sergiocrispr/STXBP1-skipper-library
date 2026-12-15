#!/usr/bin/env python3
"""Generate STXBP1 U7 skipper ASO tiling library.

Tiles the STXBP1 genomic locus (± 20 kb) with 30 bp ASOs at 5 bp steps,
and adds splice-junction-spanning ASOs from all GENCODE V50 transcripts.
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

TILE_SIZE = 30
STEP_SIZE = 5
CHROM = "chr9"
REGION_START = 127_539_370
REGION_END = 127_736_027

COMP = str.maketrans("ACGTacgt", "TGCAtgca")

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"


def reverse_complement(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def gc_content(seq: str) -> float:
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s)


def load_genomic_sequence() -> str:
    fasta_path = DATA_DIR / "stxbp1_genomic.fasta"
    lines = fasta_path.read_text().splitlines()
    seq = "".join(l for l in lines if not l.startswith(">"))
    assert len(seq) == REGION_END - REGION_START, (
        f"Sequence length {len(seq)} != expected {REGION_END - REGION_START}"
    )
    return seq.upper()


def parse_gtf_exons() -> dict[str, list[tuple[int, int]]]:
    """Parse GENCODE V50 GTF and return {transcript_id: [(start, end), ...]}."""
    gtf_path = DATA_DIR / "stxbp1_gencode_v50.gtf"
    exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    transcript_names: dict[str, str] = {}

    for line in gtf_path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if fields[2] != "exon":
            continue
        attrs = fields[8]
        tid_match = re.search(r'transcript_id "([^"]+)"', attrs)
        tname_match = re.search(r'transcript_name "([^"]+)"', attrs)
        if not tid_match:
            continue
        tid = tid_match.group(1)
        start = int(fields[3])  # 1-based inclusive
        end = int(fields[4])    # 1-based inclusive
        exons[tid].append((start, end))
        if tname_match:
            transcript_names[tid] = tname_match.group(1)

    for tid in exons:
        exons[tid].sort()

    return dict(exons), transcript_names


def genomic_tiling(genomic_seq: str) -> list[dict]:
    """Tile the genomic positive strand with 30 bp windows every 5 bp."""
    tiles = []
    n_skipped = 0

    for i in range(0, len(genomic_seq) - TILE_SIZE + 1, STEP_SIZE):
        target = genomic_seq[i : i + TILE_SIZE]
        if "N" in target:
            n_skipped += 1
            continue

        gstart = REGION_START + i + 1  # 1-based
        gend = REGION_START + i + TILE_SIZE
        aso = reverse_complement(target)

        tiles.append({
            "aso_id": f"STXBP1_g_{CHROM}_{gstart}",
            "target_seq": target,
            "aso_seq": aso,
            "chr": CHROM,
            "genomic_start": str(gstart),
            "genomic_end": str(gend),
            "source": "genomic",
            "transcript_ids": "",
            "exon_junction": "",
            "gc_content": f"{gc_content(aso):.3f}",
        })

    print(f"Genomic tiling: {len(tiles)} tiles ({n_skipped} skipped for N bases)")
    return tiles


def junction_tiling(
    genomic_seq: str,
    exons_by_tx: dict[str, list[tuple[int, int]]],
    transcript_names: dict[str, str],
) -> list[dict]:
    """Generate splice-junction-spanning ASOs from all transcripts."""
    seen_targets: dict[str, dict] = {}

    for tid, exon_list in exons_by_tx.items():
        if len(exon_list) < 2:
            continue

        mrna_parts = []
        exon_boundaries = []  # cumulative positions where exons end in mRNA coords
        cumulative = 0

        for exon_start, exon_end in exon_list:
            # Convert 1-based GTF coords to 0-based genomic offset
            g_offset_start = exon_start - 1 - REGION_START
            g_offset_end = exon_end - REGION_START
            if g_offset_start < 0 or g_offset_end > len(genomic_seq):
                exon_seq = ""
                for pos in range(max(0, g_offset_start), min(len(genomic_seq), g_offset_end)):
                    exon_seq += genomic_seq[pos]
            else:
                exon_seq = genomic_seq[g_offset_start:g_offset_end]
            mrna_parts.append(exon_seq)
            cumulative += len(exon_seq)
            exon_boundaries.append(cumulative)

        mrna = "".join(mrna_parts)

        exon_starts_in_mrna = [0]
        for b in exon_boundaries[:-1]:
            exon_starts_in_mrna.append(b)

        for tile_start in range(0, len(mrna) - TILE_SIZE + 1, STEP_SIZE):
            tile_end = tile_start + TILE_SIZE
            target = mrna[tile_start:tile_end]
            if "N" in target:
                continue

            spans_junction = False
            for b in exon_boundaries[:-1]:
                if tile_start < b < tile_end:
                    spans_junction = True
                    break

            if not spans_junction:
                continue

            crossing_exon_idx = None
            for idx, b in enumerate(exon_boundaries[:-1]):
                if tile_start < b < tile_end:
                    crossing_exon_idx = idx
                    break

            exon_a = crossing_exon_idx + 1
            exon_b = crossing_exon_idx + 2
            junction_label = f"exon{exon_a}-exon{exon_b}"

            # Map back to genomic coordinates (two segments)
            bp_in_exon_a = exon_boundaries[crossing_exon_idx] - tile_start
            bp_in_exon_b = TILE_SIZE - bp_in_exon_a

            ea_start, ea_end = exon_list[crossing_exon_idx]
            eb_start, eb_end = exon_list[crossing_exon_idx + 1]

            seg_a_end = ea_end
            seg_a_start = ea_end - bp_in_exon_a + 1
            seg_b_start = eb_start
            seg_b_end = eb_start + bp_in_exon_b - 1

            genomic_coords_start = f"{seg_a_start},{seg_b_start}"
            genomic_coords_end = f"{seg_a_end},{seg_b_end}"

            aso = reverse_complement(target)

            if target in seen_targets:
                existing = seen_targets[target]
                if tid not in existing["transcript_ids"]:
                    existing["transcript_ids"] += f",{tid}"
            else:
                tname = transcript_names.get(tid, tid)
                seen_targets[target] = {
                    "aso_id": f"STXBP1_j_{tname}_{junction_label}_m{tile_start}",
                    "target_seq": target,
                    "aso_seq": aso,
                    "chr": CHROM,
                    "genomic_start": genomic_coords_start,
                    "genomic_end": genomic_coords_end,
                    "source": "junction",
                    "transcript_ids": tid,
                    "exon_junction": junction_label,
                    "gc_content": f"{gc_content(aso):.3f}",
                }

    tiles = list(seen_targets.values())
    print(f"Junction tiling: {len(tiles)} unique junction-spanning ASOs")
    return tiles


def write_tsv(rows: list[dict], path: Path, label: str) -> None:
    if not rows:
        print(f"  {label}: no rows to write")
        return
    fieldnames = [
        "aso_id", "target_seq", "aso_seq", "chr",
        "genomic_start", "genomic_end", "source",
        "transcript_ids", "exon_junction", "gc_content",
    ]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"  {label}: {len(rows)} rows -> {path.name}")


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading genomic sequence...")
    genomic_seq = load_genomic_sequence()
    print(f"  Loaded {len(genomic_seq):,} bp")

    print("Parsing GENCODE V50 annotations...")
    exons_by_tx, transcript_names = parse_gtf_exons()
    print(f"  {len(exons_by_tx)} transcripts")

    print("\n--- Genomic Tiling ---")
    genomic_tiles = genomic_tiling(genomic_seq)

    print("\n--- Junction Tiling ---")
    junction_tiles = junction_tiling(genomic_seq, exons_by_tx, transcript_names)

    # Remove junction tiles whose target_seq already appears in genomic tiling
    genomic_targets = {r["target_seq"] for r in genomic_tiles}
    before = len(junction_tiles)
    junction_tiles = [r for r in junction_tiles if r["target_seq"] not in genomic_targets]
    removed = before - len(junction_tiles)
    if removed:
        print(f"  Removed {removed} junction ASOs redundant with genomic tiling")

    print("\n--- Writing Output ---")
    write_tsv(genomic_tiles, OUTPUT_DIR / "STXBP1_genomic_tiling.tsv", "Genomic")
    write_tsv(junction_tiles, OUTPUT_DIR / "STXBP1_junction_tiling.tsv", "Junction")

    combined = genomic_tiles + junction_tiles
    write_tsv(combined, OUTPUT_DIR / "STXBP1_library_combined.tsv", "Combined")

    print(f"\nLibrary summary:")
    print(f"  Genomic ASOs:  {len(genomic_tiles):,}")
    print(f"  Junction ASOs: {len(junction_tiles):,}")
    print(f"  Total:         {len(combined):,}")

    gc_values = [float(r["gc_content"]) for r in combined]
    print(f"  GC range:      {min(gc_values):.1%} – {max(gc_values):.1%}")
    print(f"  GC median:     {sorted(gc_values)[len(gc_values)//2]:.1%}")


if __name__ == "__main__":
    main()
