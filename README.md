# STXBP1 U7 Skipper ASO Tiling Library

A tiling library of U7 antisense oligonucleotide (ASO) "skippers" targeting the **STXBP1** locus on human chromosome 9 for exon-skipping screens.

Each skipper is a 30 bp ASO cloned into the lentiviral vector **pR-U7-skipper-UBC-RFP-Puro** (8,147 bp), replacing the DMD exon-51 ASO insert at vector positions 2067–2096.

## Library summary

| Property | Value |
|---|---|
| Gene | STXBP1 (ENSG00000136854.28) |
| Assembly | GRCh38 / hg38 |
| Gene strand | positive (+) |
| Tiling region | chr9:127,539,370–127,736,027 (gene ± 20 kb) |
| Region size | 196,657 bp |
| Tile size | 30 bp |
| Step size | 5 bp |
| Genomic ASOs | 39,326 |
| Junction-spanning ASOs | 643 |
| **Total library size** | **39,969** |
| Transcripts (GENCODE V50 basic) | 27 protein-coding |
| GC content (median) | 53.3% |

## Target strand convention

All ASOs target the **positive strand** of chr9. Since STXBP1 is transcribed from the positive strand, the ASO (reverse complement of the target) is complementary to the pre-mRNA/mRNA and will hybridize with it upon U7 snRNA transcription.

- `target_seq` = 30 bp from the positive strand (this is the sequence inserted into the vector at positions 2067–2096)
- `aso_seq` = reverse complement of `target_seq` (this is the antisense oligonucleotide as transcribed by the U7 promoter)

## Output files

### `output/STXBP1_genomic_tiling.tsv`

39,326 ASOs tiling the full genomic locus (chr9:127,539,370–127,736,027) at 5 bp steps.

### `output/STXBP1_junction_tiling.tsv`

643 ASOs spanning exon-exon splice junctions from the 27 GENCODE V50 STXBP1 mRNA transcripts. These target spliced mRNA sequences that are not represented in the continuous genomic tiling.

### `output/STXBP1_library_combined.tsv`

Combined table of all 39,969 ASOs (genomic + junction, deduplicated).

### Column definitions

| Column | Description |
|---|---|
| `aso_id` | Unique identifier (`STXBP1_g_chr9_<start>` for genomic, `STXBP1_j_<transcript>_<junction>_m<pos>` for junction) |
| `target_seq` | 30 bp target on the positive strand — insert this into the vector at positions 2067–2096 |
| `aso_seq` | Reverse complement of target — the antisense oligonucleotide sequence |
| `chr` | Chromosome (chr9) |
| `genomic_start` | hg38 start coordinate(s), 1-based. Comma-separated for junction tiles (two segments) |
| `genomic_end` | hg38 end coordinate(s), 1-based |
| `source` | `genomic` or `junction` |
| `transcript_ids` | ENST ID(s) for junction ASOs (comma-separated if shared across transcripts) |
| `exon_junction` | Exon pair spanned (e.g., `exon5-exon6`) for junction ASOs |
| `gc_content` | GC fraction of the ASO sequence |

## Reconstructing full vectors

The backbone vector template is in `data/vector_backbone.fasta` with 30×N at the ASO insert site (positions 2067–2096). To reconstruct a full vector for any ASO:

```python
backbone = open("data/vector_backbone.fasta").readlines()[1].strip()
# Replace the N's with the target_seq from the TSV
vector = backbone[:2066] + target_seq + backbone[2096:]
```

## Data sources

- **Vector backbone**: pR-U7-DMD-e51_skipper-UBC-RFP-Puro (Cellecta)
- **Genomic sequence**: UCSC Genome Browser REST API, hg38
- **Transcript annotations**: [GENCODE V50](https://www.gencodegenes.org/human/release_50.html) basic annotation (GRCh38)

## Repo structure

```
├── README.md
├── scripts/
│   └── generate_library.py       # Library generation script
├── data/
│   ├── vector_backbone.fasta     # Template vector (N's at ASO site)
│   ├── stxbp1_genomic.fasta      # chr9 genomic sequence (hg38)
│   ├── stxbp1_gencode_v50.gtf    # STXBP1 GENCODE V50 annotations
│   ├── pR-U7-DMD-e51_skipper-UBC-RFP-Puro.fasta  # Original vector
│   └── pR-U7-DMD-e51_skipper-UBC-RFP-Puro.gb      # Original vector (GenBank)
└── output/
    ├── STXBP1_genomic_tiling.tsv
    ├── STXBP1_junction_tiling.tsv
    └── STXBP1_library_combined.tsv
```

## Regenerating the library

```bash
python3 scripts/generate_library.py
```

No external dependencies required — uses only the Python standard library.
