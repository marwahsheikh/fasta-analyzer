# FASTA Sequence Analyzer

A Python + Streamlit application for reading, analyzing and visualizing DNA sequences from FASTA files. Developed for the MPL class project.

## Features

| # | Requirement | Where in the app |
|---|-------------|------------------|
| 1-2 | Parse multi-sequence FASTA; extract ID, description, sequence | Overview |
| 3 | Validate nucleotide sequences (IUPAC check) | Overview ("Valid" column) |
| 4-5 | Length, nucleotide composition, GC and AT content | Overview |
| 6 | Complement and reverse complement | Sequence Tools |
| 7 | Transcription (DNA to RNA) | Sequence Tools |
| 8 | Translation (DNA to protein, selectable reading frame) | Sequence Tools |
| 9 | Start (ATG) and stop (TAA/TAG/TGA) codons, ORF finder | Codons & ORFs |
| 10 | User-defined motif search (plain text or regex) | Motif Search |
| 11 | Compare two or more sequences | Compare |
| 12 | Charts: composition, GC, AT, length distribution | Charts |
| 13 | Export results (CSV / TXT) and summary report | Report & Export |

## Requirements

- Python 3.10 or newer (tested on 3.13)
- Packages: streamlit, pandas, matplotlib

## Installation and running

```bash
pip install -r requirements.txt
python -m streamlit run app.py
```

The app opens at http://localhost:8501.

## How to use

1. Upload a FASTA file (`.fa`, `.fasta`, `.fna`, `.txt`) in the sidebar, or tick **Use sample data**.
2. Choose the reading frame for translation (default: 1).
3. Browse the tabs to view results.
4. Use **Report & Export** to download the summary report (.txt) and CSV files.
5. Use the **Charts** tab to download each chart as a PNG.

## Files

- `app.py` - the application
- `requirements.txt` - dependencies
- `sample.fasta` - small sample file (3 sequences)
- `test_sequences.fasta` - larger test file (8 sequences, includes a GAATTC motif and one sequence with N)

## Method notes

- **GC / AT content** = (G+C) / length and (A+T) / length, in percent.
- **Translation** uses the standard genetic code on the forward strand; `*` marks a stop codon and `X` an unknown codon.
- **Sequence comparison** reports position-by-position identity over the shorter sequence (no alignment) and the Jaccard similarity of shared 4-mers.
- **Motif search** reports all overlapping matches with 1-based positions.

## Limitations

- ORFs and translation are on the forward strand only.
- Comparison is not an alignment; for rigorous comparison use a tool such as BLAST or Biopython's pairwise aligner.

## Author

Marwah - BS Bioinformatics, Fatima Jinnah Women University, Rawalpindi
