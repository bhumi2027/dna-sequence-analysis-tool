# DNA Sequence Analysis and Visualization Tool

## Project Overview

The DNA Sequence Analysis and Visualization Tool is a Python-based bioinformatics application that allows users to upload one or multiple FASTA files and perform biological sequence analysis.

The application provides an interactive interface for analyzing nucleotide sequences, identifying biological patterns, comparing sequences, visualizing results and downloading reports.

## Features

- Upload one or multiple FASTA files.
- Paste FASTA sequences directly.
- Validate DNA and RNA sequences.
- Calculate sequence length and nucleotide composition.
- Calculate GC content and AT content.
- Translate nucleotide sequences into proteins.
- Analyze codon frequency.
- Detect Open Reading Frames (ORFs).
- Perform pairwise sequence alignment.
- Generate interactive charts and graphs.
- Compare multiple sequences.
- Export analysis reports in CSV, Excel and PDF formats.

## Technologies Used

- Python
- Biopython
- Gradio
- Pandas
- NumPy
- Matplotlib
- Plotly
- OpenPyXL
- ReportLab

## Application Modules

1. Home
2. Sequence Input
3. Basic Analysis
4. Advanced Analysis
5. Visualization
6. Sequence Comparison
7. Download Reports

## How to Run

Clone the repository:

```bash
git clone https://github.com/bhumi2027/dna-sequence-analysis-tool.git
```

Install the dependencies:

```bash
pip install -r requirements.txt
```

Run the application:

```bash
python app.py
```

## Input Format

The application accepts FASTA-formatted DNA or RNA sequences.

Example:

```text
>Sample_DNA
ATGAAATTTGGGCCCTAA
```

## Project Purpose

The purpose of this project is to simplify DNA sequence analysis through an accessible graphical interface without requiring users to write programming code.

## Author

Developed as a final-year academic project.

## License

This project is licensed under the MIT License.
