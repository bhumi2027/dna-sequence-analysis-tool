
!pip -q install biopython pandas numpy matplotlib seaborn plotly reportlab openpyxl

print("All required libraries installed successfully!")



import os
import io
import re
import tempfile
import itertools
import warnings

import pandas as pd
import numpy as np
import gradio as gr
import plotly.express as px

from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner

from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle
)

from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.pagesizes import A4, landscape

warnings.filterwarnings("ignore")

print("Libraries imported successfully!")
print("DNA Sequence Analyzer is ready for development.")



VALID_DNA = set("ACGTRYSWKMBDHVN")
VALID_RNA = set("ACGURYSWKMBDHVN")

def validate_sequence(sequence):

    sequence = "".join(sequence.split()).upper()

    if not sequence:
        return False, "Empty sequence"

    if not re.fullmatch(r"[ACGTURYSWKMBDHVN]+", sequence):
        return False, "Invalid nucleotide characters"

    if "T" in sequence and "U" in sequence:
        return False, "Sequence contains both T and U"

    if "U" in sequence:
        return True, "Valid RNA sequence"

    return True, "Valid DNA sequence"


print(validate_sequence("ATGCGTAC"))
print(validate_sequence("AUGCGUAC"))
print(validate_sequence("ATGXCG"))



def process_fasta(files, pasted_text):

    sequences = []
    errors = []

    inputs = []

    if files:
        inputs.extend(files)

    if pasted_text and pasted_text.strip():
        inputs.append("PASTED_SEQUENCE")

    if not inputs:
        return [], "Please upload a FASTA file or paste a sequence."

    for file_path in inputs:

        try:

            if file_path == "PASTED_SEQUENCE":

                records = list(
                    SeqIO.parse(
                        io.StringIO(pasted_text),
                        "fasta"
                    )
                )

                filename = "Pasted FASTA"

            else:

                filename = os.path.basename(file_path)

                records = list(
                    SeqIO.parse(file_path, "fasta")
                )

            if not records:
                errors.append(f"{filename}: No FASTA records found")
                continue

            for record in records:

                sequence = str(record.seq).upper()

                valid, message = validate_sequence(sequence)

                if not valid:
                    errors.append(f"{record.id}: {message}")
                    continue

                sequence_type = (
                    "RNA" if "U" in sequence else "DNA"
                )

                sequences.append({
                    "id": record.id,
                    "description": record.description,
                    "sequence": sequence,
                    "length": len(sequence),
                    "type": sequence_type,
                    "source": filename
                })

        except Exception as error:
            errors.append(f"{filename}: {str(error)}")

    if not sequences:
        return [], "No valid sequences found.\n" + "\n".join(errors)

    # Make sequence IDs unique
    used = set()

    for item in sequences:

        original = item["id"]
        unique = original
        count = 2

        while unique in used:
            unique = f"{original}_{count}"
            count += 1

        item["id"] = unique
        used.add(unique)

    message = (
        f"Successfully processed {len(sequences)} sequence(s).\n"
        f"Valid sequences: {len(sequences)}\n"
        f"Rejected records: {len(errors)}"
    )

    if errors:
        message += "\n\nWarnings:\n" + "\n".join(errors)

    return sequences, message


print("FASTA processing function created successfully!")



def analyze_basic(sequences):

    results = []

    for item in sequences:

        sequence = item["sequence"]

        counts = Counter(sequence)

        A = counts["A"]
        T = counts["T"]
        G = counts["G"]
        C = counts["C"]

        valid_count = A + T + G + C

        gc = (
            (G + C) / valid_count * 100
            if valid_count else np.nan
        )

        at = (
            (A + T) / valid_count * 100
            if valid_count else np.nan
        )

        results.append({

            "Sequence ID": item["id"],
            "Type": item["type"],
            "Length": len(sequence),
            "A Count": A,
            "T Count": T,
            "G Count": G,
            "C Count": C,
            "Ambiguous Bases": len(sequence) - valid_count,
            "GC Content (%)": round(gc, 2) if pd.notna(gc) else np.nan,
            "AT Content (%)": round(at, 2) if pd.notna(at) else np.nan

        })

    return pd.DataFrame(results)


print("Basic analysis function created successfully!")



def translate_sequences(sequences):

    results = []

    for item in sequences:

        sequence = item["sequence"].replace("U", "T")

        dna = Seq(sequence)

        for frame in range(3):

            protein = dna[frame:].translate()

            results.append({

                "Sequence ID": item["id"],
                "Reading Frame": f"Forward Frame {frame + 1}",
                "Protein Sequence": str(protein)

            })

    return pd.DataFrame(results)


print("Translation function created successfully!")



def analyze_codons(sequences):

    results = []

    for item in sequences:

        sequence = item["sequence"].replace("U", "T")

        for frame in range(3):

            codons = [
                sequence[i:i+3]
                for i in range(frame, len(sequence)-2, 3)
            ]

            counts = Counter(codons)

            for codon, frequency in counts.items():

                results.append({

                    "Sequence ID": item["id"],
                    "Reading Frame": frame + 1,
                    "Codon": codon,
                    "Frequency": frequency

                })

    return pd.DataFrame(results)


print("Codon analysis function created successfully!")



def detect_orfs(sequences):

    results = []

    stop_codons = {"TAA", "TAG", "TGA"}

    for item in sequences:

        dna = item["sequence"].replace("U", "T")

        strands = {
            "Forward": dna,
            "Reverse": str(Seq(dna).reverse_complement())
        }

        for strand_name, strand in strands.items():

            for frame in range(3):

                for start in range(frame, len(strand)-2, 3):

                    if strand[start:start+3] != "ATG":
                        continue

                    for stop in range(start+3, len(strand)-2, 3):

                        if strand[stop:stop+3] in stop_codons:

                            orf = strand[start:stop+3]

                            results.append({

                                "Sequence ID": item["id"],
                                "Strand": strand_name,
                                "Frame": frame + 1,
                                "Start": start + 1,
                                "End": stop + 3,
                                "Length": len(orf),
                                "Protein": str(Seq(orf).translate())

                            })

                            break

    return pd.DataFrame(results)


print("ORF detection function created successfully!")



def compare_sequences(sequences):

    results = []
    alignments = []

    if len(sequences) < 2:
        return pd.DataFrame(), "Upload at least two sequences to compare."

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    for first, second in itertools.combinations(sequences, 2):

        seq1 = first["sequence"].replace("U", "T")
        seq2 = second["sequence"].replace("U", "T")

        if not all(b in VALID_DNA for b in seq1 + seq2):
            continue

        alignment = aligner.align(seq1, seq2)[0]

        results.append({

            "Sequence 1": first["id"],
            "Sequence 2": second["id"],
            "Length 1": len(seq1),
            "Length 2": len(seq2),
            "Alignment Score": alignment.score

        })

        alignments.append(
            f"{first['id']} vs {second['id']}\n{alignment}"
        )

    return pd.DataFrame(results), "\n\n".join(alignments)


print("Sequence comparison function created successfully!")



def create_gc_chart(sequences):

    df = analyze_basic(sequences)

    df = df.dropna(subset=["GC Content (%)"])

    if df.empty:
        return None

    fig = px.bar(
        df,
        x="Sequence ID",
        y="GC Content (%)",
        color="Sequence ID",
        title="GC Content Comparison",
        text="GC Content (%)"
    )

    fig.update_layout(
        yaxis_title="GC Content (%)",
        xaxis_title="Sequence"
    )

    return fig


def create_nucleotide_chart(sequences):

    rows = []

    for item in sequences:

        counts = Counter(item["sequence"])

        for base in "ATGC":

            rows.append({

                "Sequence": item["id"],
                "Nucleotide": base,
                "Count": counts[base]

            })

    df = pd.DataFrame(rows)

    fig = px.bar(
        df,
        x="Nucleotide",
        y="Count",
        color="Sequence",
        barmode="group",
        title="Nucleotide Frequency"
    )

    return fig


def create_gc_distribution(sequences, window_size=30):

    rows = []

    for item in sequences:

        sequence = item["sequence"].replace("U", "T")

        for i in range(0, len(sequence), window_size):

            window = sequence[i:i+window_size]

            valid = sum(window.count(b) for b in "ATGC")

            if valid == 0:
                continue

            gc = window.count("G") + window.count("C")

            rows.append({

                "Sequence": item["id"],
                "Position": i + 1,
                "GC Content (%)": gc / valid * 100

            })

    if not rows:
        return None

    df = pd.DataFrame(rows)

    return px.line(
        df,
        x="Position",
        y="GC Content (%)",
        color="Sequence",
        markers=True,
        title="GC Distribution Along Sequences"
    )


print("Visualization functions created successfully!")



def generate_reports(sequences):

    basic = analyze_basic(sequences)
    translation = translate_sequences(sequences)
    codons = analyze_codons(sequences)
    orfs = detect_orfs(sequences)

    comparison, alignment_text = compare_sequences(sequences)

    output_dir = tempfile.mkdtemp()

    csv_path = os.path.join(
        output_dir, "DNA_Analysis_Report.csv"
    )

    excel_path = os.path.join(
        output_dir, "DNA_Analysis_Report.xlsx"
    )

    pdf_path = os.path.join(
        output_dir, "DNA_Analysis_Report.pdf"
    )

    # CSV
    basic.to_csv(csv_path, index=False)

    # Excel with multiple sheets
    with pd.ExcelWriter(excel_path, engine="openpyxl") as writer:

        basic.to_excel(writer, sheet_name="Basic Analysis", index=False)
        translation.to_excel(writer, sheet_name="Translation", index=False)
        codons.to_excel(writer, sheet_name="Codon Analysis", index=False)
        orfs.to_excel(writer, sheet_name="ORF Analysis", index=False)
        comparison.to_excel(writer, sheet_name="Comparison", index=False)

    # PDF
    styles = getSampleStyleSheet()

    story = [
        Paragraph("DNA SEQUENCE ANALYSIS REPORT", styles["Title"]),
        Spacer(1, 15),
        Paragraph(
            f"Total sequences analyzed: {len(sequences)}",
            styles["Normal"]
        ),
        Spacer(1, 15),
        Paragraph("Basic Sequence Analysis", styles["Heading2"])
    ]

    table_data = [list(basic.columns)]

    for _, row in basic.iterrows():
        table_data.append([str(x) for x in row.tolist()])

    table = Table(table_data, repeatRows=1)

    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.lightblue),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 7),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE")
    ]))

    story.append(table)

    doc = SimpleDocTemplate(
        pdf_path,
        pagesize=landscape(A4)
    )

    doc.build(story)

    return csv_path, excel_path, pdf_path


print("Report generation function created successfully!")



def get_basic_data(data):

    if not data:
        return pd.DataFrame(), "Please upload FASTA files first."

    return analyze_basic(data), "Basic analysis completed."


def get_advanced_data(data):

    if not data:
        empty = pd.DataFrame()
        return empty, empty, empty, "Please upload FASTA files first."

    return (
        translate_sequences(data),
        analyze_codons(data),
        detect_orfs(data),
        "Advanced analysis completed."
    )


def get_visualizations(data):

    if not data:
        return None, None, None, "Please upload FASTA files first."

    return (
        create_gc_chart(data),
        create_nucleotide_chart(data),
        create_gc_distribution(data),
        "Visualizations generated successfully."
    )


def get_comparison(data):

    if not data:
        return pd.DataFrame(), "Please upload FASTA files first."

    if len(data) < 2:
        return pd.DataFrame(), "Please upload at least two different sequences."

    df, alignment = compare_sequences(data)

    if df.empty:
        return df, "No comparable sequence pairs found."

    return df, alignment


def get_downloads(data):

    if not data:
        return None, None, None

    return generate_reports(data)


with gr.Blocks(
    title="DNA Sequence Analyzer",
    theme=gr.themes.Soft()
) as demo:

    sequence_state = gr.State([])

    gr.Markdown("""
    # 🧬 DNA SEQUENCE ANALYSIS AND VISUALIZATION TOOL

    ### A Python-Based FASTA Sequence Analysis Platform

    Upload DNA or RNA FASTA sequences to perform biological
    analysis, visualization, sequence comparison and reporting.
    """)

    # PAGE 1: HOME

    with gr.Tab("🏠 Home"):

        gr.Markdown("""
        ## Welcome to DNA Sequence Analyzer

        This application allows users to analyze one or multiple
        biological sequences using FASTA files.

        ### Main Features

        - Multiple FASTA file input
        - DNA and RNA validation
        - Nucleotide composition analysis
        - GC and AT content calculation
        - Protein translation
        - Codon frequency analysis
        - Open Reading Frame detection
        - Pairwise sequence alignment
        - Interactive visualization
        - PDF, Excel and CSV reports

        **How to use:**

        1. Open Sequence Input.
        2. Upload one or more FASTA files.
        3. Click Process FASTA Files.
        4. Open the analysis tabs.
        5. Download your reports.
        """)

    # PAGE 2: SEQUENCE INPUT

    with gr.Tab("📁 Sequence Input"):

        gr.Markdown("## Upload Your FASTA Sequences")

        fasta_files = gr.File(
            label="Upload one or multiple FASTA files",
            file_count="multiple",
            file_types=[".fasta", ".fa", ".fna", ".fas"],
            type="filepath"
        )

        pasted_fasta = gr.Textbox(
            label="Or paste FASTA sequence",
            placeholder=">Sequence_1\nATGCGTACGTAG...",
            lines=6
        )

        process_button = gr.Button(
            "Process FASTA Files",
            variant="primary"
        )

        input_status = gr.Textbox(
            label="Processing Status",
            interactive=False
        )

        input_table = gr.Dataframe(
            label="Uploaded Sequence Summary"
        )

        def process_and_display(files, pasted):

            records, message = process_fasta(files, pasted)

            if not records:
                return records, message, pd.DataFrame()

            summary = pd.DataFrame([
                {
                    "Sequence ID": x["id"],
                    "Length": x["length"],
                    "Type": x["type"],
                    "Source": x["source"]
                }
                for x in records
            ])

            return records, message, summary

        process_button.click(
            process_and_display,
            inputs=[fasta_files, pasted_fasta],
            outputs=[sequence_state, input_status, input_table]
        )

    # PAGE 3: BASIC ANALYSIS

    with gr.Tab("📊 Basic Analysis"):

        gr.Markdown("## Basic Sequence Analysis")

        basic_button = gr.Button("Run Basic Analysis")

        basic_status = gr.Textbox(
            label="Status",
            interactive=False
        )

        basic_output = gr.Dataframe(
            label="Nucleotide Analysis Results"
        )

        basic_button.click(
            get_basic_data,
            inputs=sequence_state,
            outputs=[basic_output, basic_status]
        )

    # PAGE 4: ADVANCED ANALYSIS

    with gr.Tab("🔬 Advanced Analysis"):

        gr.Markdown("## Advanced Biological Analysis")

        advanced_button = gr.Button("Run Advanced Analysis")

        advanced_status = gr.Textbox(
            label="Status",
            interactive=False
        )

        with gr.Accordion("Protein Translation", open=True):

            translation_output = gr.Dataframe(
                label="Six-frame-independent forward translations"
            )

        with gr.Accordion("Codon Frequency", open=False):

            codon_output = gr.Dataframe(
                label="Codon Frequency Results"
            )

        with gr.Accordion("Open Reading Frames", open=False):

            orf_output = gr.Dataframe(
                label="ORF Detection Results"
            )

        advanced_button.click(
            get_advanced_data,
            inputs=sequence_state,
            outputs=[
                translation_output,
                codon_output,
                orf_output,
                advanced_status
            ]
        )

    # PAGE 5: VISUALIZATION

    with gr.Tab("📈 Visualization"):

        gr.Markdown("## Interactive DNA Visualization")

        visual_button = gr.Button("Generate Graphs")

        visual_status = gr.Textbox(
            label="Status",
            interactive=False
        )

        gc_plot = gr.Plot(label="GC Content Comparison")

        nucleotide_plot = gr.Plot(
            label="Nucleotide Frequency"
        )

        distribution_plot = gr.Plot(
            label="GC Distribution"
        )

        visual_button.click(
            get_visualizations,
            inputs=sequence_state,
            outputs=[
                gc_plot,
                nucleotide_plot,
                distribution_plot,
                visual_status
            ]
        )

    # PAGE 6: SEQUENCE COMPARISON

    with gr.Tab("🧬 Sequence Comparison"):

        gr.Markdown("""
        ## Pairwise Sequence Comparison

        Upload at least two sequences to compare them.
        """)

        compare_button = gr.Button("Compare Sequences")

        compare_status = gr.Textbox(
            label="Comparison Status",
            interactive=False
        )

        comparison_output = gr.Dataframe(
            label="Pairwise Alignment Scores"
        )

        alignment_output = gr.Textbox(
            label="Alignment Details",
            lines=15
        )

        compare_button.click(
            get_comparison,
            inputs=sequence_state,
            outputs=[
                comparison_output,
                alignment_output
            ]
        )

    # PAGE 7: DOWNLOAD REPORTS

    with gr.Tab("📥 Download Reports"):

        gr.Markdown("""
        ## Download Your Analysis Reports

        Generate reports after uploading and processing FASTA files.
        """)

        report_button = gr.Button(
            "Generate All Reports",
            variant="primary"
        )

        csv_file = gr.File(label="Download CSV Report")

        excel_file = gr.File(label="Download Excel Report")

        pdf_file = gr.File(label="Download PDF Report")

        report_button.click(
            get_downloads,
            inputs=sequence_state,
            outputs=[
                csv_file,
                excel_file,
                pdf_file
            ]
        )

    gr.Markdown("""
    ---
    **DNA Sequence Analysis and Visualization Tool**

    Developed using Python, Biopython, Gradio, Pandas and Plotly.
    """)


print("All seven application pages have been created!")



print("=" * 60)
print("       DNA SEQUENCE ANALYSIS TOOL")
print("=" * 60)

print("Application: Ready")
print("Input: Multiple FASTA files")
print("Analysis: Basic and Advanced")
print("Visualization: Interactive")
print("Comparison: Pairwise Alignment")
print("Reports: CSV, Excel and PDF")

demo.launch(
    share=True,
    debug=True
)
