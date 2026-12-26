from pathlib import Path
import pandas as pd

from Bio import AlignIO

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn


# =====================================================
# CYTOCHROME-C SCIENTIFIC REPORT GENERATOR
# =====================================================

BASE_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = BASE_DIR / "results"
MSA_DIR = RESULTS_DIR / "msa"
FIGURES_DIR = BASE_DIR / "figures"
REPORTS_DIR = BASE_DIR / "reports"

REPORTS_DIR.mkdir(exist_ok=True)

OUTPUT_FILE = (
    REPORTS_DIR / "Cytochrome_C_Bioinformatics_Report.docx"
)


# =====================================================
# STUDENT DETAILS
# =====================================================

AUTHOR_NAME = "M. Vishal"

INSTITUTION = "Rajalakshmi Engineering College"

DEPARTMENT = "Department of Biotechnology"

ACADEMIC_YEAR = "2026"


# =====================================================
# PROJECT FILE PATHS
# =====================================================

FILES = {
    "accessions": RESULTS_DIR / "accession_verification.csv",

    "properties": RESULTS_DIR / "protein_properties.csv",

    "alignment": MSA_DIR / "cytochrome_c_alignment.aln",

    "conservation": MSA_DIR / "msa_conservation.csv",

    "pairwise": MSA_DIR / "pairwise_identity.csv",

    "alignment_quality": MSA_DIR / "alignment_quality.csv",

    "consensus": MSA_DIR / "consensus_sequence.fasta",

    "tree": RESULTS_DIR / "phylogenetic_tree.nwk",

    "bootstrap_tree": RESULTS_DIR / "bootstrap_tree.nwk",
}


# =====================================================
# FIGURE FILES
# =====================================================

FIGURES = [
    (
        "msa_conservation_plot.png",
        "Figure 1. Multiple sequence alignment conservation and gap distribution."
    ),

    (
        "pairwise_identity_heatmap.png",
        "Figure 2. Pairwise sequence identity heatmap."
    ),

    (
        "phylogenetic_tree_publication.png",
        "Figure 3. Neighbor-Joining phylogenetic tree."
    ),

    (
        "bootstrap_tree.png",
        "Figure 4. Bootstrap phylogenetic tree based on 1,000 replicates."
    ),
]


# =====================================================
# CREATE WORD DOCUMENT
# =====================================================

doc = Document()

section = doc.sections[0]

section.top_margin = Inches(0.7)
section.bottom_margin = Inches(0.7)
section.left_margin = Inches(0.75)
section.right_margin = Inches(0.75)


# =====================================================
# FONT FORMATTING
# =====================================================

styles = doc.styles

styles["Normal"].font.name = "Times New Roman"
styles["Normal"].font.size = Pt(11)

styles["Normal"].paragraph_format.space_after = Pt(6)
styles["Normal"].paragraph_format.line_spacing = 1.15

styles["Heading 1"].font.name = "Times New Roman"
styles["Heading 1"].font.size = Pt(16)
styles["Heading 1"].font.bold = True
styles["Heading 1"].font.color.rgb = RGBColor(31, 78, 121)

styles["Heading 2"].font.name = "Times New Roman"
styles["Heading 2"].font.size = Pt(13)
styles["Heading 2"].font.bold = True
styles["Heading 2"].font.color.rgb = RGBColor(31, 78, 121)


# =====================================================
# HELPER FUNCTIONS
# =====================================================

def shade_cell(cell, color="D9EAF7"):

    tc_pr = cell._tc.get_or_add_tcPr()

    shading = OxmlElement("w:shd")

    shading.set(qn("w:fill"), color)

    tc_pr.append(shading)


def add_page_number(paragraph):

    run = paragraph.add_run()

    field = OxmlElement("w:fldSimple")

    field.set(qn("w:instr"), "PAGE")

    run._r.addnext(field)


def configure_header_footer(section):

    header = section.header.paragraphs[0]

    header.text = "CYTOCHROME-C BIOINFORMATICS PROJECT"

    header.alignment = WD_ALIGN_PARAGRAPH.CENTER

    for run in header.runs:

        run.font.name = "Times New Roman"
        run.font.size = Pt(9)
        run.font.bold = True

    footer = section.footer.paragraphs[0]

    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER

    footer.add_run("Page ")

    add_page_number(footer)


configure_header_footer(section)


def add_table(headers, rows, font_size=8):

    table = doc.add_table(
        rows=1,
        cols=len(headers)
    )

    table.alignment = WD_TABLE_ALIGNMENT.CENTER

    table.style = "Table Grid"

    header_row = table.rows[0]

    tr_pr = header_row._tr.get_or_add_trPr()

    tbl_header = OxmlElement("w:tblHeader")

    tbl_header.set(qn("w:val"), "true")

    tr_pr.append(tbl_header)

    for i, header in enumerate(headers):

        cell = header_row.cells[i]

        cell.text = str(header)

        cell.vertical_alignment = (
            WD_CELL_VERTICAL_ALIGNMENT.CENTER
        )

        shade_cell(cell)

        for paragraph in cell.paragraphs:

            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER

            for run in paragraph.runs:

                run.bold = True
                run.font.name = "Times New Roman"
                run.font.size = Pt(font_size)

    for row in rows:

        cells = table.add_row().cells

        for i, value in enumerate(row):

            cells[i].text = str(value)

            cells[i].vertical_alignment = (
                WD_CELL_VERTICAL_ALIGNMENT.CENTER
            )

            for paragraph in cells[i].paragraphs:

                for run in paragraph.runs:

                    run.font.name = "Times New Roman"
                    run.font.size = Pt(font_size)

    doc.add_paragraph()

    return table


def add_figure(filename, caption, width=6.35):

    image_path = FIGURES_DIR / filename

    if not image_path.exists():

        print("WARNING: Missing figure:", filename)

        return False

    paragraph = doc.add_paragraph()

    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER

    paragraph.add_run().add_picture(
        str(image_path),
        width=Inches(width)
    )

    caption_paragraph = doc.add_paragraph()

    caption_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER

    run = caption_paragraph.add_run(caption)

    run.italic = True

    run.font.name = "Times New Roman"

    run.font.size = Pt(9)

    return True


def load_csv(path):

    if path.exists():

        return pd.read_csv(path)

    print("WARNING: Missing CSV:", path.name)

    return pd.DataFrame()


def clean_species_label(value):

    label = str(value).split("|")[0]

    return label.replace("_", " ").title()


def add_bullet(text):

    doc.add_paragraph(
        text,
        style="List Bullet"
    )