
from pathlib import Path
import re
import matplotlib.pyplot as plt
from Bio import Phylo

# ============================================================
# CYTOCHROME-C PHYLOGENETIC TREE VISUALIZATION
# Generates:
# 1. Ordinary Neighbor-Joining tree
# 2. Bootstrap-supported Neighbor-Joining tree
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = BASE_DIR / "results"
OUTPUT_DIR = BASE_DIR / "figures"

NJ_INPUT = RESULTS_DIR / "phylogenetic_tree.nwk"
BOOTSTRAP_INPUT = RESULTS_DIR / "bootstrap_tree.nwk"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Output files
NJ_PNG = OUTPUT_DIR / "phylogenetic_tree_publication.png"
NJ_PDF = OUTPUT_DIR / "phylogenetic_tree_publication.pdf"

BOOTSTRAP_PNG = OUTPUT_DIR / "bootstrap_tree.png"
BOOTSTRAP_PDF = OUTPUT_DIR / "bootstrap_tree.pdf"


print("=" * 70)
print("CYTOCHROME-C PHYLOGENETIC TREE VISUALIZATION")
print("=" * 70)


# ------------------------------------------------------------
# 1. CHECK INPUT FILES
# ------------------------------------------------------------

for file in [NJ_INPUT, BOOTSTRAP_INPUT]:

    if not file.exists():
        raise FileNotFoundError(
            f"Required tree file not found: {file}"
        )


# ------------------------------------------------------------
# 2. SPECIES LABELS
# ------------------------------------------------------------

def species_label(clade):

    if clade.is_terminal():

        name = clade.name or "Unknown"

        # Display species names without accession numbers.
        return name.split("|")[0]

    return None


# ------------------------------------------------------------
# 3. EXTRACT BOOTSTRAP SUPPORT
# ------------------------------------------------------------

def extract_bootstrap_support(tree):

    support_values = {}

    for clade in tree.get_nonterminals():

        node_name = clade.name or ""

        # Examples:
        # Inner198.50 = Node 1, support 98.50
        # Inner2100.00 = Node 2, support 100.00

        match = re.fullmatch(
            r"Inner([1-8])((?:100(?:\.0+)?|[0-9]{2}\.[0-9]+))",
            node_name
        )

        if match:

            node_number = int(match.group(1))
            support = float(match.group(2))

            clade.confidence = support
            clade.name = None

            support_values[node_number] = support

        elif node_name.startswith("Inner"):

            # Remove unsupported internal node names.
            clade.name = None

    return support_values


# ------------------------------------------------------------
# 4. TREE DRAWING FUNCTION
# ------------------------------------------------------------

def draw_tree(
    tree,
    title,
    subtitle,
    png_file,
    pdf_file,
    show_confidence=False
):

    fig, ax = plt.subplots(figsize=(15, 10))

    Phylo.draw(
        tree,
        axes=ax,
        label_func=species_label,
        do_show=False,
        show_confidence=show_confidence
    )

    ax.set_title(
        f"{title}\n{subtitle}",
        fontsize=16,
        fontweight="bold",
        pad=22
    )

    ax.set_xlabel(
        "Evolutionary Distance (Branch Length)",
        fontsize=12
    )

    ax.set_ylabel("Species", fontsize=12)

    ax.tick_params(
        axis="both",
        labelsize=10
    )

    ax.grid(
        axis="x",
        linestyle="--",
        alpha=0.35
    )

    plt.tight_layout()

    # Save high-resolution PNG.
    fig.savefig(
        png_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    # Save PDF.
    fig.savefig(
        pdf_file,
        format="pdf",
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(f"\nPNG saved: {png_file}")
    print(f"PDF saved: {pdf_file}")


# ------------------------------------------------------------
# 5. LOAD ORDINARY NEIGHBOR-JOINING TREE
# ------------------------------------------------------------

print("\n1. ORDINARY NEIGHBOR-JOINING TREE")
print("-" * 70)

nj_tree = Phylo.read(NJ_INPUT, "newick")

print(f"Number of species: {len(nj_tree.get_terminals())}")

draw_tree(
    tree=nj_tree,
    title="Cytochrome-C Phylogenetic Tree",
    subtitle="Neighbor-Joining Method",
    png_file=NJ_PNG,
    pdf_file=NJ_PDF,
    show_confidence=False
)


# ------------------------------------------------------------
# 6. LOAD BOOTSTRAP TREE
# ------------------------------------------------------------

print("\n2. BOOTSTRAP PHYLOGENETIC TREE")
print("-" * 70)

bootstrap_tree = Phylo.read(BOOTSTRAP_INPUT, "newick")

print(
    f"Number of species: "
    f"{len(bootstrap_tree.get_terminals())}"
)

support_values = extract_bootstrap_support(bootstrap_tree)


# ------------------------------------------------------------
# 7. DISPLAY BOOTSTRAP SUPPORT VALUES
# ------------------------------------------------------------

print("\nBOOTSTRAP SUPPORT VALUES")
print("-" * 70)

for node_number in sorted(support_values):

    print(
        f"Internal node {node_number}: "
        f"{support_values[node_number]:.2f}%"
    )


# ------------------------------------------------------------
# 8. DRAW BOOTSTRAP TREE
# ------------------------------------------------------------

draw_tree(
    tree=bootstrap_tree,
    title="Cytochrome-C Phylogenetic Tree",
    subtitle="Neighbor-Joining with Bootstrap Support",
    png_file=BOOTSTRAP_PNG,
    pdf_file=BOOTSTRAP_PDF,
    show_confidence=True
)


# ------------------------------------------------------------
# 9. FINAL SUMMARY
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("PHYLOGENETIC TREE GENERATION COMPLETED")
print("=" * 70)

print("\nGENERATED FIGURES")
print("-" * 70)

print("Figure 3: Ordinary Neighbor-Joining Tree")
print(NJ_PNG)

print("\nFigure 4: Bootstrap Phylogenetic Tree")
print(BOOTSTRAP_PNG)

print("\nTotal species:", len(nj_tree.get_terminals()))
print("Bootstrap replicates: 1,000")

print("\n" + "=" * 70)
