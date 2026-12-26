
from pathlib import Path
import random
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from Bio import AlignIO, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)

# ==========================================
# 1. PROJECT PATHS AND SETTINGS
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent

ALIGNMENT_FILE = (
    BASE_DIR / "results" / "msa" / "cytochrome_c_alignment.aln"
)
TREE_FILE = BASE_DIR / "results" / "bootstrap_tree.nwk"
IMAGE_FILE = BASE_DIR / "figures" / "bootstrap_tree.png"

BOOTSTRAP_REPLICATES = 1000
RANDOM_SEED = 42

random.seed(RANDOM_SEED)

TREE_FILE.parent.mkdir(parents=True, exist_ok=True)
IMAGE_FILE.parent.mkdir(parents=True, exist_ok=True)

# ==========================================
# 2. READ ALIGNMENT
# ==========================================

print("=" * 60)
print("CYTOCHROME-C BOOTSTRAP ANALYSIS")
print("=" * 60)

if not ALIGNMENT_FILE.exists():
    raise FileNotFoundError(
        f"Alignment file not found: {ALIGNMENT_FILE}"
    )

alignment = AlignIO.read(str(ALIGNMENT_FILE), "clustal")

n_sequences = len(alignment)
n_positions = alignment.get_alignment_length()

print("\nNumber of species:", n_sequences)
print("Alignment length:", n_positions)
print("Bootstrap replicates:", BOOTSTRAP_REPLICATES)

if n_sequences < 4 or n_positions == 0:
    raise ValueError("Insufficient alignment data.")

taxa = frozenset(record.id for record in alignment)

# ==========================================
# 3. IDENTIFY UNROOTED TREE SPLITS
# ==========================================

def canonical_split(clade, all_taxa):

    side_a = frozenset(
        terminal.name
        for terminal in clade.get_terminals()
    )

    side_b = all_taxa - side_a

    # Ignore terminal branches and trivial splits
    if len(side_a) < 2 or len(side_b) < 2:
        return None

    a = tuple(sorted(side_a))
    b = tuple(sorted(side_b))

    # Store BOTH sides of the split in a consistent order
    return tuple(sorted((a, b)))


# ==========================================
# 4. CONSTRUCT ORIGINAL NJ TREE
# ==========================================

calculator = DistanceCalculator("identity")
constructor = DistanceTreeConstructor()

distance_matrix = calculator.get_distance(alignment)
original_tree = constructor.nj(distance_matrix)

print("\nOriginal Neighbor-Joining tree constructed.")

# Store original tree clades by unique unrooted split.
original_clades_by_split = {}

for clade in original_tree.get_nonterminals():

    split = canonical_split(clade, taxa)

    if split is not None:
        original_clades_by_split.setdefault(
            split, []
        ).append(clade)

# ==========================================
# 5. BOOTSTRAP RESAMPLING
# ==========================================

print("\nPerforming bootstrap analysis...")

support_counts = {}

for replicate in range(BOOTSTRAP_REPLICATES):

    sampled_columns = [
        random.randrange(n_positions)
        for _ in range(n_positions)
    ]

    sampled_records = []

    for record in alignment:

        sequence = str(record.seq)

        sampled_sequence = "".join(
            sequence[i] for i in sampled_columns
        )

        new_record = record[:]
        new_record.seq = record.seq.__class__(
            sampled_sequence
        )

        sampled_records.append(new_record)

    sampled_alignment = MultipleSeqAlignment(
        sampled_records
    )

    sampled_distance = calculator.get_distance(
        sampled_alignment
    )

    bootstrap_tree = constructor.nj(sampled_distance)

    replicate_splits = set()

    for clade in bootstrap_tree.get_nonterminals():

        split = canonical_split(clade, taxa)

        if split is not None:
            replicate_splits.add(split)

    for split in replicate_splits:

        support_counts[split] = (
            support_counts.get(split, 0) + 1
        )

    if (replicate + 1) % 100 == 0:
        print(
            f"Completed {replicate + 1}/"
            f"{BOOTSTRAP_REPLICATES} replicates"
        )

# ==========================================
# 6. CALCULATE BRANCH SUPPORT
# ==========================================

print("\nBOOTSTRAP SUPPORT VALUES")
print("-" * 60)

for split, clades in sorted(
    original_clades_by_split.items()
):

    count = support_counts.get(split, 0)

    confidence = (
        count / BOOTSTRAP_REPLICATES
    ) * 100

    # Apply support to all clades representing this split
    for clade in clades:
        clade.confidence = confidence

    side_a, side_b = split

    print(
        f"{confidence:5.1f}% support: "
        f"{' + '.join(side_a)}"
        f" | "
        f"{' + '.join(side_b)}"
    )

# ==========================================
# 7. SAVE NEWICK TREE
# ==========================================

Phylo.write(
    original_tree,
    str(TREE_FILE),
    "newick"
)

print("\nNewick tree saved:", TREE_FILE)

# ==========================================
# 8. VISUALIZE BOOTSTRAP TREE
# ==========================================

fig, ax = plt.subplots(figsize=(15, 10))

Phylo.draw(
    original_tree,
    axes=ax,
    do_show=False,
    show_confidence=True,
    label_func=lambda clade: (
        clade.name if clade.is_terminal() else None
    )
)

ax.set_title(
    "Cytochrome-C Phylogenetic Tree\n"
    "Neighbor-Joining with Bootstrap Support",
    fontsize=16,
    fontweight="bold",
    pad=20
)

ax.set_xlabel(
    "Evolutionary Distance",
    fontsize=12
)

ax.set_ylabel("")
ax.set_yticks([])

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()

plt.savefig(
    IMAGE_FILE,
    dpi=300,
    bbox_inches="tight",
    format="png"
)

plt.close(fig)

# ==========================================
# 9. FINAL SUMMARY
# ==========================================

print("\n" + "=" * 60)
print("BOOTSTRAP ANALYSIS COMPLETED")
print("=" * 60)

print("Species analyzed:", n_sequences)
print("Alignment positions:", n_positions)
print("Bootstrap replicates:", BOOTSTRAP_REPLICATES)
print("Random seed:", RANDOM_SEED)

print("\nOUTPUT FILES")
print("Newick:", TREE_FILE)
print("PNG:", IMAGE_FILE)

print("\nAll outputs generated successfully!")
