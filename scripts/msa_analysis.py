
from pathlib import Path
from Bio import AlignIO
from collections import Counter
import csv

# ==================================================
# 1. PROJECT PATHS
# ==================================================

BASE_DIR = Path(__file__).resolve().parent.parent

ALIGNMENT_FILE = (
    BASE_DIR / "results" / "msa" /
    "cytochrome_c_alignment.aln"
)

OUTPUT_DIR = BASE_DIR / "results" / "msa"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

CONSENSUS_THRESHOLD = 0.50

print("=" * 65)
print("CYTOCHROME-C MULTIPLE SEQUENCE ALIGNMENT ANALYSIS")
print("=" * 65)

# ==================================================
# 2. READ ALIGNMENT
# ==================================================

if not ALIGNMENT_FILE.exists():
    raise FileNotFoundError(
        f"Alignment file not found: {ALIGNMENT_FILE}"
    )

alignment = AlignIO.read(ALIGNMENT_FILE, "clustal")

num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

if num_sequences == 0 or alignment_length == 0:
    raise ValueError("Alignment contains no usable sequences.")

print("\nALIGNMENT INFORMATION")
print("-" * 65)
print("Number of sequences:", num_sequences)
print("Alignment length:", alignment_length)

# ==================================================
# 3. CONSERVATION AND GAP ANALYSIS
# ==================================================

position_results = []

fully_conserved = 0
variable_positions = 0
positions_with_gaps = 0
total_gaps = 0

for position in range(alignment_length):

    residues = [
        str(record.seq[position]).upper()
        for record in alignment
    ]

    non_gap = [residue for residue in residues if residue != "-"]

    gaps = residues.count("-")
    total_gaps += gaps

    if gaps > 0:
        positions_with_gaps += 1

    counts = Counter(non_gap)

    if non_gap:
        most_common_count = counts.most_common(1)[0][1]

        conservation_percentage = (
            most_common_count / len(non_gap)
        ) * 100
    else:
        conservation_percentage = 0

    is_fully_conserved = (
        len(non_gap) == num_sequences
        and len(set(non_gap)) == 1
    )

    if is_fully_conserved:
        fully_conserved += 1
    else:
        variable_positions += 1

    position_results.append({
        "Position": position + 1,
        "Residues": "".join(residues),
        "Gap_Count": gaps,
        "Gap_Percentage": round(
            gaps / num_sequences * 100, 2
        ),
        "Conservation_Percentage": round(
            conservation_percentage, 2
        ),
        "Fully_Conserved": is_fully_conserved
    })

# ==================================================
# 4. MAJORITY-RULE CONSENSUS SEQUENCE
# ==================================================

consensus = []

for position in range(alignment_length):

    residues = [
        str(record.seq[position]).upper()
        for record in alignment
        if str(record.seq[position]) != "-"
    ]

    if not residues:
        consensus.append("X")
        continue

    counts = Counter(residues)

    most_common_count = counts.most_common(1)[0][1]

    winners = [
        residue
        for residue, count in counts.items()
        if count == most_common_count
    ]

    # Use a residue only if it has at least 50%
    # support among all sequences.
    if (
        most_common_count / num_sequences
        >= CONSENSUS_THRESHOLD
    ):
        consensus.append(winners[0])
    else:
        consensus.append("X")

consensus_sequence = "".join(consensus)

# ==================================================
# 5. OVERALL GAP PERCENTAGE
# ==================================================

total_alignment_cells = num_sequences * alignment_length

overall_gap_percentage = (
    total_gaps / total_alignment_cells
) * 100

conservation_percentage = (
    fully_conserved / alignment_length
) * 100

# ==================================================
# 6. PRINT ANALYSIS SUMMARY
# ==================================================

print("\nCONSERVATION SUMMARY")
print("-" * 65)

print("Fully conserved positions:", fully_conserved)
print("Variable positions:", variable_positions)

print(
    "Fully conserved percentage:",
    f"{conservation_percentage:.2f}%"
)

print("Positions containing gaps:", positions_with_gaps)
print("Total gaps:", total_gaps)

print(
    "Overall gap percentage:",
    f"{overall_gap_percentage:.2f}%"
)

# ==================================================
# 7. PRINT CONSENSUS SEQUENCE
# ==================================================

print("\nCONSENSUS SEQUENCE")
print("-" * 65)

print(consensus_sequence)

print(
    "\nConsensus length:",
    len(consensus_sequence),
    "positions"
)

print(
    "Ambiguous consensus positions (X):",
    consensus_sequence.count("X")
)

# ==================================================
# 8. SAVE CONSERVATION CSV
# ==================================================

conservation_file = OUTPUT_DIR / "msa_conservation.csv"

with open(
    conservation_file,
    "w",
    newline="",
    encoding="utf-8"
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=position_results[0].keys()
    )

    writer.writeheader()
    writer.writerows(position_results)

# ==================================================
# 9. SAVE CONSENSUS FASTA
# ==================================================

consensus_file = OUTPUT_DIR / "consensus_sequence.fasta"

with open(
    consensus_file,
    "w",
    encoding="utf-8"
) as file:

    file.write(">Cytochrome_C_Majority_Consensus\n")

    for i in range(0, len(consensus_sequence), 60):
        file.write(
            consensus_sequence[i:i + 60] + "\n"
        )

# ==================================================
# 10. FINAL OUTPUT
# ==================================================

print("\nOUTPUT FILES")
print("-" * 65)

print("Conservation CSV:")
print(conservation_file)

print("\nConsensus FASTA:")
print(consensus_file)

print("\n" + "=" * 65)
print("MSA ANALYSIS COMPLETED SUCCESSFULLY")
print("=" * 65)
