
from pathlib import Path
from Bio import AlignIO
from itertools import combinations
import csv

# Input and output paths
alignment_file = Path("results/msa/cytochrome_c_alignment.aln")
output_dir = Path("results/msa")
output_dir.mkdir(parents=True, exist_ok=True)

# Read alignment
alignment = AlignIO.read(alignment_file, "clustal")

num_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

print("=" * 55)
print("MULTIPLE SEQUENCE ALIGNMENT QUALITY REPORT")
print("=" * 55)

print(f"Number of sequences: {num_sequences}")
print(f"Alignment length: {alignment_length}")

# Analyse each alignment position
position_data = []

for position in range(alignment_length):
    residues = [
        str(record.seq[position]).upper()
        for record in alignment
    ]

    non_gap = [r for r in residues if r != "-"]
    gaps = residues.count("-")

    if non_gap:
        counts = {
            residue: non_gap.count(residue)
            for residue in set(non_gap)
        }
        maximum_count = max(counts.values())
        identity_percentage = maximum_count / len(non_gap) * 100
    else:
        identity_percentage = 0

    fully_conserved = (
        len(non_gap) == num_sequences
        and len(set(non_gap)) == 1
    )

    position_data.append({
        "Position": position + 1,
        "Gap_Count": gaps,
        "Gap_Percentage": gaps / num_sequences * 100,
        "Identity_Percentage": identity_percentage,
        "Fully_Conserved": fully_conserved
    })

# Summary
fully_conserved_count = sum(
    item["Fully_Conserved"] for item in position_data
)

variable_count = alignment_length - fully_conserved_count

total_gaps = sum(item["Gap_Count"] for item in position_data)

print("\nALIGNMENT SUMMARY")
print("-" * 55)
print(f"Fully conserved positions: {fully_conserved_count}")
print(f"Variable positions: {variable_count}")
print(
    f"Fully conserved percentage: "
    f"{fully_conserved_count / alignment_length * 100:.2f}%"
)
print(f"Total gaps: {total_gaps}")
print(
    f"Overall gap percentage: "
    f"{total_gaps / (num_sequences * alignment_length) * 100:.2f}%"
)

# Save position-wise report
csv_file = output_dir / "alignment_quality.csv"

with open(csv_file, "w", newline="") as file:
    writer = csv.DictWriter(
        file,
        fieldnames=position_data[0].keys()
    )
    writer.writeheader()
    writer.writerows(position_data)

# Pairwise sequence identity
pairwise_file = output_dir / "pairwise_identity.csv"

with open(pairwise_file, "w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow([
        "Species_1",
        "Species_2",
        "Identical_Positions",
        "Compared_Positions",
        "Identity_Percentage"
    ])

    print("\nPAIRWISE SEQUENCE IDENTITY")
    print("-" * 55)

    for seq1, seq2 in combinations(alignment, 2):
        pairs = [
            (a, b)
            for a, b in zip(seq1.seq, seq2.seq)
            if a != "-" and b != "-"
        ]

        identical = sum(a == b for a, b in pairs)
        compared = len(pairs)

        identity = (
            identical / compared * 100
            if compared else 0
        )

        writer.writerow([
            seq1.id,
            seq2.id,
            identical,
            compared,
            round(identity, 2)
        ])

        print(
            f"{seq1.id} vs {seq2.id}: "
            f"{identity:.2f}%"
        )

print("\nREPORTS SAVED")
print(f"1. {csv_file}")
print(f"2. {pairwise_file}")

print("\nAnalysis completed successfully.")
