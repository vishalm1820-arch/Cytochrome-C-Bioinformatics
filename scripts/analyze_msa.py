
from Bio import AlignIO
from collections import Counter
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# Project paths
input_file = Path("results/msa/cytochrome_c_alignment.aln")
output_folder = Path("results/msa")
figures_folder = Path("figures")

output_folder.mkdir(parents=True, exist_ok=True)
figures_folder.mkdir(parents=True, exist_ok=True)

# Read the Clustal alignment
alignment = AlignIO.read(input_file, "clustal")

number_of_sequences = len(alignment)
alignment_length = alignment.get_alignment_length()

print("=" * 65)
print("CYTOCHROME-C MSA CONSERVATION ANALYSIS")
print("=" * 65)

print("Number of species:", number_of_sequences)
print("Alignment length:", alignment_length)

# Analyse every alignment position
position_results = []
consensus = []

for position in range(alignment_length):

    residues = [
        str(record.seq[position]).upper()
        for record in alignment
        if str(record.seq[position]).upper() != "-"
    ]

    counts = Counter(residues)
    most_common_residue, most_common_count = counts.most_common(1)[0]

    non_gap_count = len(residues)
    conservation = (most_common_count / non_gap_count) * 100

    if conservation == 100:
        status = "Fully conserved"
    else:
        status = "Variable"

    consensus.append(most_common_residue)

    position_results.append({
        "Alignment_Position": position + 1,
        "Consensus_Amino_Acid": most_common_residue,
        "Non_Gap_Sequences": non_gap_count,
        "Most_Common_Count": most_common_count,
        "Conservation_Percentage": round(conservation, 2),
        "Status": status,
        "Amino_Acid_Variants": ", ".join(
            f"{aa}:{count}" for aa, count in sorted(counts.items())
        )
    })

# Save position-wise analysis
df = pd.DataFrame(position_results)

df.to_csv(
    output_folder / "msa_conservation.csv",
    index=False
)

# Separate conserved and variable positions
conserved = df[df["Status"] == "Fully conserved"]
variable = df[df["Status"] == "Variable"]

# Save consensus sequence
with open(output_folder / "consensus_sequence.fasta", "w") as file:
    file.write(">Cytochrome_c_consensus\n")
    sequence = "".join(consensus)

    for i in range(0, len(sequence), 60):
        file.write(sequence[i:i + 60] + "\n")

# Print summary
print("\nMSA ANALYSIS SUMMARY")
print("-" * 65)

print("Total alignment positions:", alignment_length)
print("Fully conserved positions:", len(conserved))
print("Variable positions:", len(variable))

print(
    "Overall fully conserved percentage:",
    round(len(conserved) / alignment_length * 100, 2),
    "%"
)

print("\nFully conserved positions:")
print(conserved["Alignment_Position"].tolist())

print("\nFirst 20 variable positions:")
print(variable["Alignment_Position"].head(20).tolist())

print("\nConsensus sequence:")
print(sequence)

# Create conservation graph
plt.figure(figsize=(14, 5))

plt.plot(
    df["Alignment_Position"],
    df["Conservation_Percentage"],
    marker="o",
    markersize=3
)

plt.xlabel("Alignment Position")
plt.ylabel("Conservation (%)")
plt.title("Cytochrome-c Amino Acid Conservation Across 10 Species")
plt.ylim(0, 105)
plt.grid(True, alpha=0.3)
plt.tight_layout()

plt.savefig(
    figures_folder / "msa_conservation.png",
    dpi=300
)

plt.close()

print("\nAnalysis completed successfully!")
print("CSV saved: results/msa/msa_conservation.csv")
print("Consensus saved: results/msa/consensus_sequence.fasta")
print("Graph saved: figures/msa_conservation.png")
