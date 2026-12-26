
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pathlib import Path
import pandas as pd

# Input and output paths
input_file = Path("data/processed_sequences/all_cytochrome_c.fasta")
output_file = Path("results/protein_properties.csv")

# Create output directory
output_file.parent.mkdir(parents=True, exist_ok=True)

# Store analysis results
results = []

# Read protein sequences
records = SeqIO.parse(input_file, "fasta")

for record in records:

    # Extract species name
    species = record.id.split("|")[0]

    # Extract the correct accession number
    parts = record.id.split("|")

    if len(parts) >= 4 and parts[1] in ["sp", "tr"]:
        accession = parts[2]
    else:
        accession = parts[1]

    # Analyze protein sequence
    sequence = str(record.seq)
    analysis = ProteinAnalysis(sequence)

    # Calculate protein properties
    molecular_weight = analysis.molecular_weight()
    isoelectric_point = analysis.isoelectric_point()
    aromaticity = analysis.aromaticity()

    # Store results
    results.append({
        "Species": species,
        "Accession": accession,
        "Length": len(sequence),
        "Molecular Weight (Da)": round(molecular_weight, 2),
        "Isoelectric Point": round(isoelectric_point, 2),
        "Aromaticity": round(aromaticity, 4)
    })

# Convert results into DataFrame
df = pd.DataFrame(results)

# Display results
print("\nCYTOCHROME-C PROTEIN ANALYSIS")
print("=" * 75)

print(df.to_string(index=False))

print("\n" + "=" * 75)
print("TOTAL SPECIES ANALYZED:", len(df))

# Save results as CSV
df.to_csv(output_file, index=False)

print("\nAnalysis completed successfully!")
print("Results saved to:", output_file)
