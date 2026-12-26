
from Bio import SeqIO
from pathlib import Path

input_folder = Path("data/raw_sequences")
output_folder = Path("data/processed_sequences")

output_folder.mkdir(parents=True, exist_ok=True)

combined_records = []

for file in sorted(input_folder.glob("*.fasta")):

    records = list(SeqIO.parse(file, "fasta"))

    if len(records) != 1:
        print("Skipping:", file.name)
        continue

    record = records[0]

    species = file.stem.replace("_cytochrome_c", "")

    original_accession = record.id
    original_description = record.description

    record.id = f"{species}|{original_accession}"
    record.name = species
    record.description = f"{species} | {original_description}"

    combined_records.append(record)

output_file = output_folder / "all_cytochrome_c.fasta"

SeqIO.write(combined_records, output_file, "fasta")

print("Combined FASTA updated!")
print("Total sequences:", len(combined_records))
print("Original accessions preserved.")
print("Saved to:", output_file)
