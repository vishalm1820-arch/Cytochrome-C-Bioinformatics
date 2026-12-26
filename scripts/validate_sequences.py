
from Bio import SeqIO
from pathlib import Path

folder = Path("data/raw_sequences")

files = sorted(folder.glob("*.fasta"))

print("=" * 60)
print("CYTOCHROME C SEQUENCE VALIDATION")
print("=" * 60)

print("Total FASTA files:", len(files))

valid_amino_acids = set("ACDEFGHIKLMNPQRSTVWY")

for file in files:

    records = list(SeqIO.parse(file, "fasta"))

    print("\nFile:", file.name)

    if len(records) != 1:
        print("ERROR: Expected exactly one sequence.")
        continue

    record = records[0]
    sequence = str(record.seq).upper()

    invalid = set(sequence) - valid_amino_acids

    print("Accession:", record.id)
    print("Description:", record.description)
    print("Length:", len(sequence))
    print("Invalid characters:", invalid if invalid else "None")

    if not invalid and 90 <= len(sequence) <= 120:
        print("Basic check: PASSED")
    else:
        print("Basic check: NEEDS REVIEW")

print("\nValidation report completed.")
