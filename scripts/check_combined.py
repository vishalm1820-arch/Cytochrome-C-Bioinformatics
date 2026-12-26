
from Bio import SeqIO
from pathlib import Path

file = Path("data/processed_sequences/all_cytochrome_c.fasta")

records = list(SeqIO.parse(file, "fasta"))

print("=" * 55)
print("COMBINED FASTA DATASET")
print("=" * 55)

for record in records:
    print("\nHeader:", record.description)
    print("Length:", len(record.seq))

print("\nTotal sequences:", len(records))

if len(records) == 10:
    print("Dataset check: PASSED")
else:
    print("Dataset check: NEEDS REVIEW")
