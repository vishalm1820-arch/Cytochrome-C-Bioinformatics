
from pathlib import Path
from Bio import SeqIO
from collections import defaultdict

# ==========================================
# 1. PROJECT PATHS
# ==========================================

BASE_DIR = Path(__file__).resolve().parent.parent
INPUT_DIR = BASE_DIR / "data" / "raw_sequences"

VALID_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

print("=" * 65)
print("CYTOCHROME-C SEQUENCE QUALITY VALIDATION")
print("=" * 65)

# ==========================================
# 2. FIND FASTA FILES
# ==========================================

fasta_files = sorted(INPUT_DIR.glob("*.fasta"))

if not fasta_files:
    raise FileNotFoundError(
        f"No FASTA files found in {INPUT_DIR}"
    )

print(f"\nFASTA files found: {len(fasta_files)}")

all_sequences = []
overall_valid = True
total_records = 0

# ==========================================
# 3. VALIDATE SEQUENCES
# ==========================================

for file in fasta_files:

    records = list(SeqIO.parse(file, "fasta"))

    if not records:
        print(f"\n{file.name}: ERROR - No sequences found")
        overall_valid = False
        continue

    for record in records:

        total_records += 1
        sequence = str(record.seq).upper()

        print(f"\nFile: {file.name}")
        print(f"Sequence ID: {record.id}")

        if not sequence:
            print("STATUS: ERROR - Empty sequence")
            overall_valid = False
            continue

        # Allow a stop symbol only at the final position
        protein_sequence = sequence

        if sequence.endswith("*"):
            protein_sequence = sequence[:-1]

        invalid_chars = set(protein_sequence) - VALID_AMINO_ACIDS

        # Also catches internal stop symbols and gaps
        if invalid_chars:
            print(
                "STATUS: ERROR - Invalid characters:",
                sorted(invalid_chars)
            )
            overall_valid = False
            continue

        print("STATUS: VALID")
        print("Protein length:", len(protein_sequence))

        all_sequences.append({
            "file": file.name,
            "id": record.id,
            "sequence": protein_sequence
        })

# ==========================================
# 4. DUPLICATE SEQUENCE ANALYSIS
# ==========================================

print("\n" + "=" * 65)
print("DUPLICATE SEQUENCE ANALYSIS")
print("=" * 65)

sequence_groups = defaultdict(list)

for item in all_sequences:
    sequence_groups[item["sequence"]].append(item)

duplicates_found = False

for sequence, records in sequence_groups.items():

    if len(records) > 1:
        duplicates_found = True

        print("\nIdentical sequence detected:")

        for item in records:
            print(f"  {item['file']} | {item['id']}")

if not duplicates_found:
    print("No identical sequences detected.")

# ==========================================
# 5. SEQUENCE LENGTH SUMMARY
# ==========================================

print("\n" + "=" * 65)
print("SEQUENCE LENGTH SUMMARY")
print("=" * 65)

if all_sequences:

    lengths = [len(item["sequence"]) for item in all_sequences]

    print("Total FASTA records:", total_records)
    print("Valid sequences:", len(all_sequences))
    print("Shortest sequence:", min(lengths))
    print("Longest sequence:", max(lengths))
    print("Average sequence length:", round(sum(lengths) / len(lengths), 2))

# ==========================================
# 6. FINAL VALIDATION RESULT
# ==========================================

print("\n" + "=" * 65)
print("FINAL VALIDATION RESULT")
print("=" * 65)

if overall_valid and len(all_sequences) == total_records:
    print("SUCCESS: All sequences passed basic character validation.")
else:
    print("WARNING: One or more sequences require correction.")

print("\nSequence quality validation completed.")
