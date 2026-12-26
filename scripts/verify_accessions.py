
from Bio import Entrez, SeqIO
from pathlib import Path
import pandas as pd
import time

# ============================================================
# CYTOCHROME-C ACCESSION AND SEQUENCE VERIFICATION
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

RAW_DIR = BASE_DIR / "data" / "raw_sequences"
RESULTS_DIR = BASE_DIR / "results"

OUTPUT_FILE = RESULTS_DIR / "accession_verification.csv"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

Entrez.email = "vishalm1820@gmail.com"

# ------------------------------------------------------------
# 1. ACCESSION AND LOCAL FASTA MAPPING
# ------------------------------------------------------------

accession_data = [
    ("chicken", "P67881.2", "chicken_cytochrome_c.fasta"),
    ("chimpanzee", "P99998.2", "chimpanzee_cytochrome_c.fasta"),
    ("cow", "KAO3529537.1", "cow_cytochrome_c.fasta"),
    ("frog", "NP_001085462.1", "frog_cytochrome_c.fasta"),
    ("fruit_fly", "NP_001285984.1", "fruit_fly_cytochrome_c.fasta"),
    ("human", "P99999.2", "human_cytochrome_c.fasta"),
    ("mouse", "AEP27246.1", "mouse_cytochrome_c.fasta"),
    ("rat", "AAA21711.1", "rat_cytochrome_c.fasta"),
    ("yeast", "NP_012582.1", "yeast_cytochrome_c.fasta"),
    ("zebrafish", "Q6IQM2.3", "zebrafish_cytochrome_c.fasta")
]

# ------------------------------------------------------------
# 2. HELPER FUNCTION
# ------------------------------------------------------------

def normalize_sequence(sequence):
    """Normalize protein sequences for comparison."""

    return (
        str(sequence)
        .upper()
        .replace("-", "")
        .replace("*", "")
        .replace(" ", "")
        .replace("\n", "")
    )


# ------------------------------------------------------------
# 3. VERIFICATION FUNCTION
# ------------------------------------------------------------

def verify_accession(species, accession, fasta_filename):

    fasta_path = RAW_DIR / fasta_filename

    result = {
        "Species": species,
        "Accession": accession,
        "NCBI_Description": "",
        "NCBI_Organism": "",
        "Local_Length": "",
        "NCBI_Length": "",
        "Description_Check": "NOT CHECKED",
        "Sequence_Check": "NOT CHECKED",
        "Sequence_Identity_Percentage": "",
        "Status": "FAILED",
        "Error": ""
    }

    try:

        # ----------------------------------------------------
        # Load local FASTA sequence
        # ----------------------------------------------------

        if not fasta_path.exists():
            raise FileNotFoundError(
                f"Local FASTA file not found: {fasta_path}"
            )

        local_record = SeqIO.read(
            fasta_path,
            "fasta"
        )

        local_sequence = normalize_sequence(
            local_record.seq
        )

        result["Local_Length"] = len(local_sequence)

        # ----------------------------------------------------
        # Download NCBI protein record
        # ----------------------------------------------------

        handle = Entrez.efetch(
            db="protein",
            id=accession,
            rettype="gb",
            retmode="text"
        )

        try:
            ncbi_record = SeqIO.read(
                handle,
                "genbank"
            )
        finally:
            handle.close()

        ncbi_sequence = normalize_sequence(
            ncbi_record.seq
        )

        result["NCBI_Description"] = ncbi_record.description

        result["NCBI_Organism"] = (
            ncbi_record.annotations.get(
                "organism",
                "Not available"
            )
        )

        result["NCBI_Length"] = len(ncbi_sequence)

        # ----------------------------------------------------
        # Check protein description
        # ----------------------------------------------------

        if "cytochrome c" in ncbi_record.description.lower():

            result["Description_Check"] = "PASSED"

        else:

            result["Description_Check"] = "REVIEW"

        # ----------------------------------------------------
        # Compare local and NCBI sequences
        # ----------------------------------------------------

        if local_sequence == ncbi_sequence:

            result["Sequence_Check"] = "EXACT MATCH"
            result["Sequence_Identity_Percentage"] = 100.0

        else:

            identical_positions = sum(
                a == b
                for a, b in zip(local_sequence, ncbi_sequence)
            )

            compared_positions = max(
                len(local_sequence),
                len(ncbi_sequence)
            )

            identity = (
                identical_positions / compared_positions * 100
                if compared_positions else 0
            )

            result["Sequence_Identity_Percentage"] = round(
                identity, 2
            )

            result["Sequence_Check"] = "MISMATCH"

        # ----------------------------------------------------
        # Final status
        # ----------------------------------------------------

        if (
            result["Description_Check"] == "PASSED"
            and result["Sequence_Check"] == "EXACT MATCH"
        ):

            result["Status"] = "VERIFIED"

        else:

            result["Status"] = "REVIEW REQUIRED"

    except Exception as error:

        result["Error"] = str(error)

        result["Status"] = "ERROR"

    return result


# ============================================================
# 4. RUN VERIFICATION
# ============================================================

print("=" * 75)
print("CYTOCHROME-C ACCESSION VERIFICATION")
print("=" * 75)

verification_results = []

for index, item in enumerate(accession_data, start=1):

    species, accession, fasta_filename = item

    print(f"\n[{index}/10] Verifying {species}")
    print("-" * 60)

    result = verify_accession(
        species,
        accession,
        fasta_filename
    )

    verification_results.append(result)

    print("Accession:", result["Accession"])
    print("Description:", result["NCBI_Description"])
    print("Organism:", result["NCBI_Organism"])
    print("Local length:", result["Local_Length"])
    print("NCBI length:", result["NCBI_Length"])
    print("Description check:", result["Description_Check"])
    print("Sequence check:", result["Sequence_Check"])
    print("Sequence identity:", result["Sequence_Identity_Percentage"])
    print("Final status:", result["Status"])

    if result["Error"]:
        print("Error:", result["Error"])

    # Respect NCBI request limits.
    if index < len(accession_data):
        time.sleep(0.4)


# ============================================================
# 5. SAVE CSV REPORT
# ============================================================

df = pd.DataFrame(verification_results)

df.to_csv(
    OUTPUT_FILE,
    index=False
)


# ============================================================
# 6. FINAL SUMMARY
# ============================================================

verified = sum(
    result["Status"] == "VERIFIED"
    for result in verification_results
)

review = sum(
    result["Status"] == "REVIEW REQUIRED"
    for result in verification_results
)

errors = sum(
    result["Status"] == "ERROR"
    for result in verification_results
)

print("\n" + "=" * 75)
print("ACCESSION VERIFICATION SUMMARY")
print("=" * 75)

print("Total accessions:", len(accession_data))
print("Verified:", verified)
print("Review required:", review)
print("Errors:", errors)

print("\nOUTPUT FILE")
print("-" * 75)
print(OUTPUT_FILE)

print("\n" + "=" * 75)
print("ACCESSION VERIFICATION COMPLETED")
print("=" * 75)
