
from Bio import Entrez, SeqIO
from pathlib import Path

Entrez.email = "vishalm1820@gmail.com"

output_folder = Path("data/raw_sequences")
output_folder.mkdir(parents=True, exist_ok=True)

# Verified NCBI protein accessions
proteins = {
    "frog": "NP_001085462.1",
    "yeast": "NP_012582.1"
}

for name, accession in proteins.items():

    print(f"\nDownloading {name}: {accession}")

    try:
        handle = Entrez.efetch(
            db="protein",
            id=accession,
            rettype="fasta",
            retmode="text"
        )

        record = SeqIO.read(handle, "fasta")
        handle.close()

        output_file = output_folder / f"{name}_cytochrome_c.fasta"

        SeqIO.write(record, output_file, "fasta")

        print("Description:", record.description)
        print("Accession:", record.id)
        print("Length:", len(record.seq))
        print("Saved:", output_file)

    except Exception as error:
        print("Error:", error)

print("\nDownload completed!")
