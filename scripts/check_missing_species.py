
from Bio import Entrez, SeqIO
from io import StringIO

Entrez.email = "vishalm1820@gmail.com"

organisms = {
    "frog": "Xenopus laevis",
    "yeast": "Saccharomyces cerevisiae"
}

for name, organism in organisms.items():

    print("\n" + "=" * 50)
    print("SEARCHING:", name)
    print("=" * 50)

    query = f'"cytochrome c"[All Fields] AND "{organism}"[Organism]'

    search = Entrez.esearch(
        db="protein",
        term=query,
        retmax=30
    )

    results = Entrez.read(search)
    search.close()

    ids = results["IdList"]

    print("Records found:", len(ids))

    if not ids:
        continue

    fetch = Entrez.efetch(
        db="protein",
        id=",".join(ids),
        rettype="fasta",
        retmode="text"
    )

    records = list(SeqIO.parse(fetch, "fasta"))
    fetch.close()

    for record in records[:15]:
        print("\nDescription:", record.description)
        print("Accession:", record.id)
        print("Length:", len(record.seq))
