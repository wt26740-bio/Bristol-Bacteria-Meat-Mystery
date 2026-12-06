import sys
from Bio import Entrez, SeqIO
Entrez.email = "student@example.com"
accessions = sys.argv[2:]
handle = Entrez.efetch(db="protein", id=",".join(accessions), rettype="fasta", retmode="text")
records = list(SeqIO.parse(handle, "fasta"))
for record in records:
    print(record.id, len(record.seq), record.description)
SeqIO.write(records, sys.argv[1], "fasta")