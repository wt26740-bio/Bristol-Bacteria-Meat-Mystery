from Bio import Entrez, SeqIO
accessions = ["16131817", "446185243", "1933730567", "1933730112"]
handle = Entrez.efetch(db="protein", id=",".join(accessions), rettype="fasta", retmode="text")
records = list(SeqIO.parse(handle, "fasta"))
for record in records:
    print(record.id, len(record.seq), record.description)
SeqIO.write(records, "results/outgroup_candidates.fasta", "fasta")