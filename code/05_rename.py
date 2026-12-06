from Bio import SeqIO
names = dict(line.split() for line in open("results/names.txt"))
records = list(SeqIO.parse("results/all_proteins.fasta", "fasta"))
for r in records:
    key = r.id
    r.id = names[key.split()[0]]
    r.description = ""
SeqIO.write(records, "results/all_renamed.fasta", "fasta")