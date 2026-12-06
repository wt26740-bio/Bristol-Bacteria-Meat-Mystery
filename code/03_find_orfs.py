from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

records = list(SeqIO.parse("results/representative_sequences.fasta", "fasta"))
print(len(records))
aa_records = []
for record in records:
    dna = record.seq
    best_orf = ""
    best_strand = None
    best_frame = None
    for strand, seq in [("+", dna), ("-", dna.reverse_complement())]:
        for frame in range(3):
            trimmed = seq[frame:]
            trimmed = trimmed[:len(trimmed) - len(trimmed) % 3]
            protein = str(trimmed.translate(table=11))
            for fragment in protein.split("*"):
                if "M" in fragment:
                    if len(fragment) > len(best_orf):
                        best_orf = fragment
                        best_strand = strand
                        best_frame = frame
    print(record.id, best_strand, best_frame, len(best_orf))

    aa_records.append(SeqRecord(Seq(best_orf), id=record.id, description=f"longest ORF strand={best_strand} frame={best_frame} table=11"))
SeqIO.write(aa_records, "results/representative_proteins.fasta", "fasta")