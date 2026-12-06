from Bio import SeqIO

# Read KRAS
kras_records = list(SeqIO.parse("rcsb_pdb_4OBE.fasta", "fasta"))

# Read 6ES5 (CID and NCBD)
complex_records = list(SeqIO.parse("rcsb_pdb_6ES5.fasta", "fasta"))

# Print all sequences
for record in kras_records + complex_records:
    print("ID:", record.id)
    print("Description:", record.description)
    print("Length:", len(record.seq))
    print("Sequence:", record.seq)
    print()
