from Bio import SeqIO

# Read original FASTA files
kras = list(SeqIO.parse("rcsb_pdb_4OBE.fasta", "fasta"))
complex_6es5 = list(SeqIO.parse("rcsb_pdb_6ES5.fasta", "fasta"))

# Extract KRAS
kras_seq = str(kras[0].seq)

# Extract CID and NCBD by their labels
cid_seq = str(next(
    record.seq for record in complex_6es5
    if "CID" in record.description
))

ncbd_seq = str(next(
    record.seq for record in complex_6es5
    if "NCBD" in record.description
))

sequences = {
    "KRAS": kras_seq,
    "CID": cid_seq,
    "NCBD": ncbd_seq
}

# Save individual FASTA files
for name, sequence in sequences.items():
    with open(f"{name}.fasta", "w") as file:
        file.write(f">{name}\n{sequence}\n")

    print(f"{name}: {len(sequence)} amino acids")
