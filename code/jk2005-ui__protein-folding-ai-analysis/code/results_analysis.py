# SET UP FOLDERS FOR ANALYSIS
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser

# base path
folder = Path(r"C:\Users\jiyak\bio427-a1")

# experimental structure path
kras_reference = folder / "experimental" / "4OBE.cif"
complex_reference = folder / "experimental" / "6ES5.cif"

# ESMFold predictions
esm_files = {
    "KRAS": folder / "kras_esmfold" / "KRAS.pdb",
    "CID": folder / "cid_esmfold" / "CID.pdb",
    "NCBD": folder / "ncbd_esmfold" / "NCBD.pdb",
    "Random": folder / "random_aa_esmfold" / "Random_200aa.pdb"
}

# AlphaFold 3 predictions (model 0)
af_files = {
    "KRAS": folder / "kras_alphafold" / "fold_kras_model_0.cif",
    "CID": folder / "cid_alphafold" / "fold_cid_only_model_0.cif",
    "NCBD": folder / "ncbd_alphafold" / "fold_ncbd_only_model_0.cif",
    "Random": folder / "random_aa_200_alphafold" / "fold_random_aa_model_0.cif"
}

# CID-NCBD complex
af_complex = folder / "ncbd_cid_alphafold" / "fold_ncbd_cid_model_0.cif"

pdb_parser = PDBParser(QUIET=True)
cif_parser = MMCIFParser(QUIET=True)

# MEAN CONFIDENCE SCORE CALCULATIONS

# Read predicted structures from above
def read_structure(filename):
    if filename.suffix.lower() == ".pdb":
        return pdb_parser.get_structure("protein", str(filename))
    return cif_parser.get_structure("protein", str(filename))


# Calculate average pLDDT
def mean_plddt(chain, esmfold=False):
    scores = []

    for residue in chain:
        if "CA" in residue:
            scores.append(residue["CA"].bfactor)

    # Convert ESMFold values if stored between 0 and 1
    if esmfold and max(scores) <= 1:
        scores = [score * 100 for score in scores]

    return round(np.mean(scores), 2)


# Compare confidence scores
for protein in esm_files:
    esm_structure = read_structure(esm_files[protein])
    af_structure = read_structure(af_files[protein])

    esm_chain = next(esm_structure.get_chains())
    af_chain = next(af_structure.get_chains())

    print(protein)
    print("ESMFold pLDDT:", mean_plddt(esm_chain, True))
    print("AlphaFold pLDDT:", mean_plddt(af_chain))
    print()

# CID+NCBD Complex

# Get amino acid residues with C-alpha atoms
def get_residues(chain):
    return [residue for residue in chain if "CA" in residue]

# Read the AlphaFold CID-NCBD complex
complex_prediction = read_structure(af_complex)

for chain in complex_prediction[0]:
    residues = get_residues(chain)

    # Identify CID and NCBD by sequence length
    if len(residues) == 45:
        protein = "CID"
    elif len(residues) == 50:
        protein = "NCBD"
    else:
        continue

    print(protein, "in complex")
    print("Mean pLDDT:", mean_plddt(chain))
    print()
