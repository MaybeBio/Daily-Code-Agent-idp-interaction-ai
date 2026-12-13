"""Minimal offline probe for the bio-chem official environment pool."""

import shutil
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from openbabel import openbabel
from vina import Vina
import meeko  # noqa: F401
import biotite  # noqa: F401
import gemmi  # noqa: F401
import MDAnalysis  # noqa: F401
import cobra
import primer3
import pydna  # noqa: F401
import pubchempy  # noqa: F401
import chembl_webresource_client  # noqa: F401

mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
assert 46 < Descriptors.MolWt(mol) < 47
assert openbabel.OBMol() is not None
assert Vina(cpu=1, verbosity=0) is not None

model = cobra.Model("probe-toy")
sub = cobra.Metabolite("sub", compartment="c")
rxn1 = cobra.Reaction("uptake")
rxn1.bounds = (0, 10)
rxn1.add_metabolites({sub: 1})
rxn2 = cobra.Reaction("biomass")
rxn2.bounds = (0, 1000)
rxn2.add_metabolites({sub: -1})
model.add_reactions([rxn1, rxn2])
model.objective = "biomass"
sol = model.optimize()
assert abs(sol.objective_value - 10.0) < 1e-6

assert 20 < primer3.calc_tm("ACGTTGCAACGTTGCAACGT") < 100
assert shutil.which("fpocket") is not None
print("bio-chem probe OK")
