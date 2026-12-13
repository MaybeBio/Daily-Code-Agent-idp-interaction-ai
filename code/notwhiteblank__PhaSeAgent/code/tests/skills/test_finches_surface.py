"""Behavioral checks for FINCHES mode qualification and structure mappings."""
from pathlib import Path
import copy
import importlib.util
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'skills/idr-pair-interactions/scripts'))
from finches_surface import prepare_structure, validate


def plan():
    return {'version':1,'seed':1,'window':3,'n_null':0,'pairs':[{
        'id':'IDR__folded','idr':{'full_sequence':'AKDEERK','start':1,'end':7,'region_source':'annotation'},
        'folded':{'full_sequence':'AKDEERK','pdb':'not_needed_for_schema.pdb','chain':'A','source':'known structure'}}]}


class SurfaceInputs(unittest.TestCase):
    def test_folded_partner_does_not_require_a_second_idr(self):
        self.assertIs(validate(plan())['pairs'][0]['folded'].get('region_source'),None)

    def test_window_applies_to_idr_and_invalid_mapping_metadata_fails(self):
        for change in [{'window':8},{'window':9},{'n_null':True}]:
            p=plan();p.update(change)
            with self.assertRaises(ValueError):validate(p)
        p=plan();p['pairs'][0]['idr']['sequence']='WRONG'
        with self.assertRaises(ValueError):validate(p)

    @unittest.skipUnless(importlib.util.find_spec('mdtraj'),'requires the prepared FINCHES environment')
    def test_structure_mapping_preserves_gaps_and_rejects_wrong_residues(self):
        import mdtraj as md
        import numpy as np
        top=md.Topology();chain=top.add_chain('A')
        for n,name in [(10,'ALA'),(12,'GLU')]:
            residue=top.add_residue(name,chain,resSeq=n)
            for atom in ['N','CA','C','O']:
                top.add_atom(atom,md.element.oxygen if atom=='O' else md.element.nitrogen if atom=='N' else md.element.carbon,residue)
        coordinates=np.arange(top.n_atoms*3,dtype=float).reshape(1,top.n_atoms,3)/10
        with tempfile.TemporaryDirectory() as folder:
            folder=Path(folder);pdb=folder/'input.pdb';md.Trajectory(coordinates,top).save_pdb(str(pdb))
            spec={'full_sequence':'ACDE','pdb':str(pdb),'source':'mapping test','chains':[{'chain':'A','positions':[1,4]}]}
            _,result=prepare_structure(spec,folder/'prepared',folder)
            self.assertEqual(result['canonical_positions'],[1,4])
            self.assertEqual(result['source_residue_numbers'],[10,12])
            self.assertEqual(result['sequence'],'AE')
            bad=copy.deepcopy(spec);bad['chains'][0]['positions']=[1,3]
            with self.assertRaises(ValueError):prepare_structure(bad,folder/'bad',folder)
            bad=copy.deepcopy(spec);bad['chains'][0]['chain']='Z'
            with self.assertRaises(ValueError):prepare_structure(bad,folder/'absent',folder)


if __name__=='__main__':unittest.main()
