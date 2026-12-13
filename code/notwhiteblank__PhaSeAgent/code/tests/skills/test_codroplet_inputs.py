"""Verify sequence/representation integrity before any expensive model execution."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

SCRIPTS = Path(__file__).resolve().parents[2]/'skills/codroplet-predict/scripts'
sys.path.insert(0,str(SCRIPTS))
from generate_representations import validate
from predict_pairs import audit


class CoDropletInputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        for kind,shape in [('single',(2,384)),('pair',(2,2,128)),('structure',(2,384))]:
            np.save(self.root/f'protein_{kind}_repr_test.npy',np.zeros(shape,dtype=np.float32))
        (self.root/'representation.json').write_text(json.dumps({
            'status':'completed','provenance':{'id':'protein','sequence':'AC'},
            'arrays':validate(self.root,'protein',2)}))
        self.row = {'raw_id':'1','id_1':'protein','len_1':'2','dir_1':str(self.root),'seq_1':'AC',
                    'id_2':'protein','len_2':'2','dir_2':str(self.root),'seq_2':'AC'}
        self.csv = self.root/'pairs.csv'

    def tearDown(self):
        self.temp.cleanup()

    def write(self,rows):
        with self.csv.open('w',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(self.row))
            writer.writeheader()
            writer.writerows(rows)

    def test_complete_unique_pair_is_admitted(self):
        self.write([self.row])
        self.assertEqual(len(audit(self.csv)),1)

    def test_modified_finite_arrays_fail_checksum_audit(self):
        np.save(self.root/'protein_single_repr_test.npy',np.ones((2,384),dtype=np.float32))
        self.write([self.row])
        with self.assertRaisesRegex(ValueError,'integrity differs'):
            audit(self.csv)

    def test_missing_and_duplicate_representation_files_are_rejected(self):
        pair = self.root/'protein_pair_repr_test.npy'
        pair.unlink()
        with self.assertRaisesRegex(ValueError,'expected one representation'):
            validate(self.root,'protein',2)
        np.save(pair,np.zeros((2,2,128)))
        np.save(self.root/'protein_pair_repr_duplicate.npy',np.zeros((2,2,128)))
        with self.assertRaisesRegex(ValueError,'found 2'):
            validate(self.root,'protein',2)

    def test_reused_id_cannot_change_sequence_between_rows(self):
        self.write([self.row,{**self.row,'raw_id':'2','seq_1':'GG'}])
        with self.assertRaisesRegex(ValueError,'inconsistent sequence'):
            audit(self.csv)

    def test_declared_length_cannot_hide_truncation(self):
        np.save(self.root/'protein_pair_repr_test.npy',np.zeros((3,3,128)))
        self.write([self.row])
        with self.assertRaisesRegex(ValueError,'invalid shape'):
            audit(self.csv)

    def test_duplicate_raw_ids_are_rejected(self):
        self.write([self.row,self.row])
        with self.assertRaisesRegex(ValueError,'Duplicate raw_id'):
            audit(self.csv)


if __name__ == '__main__':
    unittest.main()
