"""Regression for alias reconciliation where operator number and polymer entity differ."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from apo_c_pilot import write_json
from apo_c_coordinate_screen import prepare


class AliasIdentityTest(unittest.TestCase):
    def prepare_alias(self, mapping_entity):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            sid = 'holo:1ABC:two'
            identity = {'binding_instances': [['1.B', 'B', '1']]}
            write_json(root/'run.json', {'catalog': 'sealed-catalog'})
            write_json(root/'sample.json', [{'case': {'id': sid, 'pdb': '1ABC', 'identity': identity}, 'accession': 'PRIMARY'}])
            write_json(root/'queries'/'1ABC'/'used.json', {'accession': 'PRIMARY', 'mapping': {'mappings': [
                {'struct_asym_id': 'B', 'entity_id': mapping_entity,
                 'start': {'residue_number': 55}, 'end': {'residue_number': 65}}]}})
            write_json(root/'identity'/'PRIMARY.json', {'primary': 'PRIMARY', 'secondary': ['OLD'], 'receipt': 'record'})
            block = gemmi.cif.read_string('data_test\nloop_\n_struct_asym.id\n_struct_asym.entity_id\nA 1\nB 2\n').sole_block()
            prepared = (block, None, None, {58: {}, 62: {}}, ['OLD'])
            with patch('apo_c_coordinate_screen.auto.read_holo_role', return_value={}), \
                 patch('apo_c_coordinate_screen.auto.prepare_holo', return_value=({}, prepared)):
                return prepare(root, sid)

    def test_entity_two_on_operator_one(self):
        _, holo, prepared = self.prepare_alias(2)
        self.assertEqual(prepared[4], ['PRIMARY'])
        self.assertEqual(holo['identity_reconciliation']['entity_id'], '2')

    def test_operator_match_cannot_substitute_for_entity(self):
        with self.assertRaisesRegex(ValueError, 'entity 2'):
            self.prepare_alias(1)
