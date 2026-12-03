"""Regression for alias reconciliation where operator number and polymer entity differ."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from apo_c_pilot import write_json
from apo_c_coordinate_screen import prepare, screen_locked
from apo_c_science import bind_reviewed_holo_role


class AliasIdentityTest(unittest.TestCase):
    def test_reviewed_role_does_not_transfer_to_another_instance_of_the_same_ccd(self):
        sid = 'holo:1ABC:one'
        identity = dict(pdb_id='1ABC', revision='1.0', source_sha256='a' * 64, assembly='1',
                        model_scope=[1], binding_instances=[['1.A', 'A', '1']],
                        target_residue_instances=[['1.B', 'B', '1', '2', 'A', '501', 'ATP']])
        holo = dict(system_id=sid, identity=identity, role='REVIEW', external_covalent_connections=[],
                    target_members=[{'component': 'ATP'}])
        reviewed = dict(system_id=sid, identity=identity, target_ccd='ATP', assertion='OBSERVED_BOUND_TARGET',
                        review_source_sha256='b' * 64, basis='Independently reviewed target instance')
        self.assertEqual(bind_reviewed_holo_role(holo, reviewed)['status'], 'REVIEWED_FIXED_INSTANCE')
        wrong = dict(identity, target_residue_instances=[['1.C', 'C', '1', '2', 'A', '502', 'ATP']])
        self.assertEqual(bind_reviewed_holo_role(holo, dict(reviewed, identity=wrong))['status'], 'IDENTITY_MISMATCH')

    def test_mapping_io_failure_survives_as_retryable_technical_receipt(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            site = root / 'by_site' / 'holo_1ABC_one'
            (site / 'screen').mkdir(parents=True)
            write_json(root / 'run.json', {})
            job = (root, 'holo:1ABC:one', '2ABC', ['2ABC_1'],
                   {'source': ['original', 'digest', 1, '1.0'], 'revision': '1.0',
                    'origin': 'cache', 'receipt': 'proof'}, {}, False)
            with patch('apo_c_coordinate_screen.prepare', return_value=({}, {}, {})), \
                 patch('apo_c_coordinate_screen.auto.inspect_candidate',
                       return_value={'candidate_sifts_error': 'connection interrupted'}) as fetch:
                for _ in range(2):
                    self.assertEqual(screen_locked(job)[-1], 'TECHNICAL')
                self.assertEqual(fetch.call_count, 2)
            from apo_c_pilot import read_json
            receipt = read_json(site / 'screen' / '2ABC' / 'screen.json')
            self.assertEqual(receipt['reasons'], ['CANDIDATE_MAPPING_FETCH_FAILED'])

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
