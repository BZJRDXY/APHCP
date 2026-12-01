"""Regression for pinned-source scheduling and the structural domain prefilter."""
import gzip
import hashlib
import sys
import unittest
from types import ModuleType
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from apo_c_coordinate_screen import entity_outside_site, run_screen
from apo_c_pair import exact_construct_containment, reference_positions
from apo_c_pilot import read_json, write_json
from apo_c_site_fetch import fetch_one, screen_as_ready
from apo_c_site_sources import history_index
from apo_c_site_run import outside_xray_scope


def reference_block():
    # Both chains point at the same accession but use different numbering systems.
    return gemmi.cif.read_string('''data_test
loop_
_struct_ref.id
_struct_ref.db_name
_struct_ref.entity_id
_struct_ref.pdbx_db_accession
_struct_ref.pdbx_db_isoform
1 UNP 1 REF REF-4
2 UNP 2 REF ?
loop_
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_db_accession
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
_struct_ref_seq.db_align_beg
_struct_ref_seq.db_align_end
1 REF A 1 6 50 55
2 REF B 1 6 350 355
loop_
_entity_poly.entity_id
_entity_poly.pdbx_strand_id
_entity_poly.pdbx_seq_one_letter_code_can
1 A ACDEFG
2 B ACDEFG
''').sole_block()


class FrozenSiteTests(unittest.TestCase):
    def test_default_online_history_excludes_holo_runs_outside_the_frozen_view(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            candidate = '1ABC.json'
            apo = root/'apo-history'/'fetch'/candidate
            live = root/'holo-m2-live'/'source_proofs'/candidate
            sealed = root/'holo-m2-sealed'/'source_proofs'/candidate
            for receipt in (apo, live, sealed):
                write_json(receipt,{})
            wanted = {'1ABC':'1.0'}
            cache = history_index(root,wanted,root/'apo-new',allowed_holo=set())
            self.assertEqual(cache['1ABC'],[apo])
            cache = history_index(root,wanted,root/'apo-new',allowed_holo={'holo-m2-sealed'})
            self.assertEqual(cache['1ABC'],[apo,sealed])

    def test_complete_archive_body_is_recovered_before_fetch_receipt(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            attempt = root/'pinned_fetch'/'1ABC-v1.1'/'attempt-001'
            body = gzip.compress(b"data_1ABC\n_entry.id 1ABC\nloop_\n_pdbx_audit_revision_history.data_content_type\n"
                                 b"_pdbx_audit_revision_history.major_revision\n_pdbx_audit_revision_history.minor_revision\n"
                                 b"_pdbx_audit_revision_history.revision_date\n'Structure model' 1 1 2020-01-01\n")
            digest = hashlib.sha256(body).hexdigest()
            write_json(attempt/'started.json', {'pdb':'1ABC'})
            write_json(attempt/'transfer.json', dict(http_started=True, http_status=200,
                      bytes_received=len(body), complete_sha256=digest))
            (attempt/'downloaded.cif.gz').write_bytes(body)
            archive = Mock()
            pin = dict(pdb='1ABC', revision='1.1', source=None, expected_sha256=digest)
            new = fetch_one(root, pin, archive, 1, 1)
            self.assertEqual(Path(new['source'][0]).read_bytes(), body)
            self.assertEqual(fetch_one(root, pin, archive, 1, 1), new)
            self.assertEqual(len(list(attempt.parent.glob('attempt-*/started.json'))), 1)
            archive.request.assert_not_called()

    def test_mixed_verifier_fails_before_creating_site_or_fetch_state(self):
        legacy = ModuleType("verify_apo_c_coordinate_screen")
        with TemporaryDirectory() as tmp, patch.dict(sys.modules, {legacy.__name__: legacy}):
            with self.assertRaisesRegex(RuntimeError, "deliver_pair"):
                run_screen(Path(tmp), workers=1, prefilter=False, online=True)
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_named_isoform_cannot_prove_domain_absence(self):
        block = reference_block()
        self.assertEqual(reference_positions(block, 'REF', 'A'), {})
        proof = entity_outside_site(block, 'REF', {352}, '1', block.get_mmcif_category('_entity_poly.'),
                                    block.get_mmcif_category('_struct_ref.'))
        self.assertIsNone(proof)

    def test_canonical_chain_still_distinguishes_overlap_and_true_wrong_domain(self):
        block = reference_block()
        self.assertEqual(reference_positions(block, 'REF', 'B')[3], 352)
        categories = (block.get_mmcif_category('_entity_poly.'), block.get_mmcif_category('_struct_ref.'))
        self.assertIsNone(entity_outside_site(block, 'REF', {352}, '2', *categories))
        excluded = entity_outside_site(block, 'REF', {52}, '2', *categories)
        self.assertEqual([r['author_chain'] for r in excluded], ['B'])

    def test_integrative_needs_positive_agreeing_metadata_with_no_experimental_method(self):
        method = dict(structure_determination_methodology='integrative', experimental_method='Integrative')
        self.assertTrue(outside_xray_scope(dict(exptl=None, rcsb_entry_info=method)))
        for metadata in ({}, {'rcsb_entry_info': {'experimental_method': 'Integrative'}},
                         {'rcsb_entry_info': method | {'experimental_method': 'Multiple methods'}},
                         {'exptl': [{'method': 'X-RAY DIFFRACTION'}], 'rcsb_entry_info': method},
                         {'exptl': [{'method': 'ELECTRON MICROSCOPY'}, {'method': 'UNKNOWN'}]}):
            with self.subTest(metadata=metadata):
                self.assertFalse(outside_xray_scope(metadata))

    def test_exact_construct_placement_requires_unique_full_site(self):
        self.assertEqual(exact_construct_containment("ACDEFG", "MQACDEFGK", [1, 5]), (1, 3, 6))
        self.assertEqual(exact_construct_containment("MQACDEFGK", "ACDEFG", [3, 7]), (3, 1, 6))
        self.assertIsNone(exact_construct_containment("MQACDEFGK", "ACDEFG", [2, 7]))
        self.assertIsNone(exact_construct_containment("ACDEFG", "ACDEFGACDEFG", [1, 5]))
        self.assertIsNone(exact_construct_containment("ACXEFG", "MACXEFG", [1, 5]))

    def test_defer_exclusive_request_but_keep_shared_pinned_source(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            blocked, eligible = 'holo:1AAA:blocked', 'holo:1AAB:eligible'
            pairs = [(blocked, '1ABC'), (blocked, '1ABD'), (eligible, '1ABD')]
            jobs = [(root, sid, pdb, [pdb+'_1'], dict(pdb=pdb, revision='1.1', source=None),
                     dict(rcsb_accession_info=dict(major_revision=1, minor_revision=1)), True)
                    for sid, pdb in pairs]
            screened = {}

            def inspect(job):
                screened[(job[1], job[2])] = job[4]['origin']
                return job[1], job[2], 'REVIEW'

            def obtain(root, pin, *args, **kwargs):
                self.assertEqual(pin['pdb'], '1ABD')
                return dict(pin, source=['placeholder', 'digest', 12, '1.1'], origin='historical_apo_fetch')

            with patch('apo_c_site_fetch.ProcessPoolExecutor', side_effect=lambda n, **kw: ThreadPoolExecutor(n)), \
                 patch('apo_c_coordinate_screen.screen', side_effect=inspect), \
                 patch('apo_c_site_fetch.fetch_one', side_effect=obtain) as fetch:
                self.assertTrue(screen_as_ready(root, jobs, 2, 4, 2, 90,
                                                deferred_sites={blocked: ['external_covalent_link']}))
            fetch.assert_called_once()
            self.assertEqual(screened, {(blocked, '1ABC'): 'holo_scope_deferred',
                                       (blocked, '1ABD'): 'holo_scope_deferred',
                                       (eligible, '1ABD'): 'historical_apo_fetch'})
            cost = read_json(root/'source_delivery_cost.json')
            self.assertEqual((cost['site_relations'], cost['deferred_exclusive_files']), (3, ['1ABC']))

    def test_corrupt_historical_file_falls_back_to_one_pinned_fetch_for_two_sites(self):
        body = gzip.compress(b"data_1ABC\n_entry.id 1ABC\nloop_\n_pdbx_audit_revision_history.data_content_type\n"
                             b"_pdbx_audit_revision_history.major_revision\n_pdbx_audit_revision_history.minor_revision\n"
                             b"_pdbx_audit_revision_history.revision_date\n'Structure model' 1 1 2020-01-01\n")
        digest = hashlib.sha256(body).hexdigest()
        with TemporaryDirectory() as directory:
            base = Path(directory)
            old = base / 'apo-old'
            old.mkdir()
            bad = old / 'cached.cif.gz'
            bad.write_bytes(b'?' * len(body))
            receipt = old / 'fetch' / '1ABC.v1-1.json'
            write_json(receipt, dict(status='FETCHED', revision='1.1', path=str(bad), bytes=len(body), sha256=digest))
            root = base / 'apo-new'
            root.mkdir()
            pin = dict(pdb='1ABC', revision='1.1', source=None, expected_sha256=digest)
            metadata = dict(rcsb_id='1ABC', rcsb_accession_info=dict(major_revision=1, minor_revision=1),
                            exptl=[{'method': 'X-RAY DIFFRACTION'}])
            jobs = [(root, sid, '1ABC', ['1ABC_1'], pin, metadata, True)
                    for sid in ('holo:1AAA:first', 'holo:1AAA:second')]
            archive = Mock()

            def request(url, method, path, seconds, trace, **kwargs):
                self.assertTrue(url.endswith('pdb_00001abc_xyz_v1-1.cif.gz'))
                path.write_bytes(body)
                trace.update(http_status=200, http_started=True, body_bytes=len(body))
                return {'content-length': str(len(body))}

            def inspect(job):
                self.assertEqual(job[4]['source'][1:], [digest, len(body), '1.1'])
                return job[1], job[2], 'REVIEW'

            archive.request.side_effect = request
            with patch('apo_c_site_fetch.Archive', return_value=archive), \
                 patch('apo_c_site_fetch.ProcessPoolExecutor', side_effect=lambda n, **kw: ThreadPoolExecutor(n)), \
                 patch('apo_c_coordinate_screen.screen', side_effect=inspect) as screen:
                screen_as_ready(root, jobs, 2, 1, 1, 4, base)
                self.assertEqual(screen.call_count, 2)
                self.assertTrue((root/'pinned_fetch'/'1ABC-v1.1'/'rejected_cache.json').is_file())
                screen_as_ready(root, jobs, 2, 1, 1, 4, base)
            archive.request.assert_called_once()
            costs = read_json(root/'source_delivery_cost.json')
            self.assertEqual((costs['cumulative_gets'], costs['cumulative_body_bytes'], costs['sources_still_missing']),
                             (1, len(body), []))
            self.assertEqual(len(list((root/'pinned_fetch').glob('*/attempt-*/started.json'))), 1)


if __name__ == '__main__':
    unittest.main()
