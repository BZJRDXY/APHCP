"""Exercise the deposited cofactor exception and its negative controls."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import gemmi
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
from apo_c_science import retained_site_metal, site_metal_coordination


def fixture(*, holo=False, shift=0.1, competitor=False, changed_donor=False, occupancy=1):
    block = gemmi.cif.Document().add_new_block('cofactor')
    block.init_loop('_chem_comp_atom.', ['comp_id', 'atom_id', 'type_symbol']).add_row(['ZN', 'ZN', 'ZN'])
    operator = gemmi.Assembly.Operator()
    assembly = {}
    x = 0 if holo else shift
    first_label = 1 if holo else 21

    def add(label, number, component, atom_name, element, xyz, kind, label_seq=None, occ=1):
        residue = gemmi.Residue()
        residue.name = component
        residue.seqid = gemmi.SeqId(number, ' ')
        residue.subchain = label
        residue.entity_type = kind
        if label_seq is not None:
            residue.label_seq = label_seq
        atom = gemmi.Atom()
        atom.name, atom.element = atom_name, gemmi.Element(element)
        atom.pos, atom.occ = gemmi.Position(*xyz), occ
        residue.add_atom(atom)
        instance = f'1.{label}'
        assembly.setdefault(instance, (operator, label, []))[2].append(('A', residue))
        contact = dict(instance=instance, author_chain='A', author_seq=str(number), component=component)
        end = dict(label_asym=label, ccd=component, atom=atom_name, label_seq=str(label_seq) if label_seq is not None else None,
                   auth_asym='A', auth_seq=str(number), insertion=None, altloc=None, symmetry='1_555')
        return contact, end

    metal, zinc = add('B', 301, 'ZN', 'ZN', 'Zn', (x, 0, 0), gemmi.EntityType.NonPolymer, occ=occupancy)
    _, donor1 = add('A', 11, 'HIS', 'NE2', 'N', (x, 2, 0), gemmi.EntityType.Polymer, first_label)
    _, donor2 = add('A', 12, 'HIS', 'ND1' if changed_donor else 'NE2', 'N',
                    (x, 0, 2), gemmi.EntityType.Polymer, first_label + 1)
    if holo or competitor:
        member, outside = add('C', 302, 'LIG', 'N1', 'N', (x + 2, 0, 0), gemmi.EntityType.NonPolymer)
    else:
        member, outside = add('C', 433, 'HOH', 'O', 'O', (x + 2, 0, 0), gemmi.EntityType.Water)
    links = [dict(id=f'metalc{i}', kind='metalc', ends=ends) for i, ends in enumerate(
        ([donor1, zinc], [donor2, zinc], [zinc, outside]), start=1)]
    return block, assembly, links, member, metal | {'kind': 'single_atom'}


class RetainedMetalTests(unittest.TestCase):
    def assess(self, *, missing_holo_target_link=False, missing_candidate_donor=False, **candidate_options):
        hb, ha, he, member, _ = fixture(holo=True)
        if missing_holo_target_link:
            he.pop()
        cb, ca, ce, _, contact = fixture(**candidate_options)
        if missing_candidate_donor:
            ce.pop(1)
        pocket = site_metal_coordination(ce, ca, '1.A', ca['1.A'][2])
        mapped_site = [{'holo_label_seq': i, 'candidate_label_seq': 20 + i} for i in (1, 2)]
        observation = {'instance': '1.A', 'mapped_site': mapped_site}
        holo = {'binding_instance': '1.A', 'identity': {'assembly': '1'}}
        projected = [(member, cKDTree([[2.4, 0, 0]]), {1, 2})]
        with patch('apo_c_science.assembly_instances', return_value=ha), \
                patch('apo_c_science.connection_edges', return_value=iter(he)):
            return retained_site_metal(contact, (np.eye(3), np.zeros(3), 0.1), projected,
                                       cb, ce, ca, observation, pocket, (hb, [None], holo))

    def test_matches_mapped_protein_donors_and_allows_observed_water(self):
        matched = self.assess()
        self.assertIsNotNone(matched)
        self.assertEqual(matched['metal_displacement_after_local_fit_A'], 0.1)
        self.assertEqual(matched['distance_to_locally_aligned_target_A'], 2.3)
        self.assertEqual(matched['candidate']['mapped_protein_donors'],
                         [(1, 'HIS', 'NE2', 'N'), (2, 'HIS', 'NE2', 'N')])
        self.assertEqual(matched['candidate']['connections'][-1]['partner_atoms'][0]['component'], 'HOH')

    def test_unproven_or_competing_coordination_stays_unresolved(self):
        for options in ({'missing_holo_target_link': True}, {'missing_candidate_donor': True},
                        {'competitor': True}, {'changed_donor': True}, {'occupancy': 0.5},
                        {'shift': -1.1}, {'shift': 0.45}):
            with self.subTest(options=options):
                self.assertIsNone(self.assess(**options))


if __name__ == '__main__':
    unittest.main()
