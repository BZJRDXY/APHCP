import gemmi
import pytest

from apo_c_triplet_regression import connections_for_target, external_covalent_edges
from holo_source_mapping import connection_edges


@pytest.mark.parametrize('kind,recognized,bond', [
    ('covale', True, True), ('covale_base', True, True), ('covale_sugar', True, True),
    ('covale_phosphate', True, True), ('disulf', True, True), ('modres', True, True),
    ('METALC', True, False), ('hydrog', False, False), ('saltbr', False, False),
])
def test_deposited_target_attachment(kind, recognized, bond):
    fields = ['id', 'conn_type_id'] + [f'ptnr{i}_{key}' for i in (1, 2) for key in (
        'label_asym_id','auth_asym_id','auth_seq_id','label_comp_id','label_atom_id')]
    block = gemmi.cif.read_string('data_x\nloop_\n' + '\n'.join('_struct_conn.' + f for f in fields)
        + f'\nx {kind} B S 101 LIG C1 A R 12 CYS SG\n').sole_block()
    target, receptor = ['1.B','B','1','2','S','101','LIG'], ['1.A','A','1','1','R','12','CYS']
    edges = connections_for_target(block, {'target_residue_instances': [target]})
    assert bool(edges) == recognized
    assert bool(external_covalent_edges(edges)) == bond
    assert not external_covalent_edges(connections_for_target(block, {'target_residue_instances': [target,receptor]}))
    if kind.startswith('covale_') or kind == 'modres':
        assert not list(connection_edges(block))
