from apo_c_discovery_routes import site_mapping_segments
from apo_c_site_guard import close_surface_intrusion, physical_intrusion


def test_segmented_site_register_must_cover_and_preserve_order():
    def segment(first, last, start, end, entity="2"):
        return {"struct_asym_id": "A", "chain_id": "C", "entity_id": entity,
                "start": {"residue_number": first}, "end": {"residue_number": last},
                "unp_start": start, "unp_end": end}

    left, right = segment(1, 3, 11, 13), segment(7, 9, 17, 19)
    assert site_mapping_segments([left, right], "A", "2", "C", {2, 8}) == {2: 12, 8: 18}
    assert site_mapping_segments([left, right], "A", "2", "C", {2, 6}) is None
    assert site_mapping_segments([left, right], "A", "3", "C", {2, 8}) is None
    assert site_mapping_segments([left, right, segment(7, 9, 27, 29)], "A", "2", "C", {2, 8}) is None


def test_independent_competition_needs_distinct_and_persistent_witnesses():
    def edge(atom, probe, distance, alt=chr(0)):
        return dict(atom_id=(0, 2, atom), probe=probe, altloc=alt, occupancy=1., distance_A=distance,
                    penetration_A=3.3-distance)

    def group(*edges):
        return [dict(author_chain="B", label_asym="B", symmetry_image=1, lattice_shift=[0, 0, 0],
                     residue=None, intrusion_edges=edges)]

    primary = group(edge(1, 1, 1.1), edge(2, 2, 2.2))
    second = group(edge(1, 1, 1.2), edge(2, 2, 2.3))
    assert len(physical_intrusion([primary, second])) == 1
    assert not physical_intrusion([primary, group(edge(1, 1, 1.2), edge(1, 2, 1.4))])
    assert not physical_intrusion([primary, group(edge(1, 1, 1.2), edge(2, 2, 1.4, "B"))])
    assert not physical_intrusion([primary, group(edge(1, 1, 2.15), edge(2, 2, 2.1))])

def test_isolated_surface_contact_and_strong_intrusion_are_distinct():
    def observed(distance, overlap):
        return [{"intrusion_edges": [{"distance_A": distance, "penetration_A": overlap}]}]
    assert not close_surface_intrusion(observed(2.31, 1.02))
    assert not close_surface_intrusion(observed(2.1, .31))
    assert close_surface_intrusion(observed(2.1, 1.02))
