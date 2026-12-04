
import numpy as np

from apo_c_complex_pilot import ALIGNED_REGISTER, DepositedChain, chain_alignment_evidence


def test_deposited_register_fallback_uses_bound_identity_and_exact_site_chemistry():
    native = tuple("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()) * 6
    mutation = native[:-1] + ("TY2",)
    letters = tuple("ARNDCQEGHILKMFPSTWYV") * 6
    left = DepositedChain("P00001", letters, native, {}, "1", "A", "9606", ("P00001",))
    right = DepositedChain("P00001", letters[:-1]+("X",),mutation,{}, "2", "D", "9606", ("P00001",))
    assert chain_alignment_evidence(left,right,{5,6})[0] is None
    mapping,basis=chain_alignment_evidence(left,right,{5,6},allow_aligned_register=True)
    assert basis == ALIGNED_REGISTER and mapping == {i:i for i in range(1,len(native)+1)}
    assert chain_alignment_evidence(left,right,{len(native)},allow_aligned_register=True)[0] is None
    assert chain_alignment_evidence(left,right._replace(taxon="10090"),{5},allow_aligned_register=True)[0] is None
    assert chain_alignment_evidence(left._replace(reference={5:5}),right._replace(reference={5:6}),{5},
                                    allow_aligned_register=True)[0] is None


def test_terminal_contact_can_only_yield_an_explicitly_unresolved_interface(monkeypatch):
    from apo_c_complete_site import terminal_interface_footprint
    from scipy.spatial import cKDTree

    monkeypatch.setattr("apo_c_complete_site.terminal_anchor_xyz", lambda *_:np.zeros(3))
    envelope={"anchor_position":1,"contour_bound_A":10,"observed_site_distance_A":30}
    partner={"1.B":[("7",[2,0,0])]}
    limited=terminal_interface_footprint({},None,envelope,"1.A",partner,cKDTree([[30,0,0]]))
    assert limited["contacted_partner_copies"][0]["entities"] == ["7"]
    assert limited["interface_effect"] == "UNRESOLVED"
    assert terminal_interface_footprint({},None,envelope,"1.A",partner,cKDTree([[15,0,0]])) is None
    assert terminal_interface_footprint({},None,envelope,"1.A",{"1.B":[("7",[14,0,0])]},
                                        cKDTree([[18,0,0]])) is None

