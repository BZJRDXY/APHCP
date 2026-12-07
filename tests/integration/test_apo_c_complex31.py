"""Boundaries for complete discovery, deposited identity and target ensembles."""
from types import SimpleNamespace

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_closed_site import core_placements, projection_contacts
from apo_c_complex_pilot import DepositedChain, MULTI_ACCESSION_EXACT, chain_alignment_evidence, injective_assignments
from apo_c_complete_site import EMPTY, HOLD, check_assignment, candidate_order, intersect_required_copies, unobserved_terminal_context
from apo_c_complete_site import conformer_component_clearance
from apo_c_component_routes import preparation_allows_conformer_readback
from apo_c_target_scope import alternate_target_states, carboxyl_atom_evidence


def test_no_namespace_fallback_requires_full_construct_and_same_source():
    seq=tuple("ACDEFGHIKLMNPQRSTVWY"*3)
    left=DepositedChain(None,seq,seq,{}, "1","AX","9606",())
    right=DepositedChain("P28329",seq,seq,{}, "2","B","9606",("P28329",))
    mapping,why=chain_alignment_evidence(left,right,{1,30,60})
    assert len(mapping)==len(seq) and mapping[30]==30 and why=="EXACT_DEPOSITED_MONOMERS_AND_TAXON"
    assert chain_alignment_evidence(left,right._replace(taxon="10090"),{30})[0] is None
    assert chain_alignment_evidence(left,right._replace(monomers=seq[:-1]+("X",)),{30})[0] is None
    assert chain_alignment_evidence(left,right._replace(taxon=None),{30})[0] is None
    assert not list(injective_assignments({"necessary A":["one copy"],"necessary B":["one copy"]}))


def test_joint_search_ranking_requires_every_necessary_side():
    sources={"A":{"B222":["B222_2"],"A111":["A111_1"],"C333":["C333_1"]},
             "B":{"B222":["B222_4"],"A111":["A111_4"]}}
    entries=intersect_required_copies(sources)
    assert entries=={"A111":["A111_1","A111_4"],"B222":["B222_2","B222_4"]}
    assert candidate_order(sources,entries)==["B222","A111"]


def test_sparse_homomer_preserves_primary_rank_when_supplementing(monkeypatch, tmp_path):
    import apo_c_complete_site as complete

    seq = tuple("ACDEFGHIKLMNPQRSTVWY" * 3)
    first = DepositedChain("P11111", seq, seq, {2: 12}, "1", "A", "9606", ("P11111",))
    case = {"identity": {"pdb_id": "1ABC", "binding_instances": [("1.A", "A", "1"), ("2.A", "A", "2")]}}
    view = [None, {"1.A": first, "2.A": first}, None, None, None, {("1.A", 2), ("2.A", 2)}]
    monkeypatch.setattr(complete, "holo_case", lambda *args, **kwargs: (case, None, None, view))
    monkeypatch.setattr(complete, "aligned_register_enabled", lambda _: True)
    monkeypatch.setattr(complete, "uniprot_mappings", lambda *args: ({}, None))
    monkeypatch.setattr(complete, "rcsb", lambda *_: {"hits": [{"identifier": "3ABC_1"}]})
    calls = []

    def exact(root, candidate_sequence):
        calls.append(candidate_sequence)
        return {"hits": [{"identifier": "2ABC_1"}, {"identifier": "3ABC_1"}]}

    monkeypatch.setattr(complete, "exact_deposited_sequence_query", exact)
    (tmp_path / "run.json").write_text("{}")
    route = complete.discover_complete(tmp_path, "holo:1ABC:subject")
    assert route["sparse_homomer_sequence_proposal"] is True
    assert calls == ["".join(seq)]
    assert route["candidate_order"] == ["3ABC", "2ABC"]
    (tmp_path / "run.json").write_text('{"complete_defer_sparse_homomer": true}')
    calls.clear()
    deferred = complete.discover_complete(tmp_path, "holo:1ABC:subject")
    assert deferred["candidate_order"] == ["3ABC"]
    assert deferred["sparse_homomer_supplement_deferred"]
    assert calls == []


def test_multi_accession_requires_exact_register_and_one_site_namespace():
    seq=tuple("ACDEFGHIKLMNPQRSTVWY"*3)
    registers={"P11111":{i:i+10 for i in range(1,46)}, "P22222":{i:i+40 for i in range(46,61)}}
    left=DepositedChain(None,seq,seq,{},"1","A",None,tuple(registers),registers)
    right=left._replace(entity="2",author="B")
    mapping,basis=chain_alignment_evidence(left,right,{4,23,45},allow_aligned_register=True)
    assert mapping[45]==45 and basis==MULTI_ACCESSION_EXACT
    assert chain_alignment_evidence(left,right,{45,46},allow_aligned_register=True)[0] is None
    shifted=right._replace(reference_by_accession=registers | {"P22222":{46:101}})
    assert chain_alignment_evidence(left,shifted,{4,23},allow_aligned_register=True)[0] is None


def test_closed_geometry_needs_stable_disjoint_placements_and_distinct_contacts():
    anchors = [(i, (i%4, i%3, i%2), (i%4, i%3, i%2)) for i in range(12)]
    target=np.array([[0.,0.,0.],[4.,0.,0.]])
    points, _, _, _=core_placements(anchors,target)
    assert len(projection_contacts(points,np.array([[0.,0.,1.],[4.,0.,1.]])))==2
    assert not projection_contacts(points,np.array([[0.,0.,1.]]))
    shifted=[(i,a,tuple(np.array(b)+([4,0,0] if i%2==0 else [0,0,0]))) for i,a,b in anchors]
    assert core_placements(shifted,target) is None


def member(atoms, key="L", comp="A"):
    shared=dict(instance=key,author_chain=key,author_seq="1",component=comp)
    return shared|dict(complete_component_scope=sorted({name for name,_,_ in atoms}),
                       observed_heavy_atoms=[dict(name=name,altloc=alt,xyz=xyz,element="C")
                                             for name,alt,xyz in atoms])


def test_target_altloc_width_and_bond_concordance():
    a=member([("C","A",(0,0,0)),("C","B",(9,0,0)),("O","",(1,0,0))])
    b=member([("N","X",(1.4,0,0)),("N","Y",(10.4,0,0))],"M","B")
    bond=dict(members=[("L","L","1","A"),("M","M","1","B")],atoms=["C","N"])
    states,error=alternate_target_states([a,b],[bond])
    assert error is None and [s["member_altlocs"] for s in states]==[["A","X"],["B","Y"]]
    assert [v["indices"] for v in states]==[[0,2,3],[1,2,4]]
    displaced=member([("N","X",(1.4,0,0)),("N","Y",(40,0,0))],"M","B")
    assert alternate_target_states([a,displaced],[bond])[1]=="TARGET_CONFORMER_CONNECTIONS_OR_COVERAGE_UNRESOLVED"


def test_one_target_state_in_conflict_blocks_complete_use(monkeypatch):
    import apo_c_complete_site as complete
    points=np.array([[0.,0.,0.],[10.,0.,0.]])
    anchors=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[1.,1.,0.]])
    monkeypatch.setattr(complete,"footprint_anchors",lambda *args:(anchors,anchors))
    monkeypatch.setattr(complete,"placements",lambda points,*args:(points,[points]))
    monkeypatch.setattr(complete,"crystal_environment",lambda *args:"NOT_APPLICABLE_NONCRYSTALLOGRAPHIC")
    competitor=gemmi.Residue()
    competitor.name="ACT"
    competitor.seqid=gemmi.SeqId("42")
    atom=gemmi.Atom()
    atom.name="O1"
    atom.element=gemmi.Element("O")
    atom.pos=gemmi.Position(10.0,0.0,0.0)
    atom.occ=1
    competitor.add_atom(atom)
    op=SimpleNamespace(transform=gemmi.Transform())
    copies={"Y":(op,"Y",[]),"Z":(op,"Z",[("Z",competitor)])}
    members=[member([("C","A",points[0]),("C","B",points[1])])]
    states,_=alternate_target_states(members,[])
    measured={"assignment":[("X","Y")],"site_residues":[{"holo_instance":"X"}],
              "global_ca_rmsd_A":0,"local_pocket_ca_rmsd_A":0}
    view=({},None,members,points,[],{},[],{"complete":True,"target_conformers":states})
    result=check_assignment(view,[SimpleNamespace(num=1)],copies,"1",measured)
    assert result["status"]=="TARGET_CONFORMER_COMPETITION_OR_CLEARANCE_DIFFERS"
    assert [v["status"] for v in result["target_state_clearance"]]==[EMPTY,HOLD]

    footprint = {("X", i) for i in range(1, 5)}
    measured.update(global_ca_rmsd_A=8,
                    site_residues=[{"holo_instance": h, "holo_label_seq": i} for h, i in sorted(footprint)],
                    joint_chain_register=[{"holo_copy": "X", "candidate_copy": "Y", "construct_scope": "EXACT"}])
    view = (*view[:5], footprint, *view[6:])
    result = check_assignment(view, [SimpleNamespace(num=1)], copies, "1", measured, allow_exact_local_fit=True)
    assert result["exact_construct_local_fit"]["whole_receptor_rmsd_A"] == 8
    assert [v["status"] for v in result["target_state_clearance"]] == [EMPTY, HOLD]

    measured["joint_chain_register"][0]["construct_scope"] = "VARIANT"
    blocked = check_assignment(view, [SimpleNamespace(num=1)], copies, "1", measured, allow_exact_local_fit=True)
    assert blocked["blocking_evidence"] == ["GLOBAL_RECEPTOR_FIT_ABOVE_LIMIT"]


def test_conformer_components_must_clear_every_projection(monkeypatch):
    import apo_c_complete_site as complete
    operator = object()
    residue = SimpleNamespace(seqid="4", name="METAL", entity_type=gemmi.EntityType.NonPolymer)
    copies = {"1.L": (operator, "L", [("A", residue)])}
    contact = {"instance": "1.L", "author_chain": "A", "author_seq": "4", "component": "METAL",
               "contains_observed_metal": True}
    monkeypatch.setattr(complete, "ccd_heavy_atoms", lambda *_: ["ZN"])
    monkeypatch.setattr(complete, "positive_heavy", lambda *_: [
        {"name": "ZN", "element": "Zn", "xyz": [0., 0., 0.], "altloc": "", "occupancy": 0.5}])
    assert conformer_component_clearance(None, copies, [contact], [[[7., 0., 0.]], [[8., 0., 0.]]])[0][
        "minimum_distance_to_target_A"] == 7.
    assert conformer_component_clearance(None, copies, [contact], [[[7., 0., 0.]], [[5., 0., 0.]]]) is None


def test_generic_prep_addition_does_not_override_reported_target_conflict():
    detail = {"field": "_exptl_crystal_grow.pdbx_details", "reason": "added component requires context"}
    key = "preparation_conflicts_or_unresolved_additions"
    assert preparation_allows_conformer_readback({"status": "CONFLICT", key: [detail]})
    assert not preparation_allows_conformer_readback({"status": "CONFLICT", key: [detail, {"field": "_struct.title"}]})
    assert not preparation_allows_conformer_readback({"status": "CONFLICT", key: [{"field": detail["field"]}]})


def test_oxt_annotation_requires_deposited_carboxyl_chemistry():
    bonds=[dict(comp_id="ALA",atom_id_1="C",atom_id_2=n,value_order=o)
           for n,o in (("O","DOUB"),("OXT","SING"),("CA","SING"))]
    assert carboxyl_atom_evidence("ALA",bonds,{"CA","C","O"})
    assert not carboxyl_atom_evidence("ALA",bonds,{"CA","C"})
    assert not carboxyl_atom_evidence("ALA",bonds[:1],{"CA","C","O"})

def test_missing_terminal_can_only_be_used_beyond_site_and_interface_envelope():
    residue=gemmi.Residue()
    residue.name="ALA"
    atom=gemmi.Atom()
    atom.name="CA"
    atom.element=gemmi.Element("C")
    atom.pos=gemmi.Position(0.,0.,0.)
    atom.occ=1
    residue.add_atom(atom)
    index={2:("A",residue)}
    op=SimpleNamespace(transform=gemmi.Transform())
    pocket=cKDTree([[45.,0.,0.]])
    assert unobserved_terminal_context(1,index,op,[2],[1],("MET","ALA","ILE"),pocket,None)["status"]==(
        "TERMINAL_ENVELOPE_SEPARATE_FROM_SITE_AND_ASSEMBLY_PARTNERS")
    partner=cKDTree([[6.,0.,0.]])
    assert unobserved_terminal_context(1,index,op,[2],[1],("MET","ALA","ILE"),pocket,partner)["status"]==(
        "TERMINAL_ENVELOPE_REACHES_SITE_OR_ASSEMBLY_PARTNER")
    assert unobserved_terminal_context(2,index,op,[1],[2],("MET","ALA","ILE"),pocket,None) is None
