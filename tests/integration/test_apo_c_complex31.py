"""Boundaries for complete discovery, deposited identity and target ensembles."""
from types import SimpleNamespace

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_complex_pilot import DepositedChain, chain_alignment_evidence, injective_assignments
from apo_c_complete_site import EMPTY, HOLD, check_assignment, candidate_order, intersect_required_copies, unobserved_terminal_context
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
