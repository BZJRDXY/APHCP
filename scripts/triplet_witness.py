"""Same-axis, same-atom support for a novel Holo-to-Apo witness.
No global decision may establish or erase a local witness.
"""
from triplet_motion_math import RING
from triplet_sources import require


def witness_keys(guard):
    keys=set()
    for i,item in guard["side_evidence"].items():
        for name in item.get("first_torsion_witness",[]):
            atom,=[a for a in item["atoms"] if a["name"]==name]
            effect=atom["target_effect"]
            require(effect and not effect.get("boundary") and effect.get("direction") in ("toward","away"),
                    "Non-strict atom")
            keys.add((int(i),name,effect["direction"]))
    return keys


def comparable_atom(position,name):
    if position is None:
        return "not_visible"
    if position.name in ("PHE","TYR") and name in RING:
        return "symmetric"
    if name in {"ASP":{"OD1","OD2"},"GLU":{"OE1","OE2"},"ARG":{"NH1","NH2"},
                "VAL":{"CG1","CG2"},"LEU":{"CD1","CD2"}}.get(position.name,set()):
        return "symmetric"
    atoms=[a for a in position.raw if a.name==name]
    if not atoms:
        return "not_visible"
    if len(atoms)!=1 or atoms[0].alt or atoms[0].occupancy<.5:
        return "conditional"
    return "observed"


def adjudicate(key,prior_guard,edge_guard,old_atom,new_atom,frame,reversed_edge=False):
    """All directions are relative to increasing distance from the same target.
    An edge from previous Apo to added Apo is compared to Holo to added Apo.
    Reversing this edge never reverses the prior Holo-to-Apo key.
    """
    i,name,direction=key
    require(type(i) is int and direction in ("toward","away"),"Invalid witness key")
    prior=prior_guard["side_evidence"].get(str(i),{})
    edge=edge_guard["side_evidence"].get(str(i),{})
    prior_status=prior.get("status","no_witness")
    if old_atom!="observed":
        previous=old_atom
    elif (i,name,direction) in witness_keys(prior_guard):
        previous="already_observed"
    elif prior.get("boundary") or prior_status not in {
            "target_facing_change","local_rotation","no_witness","ambiguous_angle_or_symmetry"}:
        previous="uncertain"
    elif prior_status=="ambiguous_angle_or_symmetry":
        previous="ambiguous"
    elif not frame:
        previous="frame_unknown"
    else:
        previous="measured_without_same_key"
    direct={d for j,a,d in witness_keys(edge_guard) if j==i and name==a}
    if reversed_edge:
        direct={"toward" if d=="away" else "away" for d in direct}
    if "symmetric" in (old_atom,new_atom):
        status="symmetric"
    elif old_atom!="observed" or new_atom!="observed":
        status="not_comparable"
    elif not frame:
        status="frame_unknown"
    elif not direct:
        status="different_atom" if edge.get("first_torsion_witness") else "no_same_position_witness"
    else:
        status="same_direction" if direction in direct else "reverse_direction"
    return dict(key=list(key),previous=previous,atom_states=[old_atom,new_atom],direct=status,
                supported=status=="same_direction" and previous=="measured_without_same_key",
                any_direct=bool(edge_guard["first_torsion_positions"]),
                same_position=i in edge_guard["first_torsion_positions"],
                same_atom=bool(direct),direct_uncertainty=edge_guard["uncertain"])
