"""Whole-target chemistry and observation from a frozen first-model assembly."""
from collections import defaultdict
from itertools import pairwise, product
from math import prod
from math import dist

import gemmi

from apo_c_triplet_regression import COVALENT_CONNECTIONS, ccd_heavy_atoms, connections_for_target, target_members


def table(block, category):
    values = block.get_mmcif_category(category)
    return [dict(zip(values, row)) for row in zip(*values.values())]


def member_key(member):
    return (member["instance"], member["author_chain"], member["author_seq"], member["component"])


def normalize(value):
    return "" if value in (None, False, ".", "?") else str(value)


def alternate_target_states(members, edges, maximum=16):
    """Keep the observed atom alternatives separate and enforce the deposited bonds."""
    choices=[]
    offset=0
    for m in members:
        atoms=m["observed_heavy_atoms"]
        alts=sorted({a["altloc"] for a in atoms if a["altloc"]}) or [""]
        by_state={}
        for state in alts:
            selected=[(i+offset,a) for i,a in enumerate(atoms) if a["altloc"] in ("",state)]
            if (len({a["name"] for _,a in selected})!=len(selected) or
                    not set(m["complete_component_scope"])<={a["name"] for _,a in selected}):
                return [],"TARGET_CONFORMER_INCOMPLETE_ATOMS"
            by_state[state]=selected
        choices.append(by_state)
        offset+=len(atoms)
    if prod(map(len,choices))>maximum:
        return [],"TARGET_CONFORMER_BUDGET"
    offsets={member_key(m):i for i,m in enumerate(members)}
    compatible=[]
    for state in product(*choices):
        selected=[choices[i][label] for i,label in enumerate(state)]
        def bonded(edge):
            left,right=(offsets[tuple(k)] for k in edge["members"])
            partner=[]
            for k,atom in zip((left,right),edge["atoms"],strict=True):
                point=next((a["xyz"] for _,a in selected[k] if a["name"]==atom),None)
                if point is None:
                    return False
                partner.append(point)
            return 1.0<=dist(*partner)<=2.2
        if all(bonded(edge) for edge in edges):
            compatible.append({"member_altlocs":list(state),"indices":[i for row in selected for i,_ in row]})
    if not compatible or any(set(options)!={row["member_altlocs"][i] for row in compatible}
                             for i,options in enumerate(choices)):
        return [],"TARGET_CONFORMER_CONNECTIONS_OR_COVERAGE_UNRESOLVED"
    return compatible,None


def carboxyl_atom_evidence(component, bonds, observed):
    orders={frozenset((r["atom_id_1"],r["atom_id_2"])):str(r.get("value_order","")).upper()
            for r in bonds if r["comp_id"]==component}
    return (orders.get(frozenset(("C","O")))=="DOUB" and
            orders.get(frozenset(("C","OXT")))=="SING" and
            orders.get(frozenset(("C","CA")))=="SING" and {"CA","C","O"}<=observed)



def fixed_target_scope(block, instances, identity):
    """Validate the entire registered target, including non-polymeric branch numbering."""
    members, points = target_members(block, instances, identity)
    by_key = {member_key(m): m for m in members}
    rows = identity["target_residue_instances"]
    row_by_key = {(str(r[0]), str(r[4]), str(r[5]), str(r[6])): r for r in rows}
    context = {"issues": [], "edges": [], "deposited_connections": connections_for_target(block, identity)}
    groups = defaultdict(list)
    leaving = defaultdict(set)
    chain_termini=set()
    chemistry=[]
    ccd_bonds=table(block,"_chem_comp_bond.")

    def issue(reason, detail):
        context["issues"].append({"reason": reason, "detail": detail})

    def add_edge(left, right, a, b, basis, loss=("", "")):
        lam = [x for x in by_key[left]["observed_heavy_atoms"] if x["name"] == a]
        ram = [x for x in by_key[right]["observed_heavy_atoms"] if x["name"] == b]
        lengths = sorted(dist(x["xyz"], y["xyz"]) for x in lam for y in ram)
        has_alternatives=any(x["altloc"] for x in lam+ram)
        measured=[d for d in lengths if 1.0<=d<=2.2]
        if not measured or (not has_alternatives and len(measured)!=len(lengths)):
            issue("TARGET_CONNECTION_GEOMETRY_UNRESOLVED", [left, right, a, b])
            return
        leaving[left].add(loss[0])
        leaving[right].add(loss[1])
        context["edges"].append({"members": [left, right], "atoms": [a, b], "basis": basis,
                                 "observed_distances_A": [round(d, 4) for d in measured]})

    for key, member in by_key.items():
        groups[member["instance"], member["entity_type"]].append(key)
    branch_scheme = table(block, "_pdbx_branch_scheme.")
    branch_list = table(block, "_pdbx_entity_branch_list.")
    branch_links = table(block, "_pdbx_entity_branch_link.")
    polymer_sequence = table(block, "_pdbx_poly_seq_scheme.")

    for (instance, entity_type), subset in groups.items():
        if entity_type == str(gemmi.EntityType.Polymer):
            label = row_by_key[subset[0]][1]
            declared = {(int(r["seq_id"]), r["mon_id"]) for r in polymer_sequence
                        if r.get("asym_id") == label and normalize(r.get("seq_id")).isdigit()}
            mapped = {}
            for key in subset:
                _, author, number, comp = key
                hits = [r for a, r in instances[instance][2] if a == author and str(r.seqid) == number and r.name == comp]
                if len(hits) == 1 and hits[0].label_seq is not None:
                    mapped[hits[0].label_seq, comp] = key
            if not declared or set(mapped) != declared or len(mapped) != len(subset):
                issue("PEPTIDE_TARGET_DECLARED_SEQUENCE_INCOMPLETE", instance)
                continue
            chain_termini.add(mapped[max(mapped)])
            for a, b in pairwise(sorted(mapped)):
                if b[0] == a[0]+1:
                    add_edge(mapped[a], mapped[b], "C", "N", "deposited_polymer_sequence", ("OXT", ""))
        elif entity_type == str(gemmi.EntityType.Branched):
            label = row_by_key[subset[0]][1]
            mapped = {}
            entity = set()
            for key in subset:
                _, author, number, comp = key
                matches = [x for x in branch_scheme if x.get("asym_id") == label and x.get("mon_id") == comp
                           and author == normalize(x.get("pdb_asym_id"))
                           and number == normalize(x.get("pdb_seq_num"))]
                if len(matches) != 1:
                    issue("GLYCAN_BRANCH_NUMBERING_AMBIGUOUS", key)
                    continue
                row = matches[0]
                num = normalize(row["num"])
                if num in mapped:
                    issue("GLYCAN_BRANCH_NUMBERING_DUPLICATE", key)
                    continue
                mapped[num] = key
                entity.add(row["entity_id"])
            declared = {normalize(x["num"]) for x in branch_list if x["entity_id"] in entity}
            if len(entity) != 1 or not declared or set(mapped) != declared or len(mapped) != len(subset):
                issue("GLYCAN_TARGET_DECLARED_BRANCH_INCOMPLETE", instance)
                continue
            for link in branch_links:
                if link["entity_id"] not in entity:
                    continue
                left_id, right_id = (normalize(link[f"entity_branch_list_num_{n}"]) for n in (1, 2))
                if left_id not in mapped or right_id not in mapped:
                    issue("GLYCAN_BRANCH_LINK_ENDPOINT_MISSING", [instance, left_id, right_id])
                    continue
                left, right = mapped[left_id], mapped[right_id]
                if (left[3], right[3]) != (link["comp_id_1"], link["comp_id_2"]):
                    issue("GLYCAN_BRANCH_LINK_COMPONENT_MISMATCH", [left, right])
                    continue
                add_edge(left, right, link["atom_id_1"], link["atom_id_2"], "deposited_branch_link",
                         (normalize(link.get("leaving_atom_id_1")), normalize(link.get("leaving_atom_id_2"))))
    depos_lookup = defaultdict(list)
    for key, row in row_by_key.items():
        depos_lookup[(str(row[1]), key[1], key[2], key[3])].append(key)

    for conn in context["deposited_connections"]:
        kind = conn["kind"]
        if kind not in COVALENT_CONNECTIONS:
            continue
        keys = []
        for end in conn["ends"]:
            keys.append(depos_lookup[(normalize(end.get("label_asym")), normalize(end.get("auth_asym")),
                         normalize(end.get("auth_seq"))+normalize(end.get("insertion")), normalize(end.get("ccd")))])
        if not all(keys):
            issue("EXTERNAL_COVALENT_TARGET_SCOPE", conn.get("id", kind))
            continue
        if not all(len(matches)==1 for matches in keys):
            issue("TARGET_CONNECTION_COPY_AMBIGUOUS", conn.get("id", kind))
            continue
        left, right = keys[0][0], keys[1][0]
        if left != right:
            atom_names = [end.get("atom") or end.get("label_atom") for end in conn["ends"]]
            if all(atom_names) and not any({left, right}==set(e["members"]) and
                                          set(atom_names)==set(e["atoms"]) for e in context["edges"]):
                loss=["",""]
                if kind=="covale" and set(atom_names)=={"C","N"}:
                    k=atom_names.index("C")
                    donor=(left,right)[k]
                    observed=set(by_key[donor]["observed_heavy_atom_names"])
                    if "OXT" not in observed and carboxyl_atom_evidence(donor[3],ccd_bonds,observed):
                        loss[k]="OXT"
                count=len(context["edges"])
                add_edge(left,right,*atom_names,"deposited_struct_conn",loss=loss)
                if len(context["edges"])!=count and "OXT" in loss:
                    reacted=(left,right)[loss.index("OXT")]
                    chemistry.append({"member":reacted,"atom":"OXT","status":"DONOR_LEAVING_ATOM_FOR_OBSERVED_C_N_BOND",
                                      "connection":conn["id"],"basis":"deposited_bond_and_CCD_carboxyl_chemistry"})

    if len(members) > 1:
        seen = {next(iter(by_key))}
        while True:
            connected = seen | {k for e in context["edges"] if seen.intersection(e["members"]) for k in e["members"]}
            if seen == connected:
                break
            seen = connected
        if seen != set(by_key):
            issue("COMPLETE_TARGET_CONNECTION_GRAPH_UNRESOLVED", sorted(set(by_key)-seen))
    for key, member in by_key.items():
        expected = set(ccd_heavy_atoms(block, member["component"]) or ()) - leaving[key]
        observed = set(member["observed_heavy_atom_names"])
        missing=expected-observed
        if not expected or missing:
            issue("TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED",[key,sorted(missing)])
        if missing=={"OXT"}:
            deps=[name for name in ("CA","C","O") if name in observed]
            mode="PEPTIDE_C_TERMINAL_OXT_UNOBSERVED" if key in chain_termini else (
                "DISCRETE_AMINO_ACID_CARBOXYL_UNRESOLVED" if member["entity_type"]==str(gemmi.EntityType.NonPolymer)
                else "OXT_POSITION_OR_LINKAGE_UNRESOLVED")
            chemistry.append({"member":key,"atom":"OXT","status":mode,"observed_backbone":deps,
                              "ccd_carboxyl_supported":carboxyl_atom_evidence(key[3],ccd_bonds,observed),
                              "coordinate_scope":"observed_atoms_only_no_complete_target_clearance"})
        member["complete_component_scope"] = sorted(expected)
        member["observed_expected_missing"] = sorted(missing)
    if chemistry:
        context["terminal_chemistry"]=chemistry
    if any(a["altloc"] for member in members for a in member["observed_heavy_atoms"]):
        states,error=alternate_target_states(members,context["edges"])
        if error:
            issue(error, "all observed target states must have complete compatible atom and connection evidence")
        else:
            context["target_conformers"]=states
    context["complete"] = not context["issues"]
    return members, points, context


OBSERVED_SCOPE = "observed_target_atoms_only_v1"
OBSERVED_SCOPE_ISSUES = frozenset({
    "TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED", "TARGET_CONFORMER_INCOMPLETE_ATOMS",
})


def observed_target_view(block, identity, view):
    """Select an explicitly bounded observed subset without changing the complete target."""
    instances, chains, members, points, coords, footprint, reasons, target = view
    if (target["complete"] or len(members) != 1 or target["edges"] or target["deposited_connections"]
            or {issue["reason"] for issue in target["issues"]} - OBSERVED_SCOPE_ISSUES
            or set(reasons) - OBSERVED_SCOPE_ISSUES - {"HOLO_TARGET_OR_SITE_ALTERNATIVES"}):
        return None
    member = members[0]
    if member["entity_type"] != str(gemmi.EntityType.NonPolymer):
        return None
    expected, observed = map(set, (member["complete_component_scope"], member["observed_heavy_atom_names"]))
    if len(observed) < 3 or not observed < expected or {a["name"] for a in member["observed_heavy_atoms"]} != observed:
        return None
    missing = expected - observed
    model, = identity["model_scope"]
    explicit = set()
    for atom in table(block, "_pdbx_unobs_or_zero_occ_atoms."):
        if (normalize(atom.get("PDB_model_num")) == str(model)
                and atom.get("label_asym_id") == member["label_asym"]
                and atom.get("auth_asym_id") == member["author_chain"]
                and normalize(atom.get("auth_seq_id")) + normalize(atom.get("PDB_ins_code")) == member["author_seq"]
                and atom.get("label_comp_id") == member["component"]
                and not normalize(atom.get("label_alt_id"))):
            explicit.add(atom["label_atom_id"])
    if not missing <= explicit:
        return None
    selected = member | {"complete_component_scope": sorted(observed)}
    states, problem = alternate_target_states([selected], ())
    if problem:
        return None
    scope = {"definition": OBSERVED_SCOPE, "target_member": list(member_key(member)),
             "label_asym": member["label_asym"], "observed_atoms_by_state": [
                 {"altloc": state["member_altlocs"][0],
                  "atom_names": sorted(member["observed_heavy_atoms"][i]["name"] for i in state["indices"])}
                 for state in states
             ], "unassessed_deposited_heavy_atoms": sorted(missing),
             "complete_target_clearance": False}
    limited = target | {"complete": True, "issues": [], "target_conformers": states}
    reduced_reasons = [reason for reason in reasons if reason not in OBSERVED_SCOPE_ISSUES]
    return (instances, chains, [selected], points, coords, footprint, reduced_reasons, limited), scope
