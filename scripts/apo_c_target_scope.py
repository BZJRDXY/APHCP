"""Whole-target chemistry and observation from a frozen first-model assembly."""
from collections import defaultdict
from itertools import pairwise
from math import dist

import gemmi

from apo_c_triplet_regression import ccd_heavy_atoms, connections_for_target, target_members


COVALENT = {"covale", "disulf", "modres"}


def table(block, category):
    values = block.get_mmcif_category(category)
    return [dict(zip(values, row)) for row in zip(*values.values())]


def member_key(member):
    return (member["instance"], member["author_chain"], member["author_seq"], member["component"])


def normalize(value):
    return "" if value in (None, False, ".", "?") else str(value)


def fixed_target_scope(block, instances, identity):
    """Validate the entire registered target, including non-polymeric branch numbering."""
    members, points = target_members(block, instances, identity)
    by_key = {member_key(m): m for m in members}
    rows = identity["target_residue_instances"]
    row_by_key = {(str(r[0]), str(r[4]), str(r[5]), str(r[6])): r for r in rows}
    context = {"issues": [], "edges": [], "deposited_connections": connections_for_target(block, identity)}
    groups = defaultdict(list)
    leaving = defaultdict(set)

    def issue(reason, detail):
        context["issues"].append({"reason": reason, "detail": detail})

    def add_edge(left, right, a, b, basis, loss=("", "")):
        lam = [x for x in by_key[left]["observed_heavy_atoms"] if x["name"] == a]
        ram = [x for x in by_key[right]["observed_heavy_atoms"] if x["name"] == b]
        lengths = sorted(dist(x["xyz"], y["xyz"]) for x in lam for y in ram)
        if not lengths or any(not 1.0 <= d <= 2.2 for d in lengths):
            issue("TARGET_CONNECTION_GEOMETRY_UNRESOLVED", [left, right, a, b])
            return
        leaving[left].add(loss[0])
        leaving[right].add(loss[1])
        context["edges"].append({"members": [left, right], "atoms": [a, b], "basis": basis,
                                 "observed_distances_A": [round(d, 4) for d in lengths]})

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
        if kind not in COVALENT:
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
            if all(atom_names) and not any({left, right}==set(e["members"]) for e in context["edges"]):
                add_edge(left, right, *atom_names, "deposited_struct_conn")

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
        if not expected or expected - observed:
            issue("TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED", [key, sorted(expected-observed)])
        if any(x["altloc"] for x in member["observed_heavy_atoms"]):
            issue("TARGET_LOCAL_ALTERNATIVE_CONFORMATIONS", key)
        member["complete_component_scope"] = sorted(expected)
        member["observed_expected_missing"] = sorted(expected-observed)
    context["complete"] = not context["issues"]
    return members, points, context
