"""Measure receptor closure independently of empty-site qualification."""

import gemmi
import numpy as np
from scipy.spatial import cKDTree, distance

from apo_c_pair import align_coordinates, reference_positions
from apo_c_site_guard import neighbors
from apo_c_triplet_regression import positive_heavy, residue_index
from holo_source_mapping import assembly_instances


def blank_heavy(residue, operator):
    return [a for a in positive_heavy(residue, operator) if not a["altloc"] and a["occupancy"] >= .5]


def alpha(residue, operator):
    atoms = [a for a in blank_heavy(residue, operator) if a["name"] == "CA"]
    return atoms[0]["xyz"] if len(atoms) == 1 else None


def core_placements(anchors, target, *, trimmed=False):
    if len(anchors) < (24 if trimmed else 12):
        return None
    projections, errors, accepted = [], [], []
    for group in (anchors[::2], anchors[1::2]):
        h, c = (np.asarray([row[i] for row in group]) for i in (1, 2))
        if min(np.linalg.matrix_rank(points - points.mean(axis=0)) for points in (h, c)) < 2:
            return None
        rot, shift, error = align_coordinates(h, c)
        if trimmed:
            keep = np.linalg.norm(h @ rot + shift - c, axis=1) <= 2.5
            retained = [row for row, use in zip(group, keep, strict=True) if use]
            if (len(retained) < max(8, .6 * len(group)) or sum(row[3] <= 18 for row in retained) < 3
                    or min(np.linalg.matrix_rank(points[keep] - points[keep].mean(axis=0))
                           for points in (h, c)) < 2):
                return None
            rot, shift, error = align_coordinates(h[keep], c[keep])
            group = retained
        if not np.isfinite(error) or error > 1.5:
            return None
        projections.append(target @ rot + shift)
        errors.append(error)
        accepted.append([row[0] for row in group])
    movement = float(max(np.linalg.norm(projections[0] - projections[1], axis=1)))
    return (projections, errors, movement, accepted) if np.isfinite(movement) and movement <= 1.0 else None


def projection_contacts(projections, atom_xyz):
    distances = [distance.cdist(points, atom_xyz) for points in projections]
    same = np.argwhere(np.maximum.reduce(distances) < 1.8)
    if len({int(a) for a, _ in same}) < 2 or len({int(b) for _, b in same}) < 2:
        return []
    return [(int(a), int(b), [round(float(table[a, b]), 4) for table in distances]) for a, b in same]


def closed_site_evidence(holo, prepared, block, structure, observation, motion, candidate_copies=None):
    """Use two disjoint stable local shells and report measured receptor/external contacts."""
    hblock, hs, _, _, _ = prepared
    if len(hs) != 1 or len(structure) != 1 or len(holo["target_members"]) != 1:
        return None
    member, = holo["target_members"]
    target_atoms = member["observed_heavy_atoms"]
    if (member.get("missing_ccd_heavy_atom_names") != [] or len(target_atoms) < 3
            or any(a["altloc"] or a["occupancy"] < .5 for a in target_atoms)
            or holo.get("external_covalent_connections")):
        return None
    target = np.asarray([a["xyz"] for a in target_atoms])
    target_tree = cKDTree(target)
    fixed = assembly_instances(hs, str(holo["identity"]["assembly"]), hs[0], include_water=False)
    copies = candidate_copies if candidate_copies is not None else assembly_instances(
        structure, str(observation["assembly"]), structure[0], include_water=False)
    hop, _, hres = fixed[holo["binding_instance"]]
    cop, label, cres = copies[observation["instance"]]
    hr, cr = residue_index(hres), residue_index(cres)
    ha = next(iter({row[0] for row in hres if row[1].entity_type == gemmi.EntityType.Polymer}), None)
    accession = motion["accession"]
    href = reference_positions(hblock, accession, ha)
    cref = reference_positions(block, accession, observation["author_chain"])
    candidate = {u: j for j, u in cref.items()}
    anchors = []
    target_resids = {row[0] for row in motion["residue_register"]}
    for i, u in sorted(href.items()):
        j = candidate.get(u)
        if i in target_resids or i not in hr or j not in cr or hr[i][1].name != cr[j][1].name:
            continue
        left, right = alpha(hr[i][1], hop), alpha(cr[j][1], cop)
        if left is not None and right is not None:
            separation = target_tree.query(left)[0]
            if separation >= 7:
                anchors.append(([i, j, u], left, right, separation))
    placements = core_placements([row for row in anchors if row[3] <= 18], target)
    method = "local_shell_7_to_18_A"
    if placements is None:
        placements = core_placements(anchors, target, trimmed=True)
        method = "trimmed_same_chain_core_with_local_support"
        if placements is None:
            return None
    projections, errors, movement, accepted = placements
    before = cKDTree(np.concatenate(projections))
    observed = [(str(r.seqid), a) for _, r in cres if r.entity_type == gemmi.EntityType.Polymer
                for a in blank_heavy(r, cop)]
    if not observed:
        return None
    distances, _ = before.query([a["xyz"] for _, a in observed])
    observed = [v for v, d in zip(observed, distances, strict=True) if d < 1.8]
    if len(observed) < 2:
        return None
    contacts = projection_contacts(projections, [a["xyz"] for _, a in observed])
    if not contacts:
        return None
    outside = [neighbors(structure, structure[0].num, points, 2.5, label, cop.transform)
               for points in projections]
    status = ("UNRESOLVED" if any(g is None for g in outside) else
              "OBSERVED_NEARBY_COMPONENT" if any(outside) else "NO_EXTERNAL_ATOM_WITHIN_TESTED_RADIUS")
    return {
        "scope": "receptor_closes_over_anchored_holo_footprint_v1",
        "anchors": accepted,
        "anchor_method": method,
        "anchor_fit_rmsd_A": [round(v, 4) for v in errors],
        "maximum_projection_difference_A": round(movement, 4),
        "receptor_contacts": [
            {"holo_target_atom": target_atoms[i]["name"], "candidate_receptor_author_seq": observed[j][0],
             "candidate_receptor_atom": observed[j][1]["name"], "distances_A": distances}
            for i, j, distances in contacts
        ],
        "external_neighborhood": status,
        "external_nearby_minimum_A": [min((v["minimum_A"] for v in group), default=None) if group is not None else None
                                      for group in outside],
        "empty_site_use_licensed": False,
    }
