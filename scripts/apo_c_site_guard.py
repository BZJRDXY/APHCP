"""Scope and occupancy evidence for a fixed experimental observation."""

from functools import lru_cache
from math import isfinite

import gemmi
import numpy as np

NEIGHBORHOOD_VERSION = "deposited-model-and-crystal-neighborhood-v1"
FACT_VERSION = "fixed-candidate-site-facts-v1"
PERIPHERAL_STERIC = "PERIPHERAL_NONPOLYMER_SEPARATED_IN_LOCAL_FITS"


@lru_cache(maxsize=128)
def heavy_atom_radius(element):
    e = gemmi.Element(element)
    return e.vdw_r if e.atomic_number > 1 and isfinite(e.vdw_r) and e.vdw_r > 0 else None


def steric_margin(target, target_elements, observed, observed_elements):
    """Smallest separation of observed atomic surfaces across a trial placement."""
    r = [heavy_atom_radius(e) for e in target_elements]
    s = [heavy_atom_radius(e) for e in observed_elements]
    if not r or not s or None in r or None in s:
        return None
    x, y = np.asarray(target), np.asarray(observed)
    if x.shape != (len(r), 3) or y.shape != (len(s), 3) or not np.isfinite(x).all() or not np.isfinite(y).all():
        return None
    return float(np.min(np.linalg.norm(x[:, None] - y[None, :], axis=-1) -
                        np.asarray(r)[:, None] - np.asarray(s)[None, :]))


def crystal_steric_clearance(structure, observation, operator, placed, elements):
    """Check the independent placement against actual crystal images."""
    if not len(placed) or len(placed) != len(elements) or not structure.cell.is_crystal() or not structure.find_spacegroup():
        return None
    model = next(model for model in structure if model.num == observation["model"])
    radii = [heavy_atom_radius(e) for e in elements]
    if None in radii:
        return None
    observed = {atom.element.name for chain in model for residue in chain if not residue.is_water()
                for atom in residue if atom.occ > 0 and not atom.element.is_hydrogen}
    bounds = [heavy_atom_radius(e) for e in observed]
    if not bounds or None in bounds:
        return None
    radius = max(radii) + max(bounds) + .01
    search = gemmi.NeighborSearch(model, structure.cell, radius).populate(include_h=False)
    smallest = None
    for xyz, probe_radius in zip(placed, radii, strict=True):
        point = gemmi.Position(*xyz)
        for mark in search.find_atoms(point, radius=radius):
            contact = mark.to_cra(model)
            atom = contact.atom
            if atom.occ <= 0 or contact.residue.is_water() or atom.element.is_hydrogen:
                continue
            actual = structure.cell.find_nearest_pbc_position(point, atom.pos, mark.image_idx)
            if (contact.residue.subchain == observation["label_asym"]
                    and actual.dist(position(operator.transform, atom)) < .001):
                continue
            margin = actual.dist(point) - probe_radius - heavy_atom_radius(atom.element.name)
            smallest = margin if smallest is None else min(smallest, margin)
    return {"minimum_surface_margin_A": None if smallest is None else round(smallest, 5),
            "separated": smallest is None or smallest >= 0}


def mapped_residues(rows):
    return {
        (str(row["author_chain"]), str(row["author_seq"]), row["component"])
        for row in rows
        if row.get("same_residue_component") and row.get("observed_positive_heavy_atoms", 0) > 0
    }


def matching_site_fact(facts, candidate, mapping):
    if not facts:
        return None
    site = mapped_residues(mapping)
    for fact in facts:
        if fact["apo"] != candidate:
            continue
        footprint = {tuple(row) for row in fact["footprint"]}
        anchors = {tuple(row) for row in fact["anchors"]}
        shared = site & footprint
        if (anchors <= shared and 4 * len(shared) >= 3 * len(footprint)
                and 4 * len(shared) >= 3 * len(site)):
            return {"fact_id": fact["id"], "evidence": fact["evidence"], "shared": len(shared),
                    "known_site": len(footprint), "mapped_site": len(site),
                    "shared_anchors": [list(anchor) for anchor in sorted(anchors)]}
    return None


def position(transform, atom):
    v = transform.apply(atom.pos)
    return gemmi.Position(v.x, v.y, v.z)


def build_neighbor_index(structure, model_id, radius):
    if not structure.cell.is_crystal() or not structure.find_spacegroup():
        return None
    model = next(model for model in structure if model.num == model_id)
    return model, gemmi.NeighborSearch(model, structure.cell, radius).populate(include_h=False)


def neighbors(structure, model_id, probes, radius, selected_label, selected_transform, *,
              polymers_only=False, assembly_transforms=(), retained=None, probe_elements=(), selected_copies=(),
              index=None):
    """Group deposited neighbors by a single actual residue or polymer image."""
    index = build_neighbor_index(structure, model_id, radius) if index is None else index
    if index is None:
        return None
    model, search = index
    groups = {}
    assembly_by_label = {}
    selection = {selected_label: [selected_transform]} if selected_label is not None else {}
    for label, transform in selected_copies:
        selection.setdefault(label, []).append(transform)
    radii = [heavy_atom_radius(element) for element in probe_elements]
    if radii and (len(radii) != len(probes) or None in radii):
        return None
    for label, transform in assembly_transforms:
        assembly_by_label.setdefault(label, []).append(transform)
    for i, xyz in enumerate(probes):
        probe = gemmi.Position(*xyz)
        for mark in search.find_atoms(probe, radius=radius):
            cra = mark.to_cra(model)
            residue, atom = cra.residue, cra.atom
            if atom.occ <= 0 or residue.is_water():
                continue
            polymer = residue.entity_type == gemmi.EntityType.Polymer
            if polymers_only and not polymer:
                continue
            image = structure.cell.find_nearest_pbc_image(probe, atom.pos, mark.image_idx)
            placed = structure.cell.find_nearest_pbc_position(probe, atom.pos, mark.image_idx)
            if any(placed.dist(position(transform, atom)) < 0.001
                   for transform in selection.get(residue.subchain, ())):
                continue
            if retained:
                identity, transform = retained
                if (residue.subchain == identity["label_asym"] and cra.chain.name == identity["author_chain"]
                        and str(residue.seqid) == identity["author_seq"] and residue.name == identity["component"]
                        and placed.dist(position(transform, atom)) < 0.001):
                    continue
            distance = placed.dist(probe)
            if distance > radius:
                continue
            author_residue = (str(residue.seqid), residue.name)
            key = (cra.chain.name, residue.subchain, polymer, mark.image_idx,
                   tuple(image.pbc_shift), None if polymer else author_residue)
            group = groups.setdefault(key, {"distances": {}, "atoms": {}, "residues": set(), "in_selected_assembly": False})
            alt_distances = group["distances"].setdefault(atom.altloc, {})
            alt_distances[i] = min(distance, alt_distances.get(i, radius))
            atom_id = (mark.chain_idx, mark.residue_idx, mark.atom_idx)
            group["atoms"][atom_id] = atom.name, atom.altloc, atom.element.name, author_residue
            atom_radius = heavy_atom_radius(atom.element.name) if radii else None
            if atom_radius is not None and distance <= 2.5 and radii[i] + atom_radius - distance >= .7:
                contacts = group.setdefault("intrusion_edges", {})
                edge = (atom_id, i)
                saved = contacts.get(edge)
                if saved is None or distance < saved["distance_A"]:
                    contacts[edge] = dict(atom_id=atom_id, probe=i, atom=atom.name, element=atom.element.name,
                                          altloc=atom.altloc, occupancy=atom.occ, distance_A=distance,
                                          penetration_A=radii[i] + atom_radius - distance)
            group["residues"].add(author_residue)
            group["in_selected_assembly"] |= any(
                placed.dist(position(transform, atom)) < 0.001
                for transform in assembly_by_label.get(residue.subchain, ())
            )
    rows = []
    for (author, label, polymer, operator, shift, residue), group in groups.items():
        atoms = sorted(group["atoms"].values())
        per_alt = group["distances"]
        shared = per_alt.get(chr(0), {})
        alternatives = [key for key in per_alt if key != chr(0)] or [chr(0)]
        conformers = []
        for alt in sorted(alternatives):
            current = per_alt[alt]
            distances = [min(shared.get(i, radius), current.get(i, radius)) for i in shared.keys() | current.keys()]
            conformers.append(dict(altloc=alt, minimum_A=min(distances),
                                   probe_atoms_within_2A=sum(d <= 2 for d in distances),
                                   probe_atoms_within_2_5A=sum(d <= 2.5 for d in distances),
                                   probe_atoms_within_radius=len(distances),
                                   observed_competitor_atoms=sum(a[1] in (alt, chr(0)) for a in atoms)))
        # Report one physical conformer for summary distances. Preserve the others for readback.
        summary = min(conformers, key=lambda row: (-row["probe_atoms_within_2A"],
                                                  -row["probe_atoms_within_2_5A"], row["minimum_A"]))
        distances = {k: round(v, 4) if isinstance(v, float) else v
                     for k, v in summary.items() if k not in ("altloc", "observed_competitor_atoms")}
        extra = {"intrusion_edges": list(group.get("intrusion_edges", {}).values())} if radii else {}
        rows.append(dict(author_chain=author, label_asym=label, polymer=polymer,
                         symmetry_image=operator, lattice_shift=shift, residue=residue,
                         **distances, conformers=conformers,
                         residues=sorted(group["residues"]), atoms=atoms,
                         in_selected_assembly=group["in_selected_assembly"], **extra))
    return sorted(rows, key=lambda row: (row["minimum_A"], row["label_asym"],
                                         row["symmetry_image"], row["lattice_shift"]))


def physical_intrusion(fits):
    """Use a persistent matching of distinct observed atoms to distinct target probes."""
    def signature(group):
        return (group["author_chain"], group["label_asym"], group["symmetry_image"],
                tuple(group["lattice_shift"]), group["residue"])

    per_fit = [{signature(group): {
        (tuple(edge["atom_id"]), edge["probe"]): edge
        for edge in group["intrusion_edges"] if edge["altloc"] == chr(0) and edge["occupancy"] >= .5}
        for group in groups if group.get("intrusion_edges")} for groups in fits]
    if len(per_fit) < 2:
        return []
    supported = []
    for image in per_fit[0].keys() & set.intersection(*(set(groups) for groups in per_fit[1:])):
        tables = [groups[image] for groups in per_fit]
        edges = set.intersection(*(set(table) for table in tables))
        deep = next((e for e in sorted(edges)
                     if max(t[e]["distance_A"] for t in tables) <= 2.0
                     and min(t[e]["penetration_A"] for t in tables) >= 1.0), None)
        if deep is None:
            continue
        distinct = next(((x, y) for x in sorted(edges) for y in sorted(edges)
                         if x[0] != y[0] and x[1] != y[1]), None)
        if distinct is not None:
            supported.append({"image": image, "fits": len(fits),
                              "deep_edge": [table[deep] for table in tables],
                              "edges": [[table[key] for table in tables] for key in distinct]})
    return supported


def close_surface_intrusion(groups):
    """An uncertain isolated contact needs both short separation and substantial penetration."""
    return any(edge["distance_A"] <= 2.2 and edge["penetration_A"] >= .9
               for group in groups for edge in group.get("intrusion_edges", ()))



def cached_candidate_neighbors(structure, model_id, operator, selected_copies, index, check_deadline):
    """Reuse exact queries within one chain assignment, including their element filters."""
    @lru_cache(maxsize=128)
    def lookup(shape, coordinates, elements):
        if check_deadline is not None:
            check_deadline()
        return neighbors(structure, model_id, np.frombuffer(coordinates).reshape(shape),
                         3.6, None, operator.transform, probe_elements=elements,
                         selected_copies=selected_copies, index=index())

    def inspect(points, elements):
        xyz = np.ascontiguousarray(points, dtype=np.float64)
        return lookup(xyz.shape, xyz.tobytes(), tuple(elements))

    return inspect


def candidate_neighborhood(structure, observation, operator, placed, rmsd, *, retained=None,
                           additional_fits=(), selected_copies=(), lookup=None):
    if not placed or rmsd is None or not isfinite(rmsd):
        return {"status": "UNMEASURED", "groups": []}
    evidence = []
    for target in placed:
        alt, probes, *fields = target
        elements = fields[0] if fields else ()
        def inspect(points):
            if lookup is not None:
                return lookup(points, elements)
            return neighbors(structure, observation["model"], points, 3.6, observation.get("label_asym"),
                             operator.transform, retained=retained, probe_elements=elements,
                             selected_copies=selected_copies)
        groups = inspect(probes)
        if groups is None:
            return {"status": "UNMEASURED", "groups": []}
        overlaps = [group for group in groups if any(
            row["observed_competitor_atoms"] >= 2 and row["minimum_A"] <= 1.65
            and row["probe_atoms_within_2A"] >= 2 and row["probe_atoms_within_2_5A"] >= 3
            for row in group["conformers"]
        )]
        margin_signal = close_surface_intrusion(groups)
        stable = []
        screened_surface = any(edge["penetration_A"] >= .9
                               for group in groups for edge in group.get("intrusion_edges", ()))
        if screened_surface and additional_fits:
            trial = [inspect(placement[alt]) for placement in additional_fits if alt in placement]
            if all(table is not None for table in trial):
                margin_signal = margin_signal or any(close_surface_intrusion(table) for table in trial)
                stable = physical_intrusion([groups, *trial])
            else:
                margin_signal = True
        evidence.append(dict(target_altloc=alt, groups=groups, overlaps=overlaps, probe_heavy_atoms=len(probes),
                             strong_intrusion=stable, unresolved_deep_contacts=margin_signal and not stable))
    if all(row["overlaps"] or row["strong_intrusion"] for row in evidence) and rmsd <= 1.5:
        status = "OBSERVED_COMPETING_NEIGHBORHOOD"
    elif any(row["overlaps"] or row["strong_intrusion"] or row["unresolved_deep_contacts"] for row in evidence):
        status = "NEIGHBORHOOD_OVERLAP_UNRESOLVED"
    else:
        status = "NO_COMPETING_NEIGHBORHOOD_OBSERVED"
    representative = evidence[0]
    return {"status": status, "local_ca_rmsd_A": rmsd, "groups": representative["groups"],
            "overlaps": representative["overlaps"], "probe_heavy_atoms": representative["probe_heavy_atoms"],
            "target_conformers": evidence if len(evidence) > 1 or representative["strong_intrusion"]
            else [representative["target_altloc"]],
            **({"deep_contact_evidence": [{k: row[k] for k in
                 ("target_altloc", "strong_intrusion", "unresolved_deep_contacts")} for row in evidence]} if fields else {})}

def flatten(transform):
    return tuple(x for row in transform.mat.tolist() for x in row) + tuple(transform.vec.tolist())


def expand(data):
    transform = gemmi.Transform()
    transform.mat.fromlist([list(data[:3]), list(data[3:6]), list(data[6:9])])
    transform.vec.fromlist(list(data[9:]))
    return transform


@lru_cache(maxsize=128)
def holo_neighborhood(path, checksum, model_id, selected_label, selected_transform, probe_coordinates,
                      assembly_transforms):
    structure = gemmi.read_structure(path)
    groups = neighbors(structure, model_id, probe_coordinates, 4., selected_label, expand(selected_transform),
                       polymers_only=True, assembly_transforms=[(label, expand(transform))
                       for label, transform in assembly_transforms])
    if groups is None:
        return {"status": "UNMEASURED", "groups": []}
    boundary = [group for group in groups if group["minimum_A"] <= 3.5 and len(group["atoms"]) >= 2
                and (len(group["residues"]) >= 2 or group["probe_atoms_within_radius"] >= 3)]
    return {"status": "ADDITIONAL_POLYMER_SCOPE_REVIEW" if boundary else "SINGLE_RECEPTOR_SCOPE_OBSERVED",
            "groups": groups, "additional_polymer": boundary}
