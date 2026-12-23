"""Descriptive Holo comparisons on a single fixed experimental Apo chain.

No causal or ligand-role inference. Shared pocket residues use Apo label_seq_id.
"""
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree

from triplet_motion_math import Frame, fit, rms, chis, circular
from triplet_sources import require


def ligand_check(record, ccd):
    target = record["target"]
    code = record["chem"].removeprefix("ccd:")
    require(len(target["members"]) == 1 and target["members"][0]["identity"][6] == code,
            "Wrong ligand instance")
    ref = ccd.get(code)
    if not ref or not ref["inchi"]:
        return None, ["missing_dictionary"]
    observed = Counter((i[1], i[3].upper()) for i in target["atoms"])
    expected = Counter((k, v[0]) for k, v in ref["atoms"].items())
    problems = []
    if observed != expected:
        problems.append("atom_set_or_alternate")
    chem = record["chemistry"]
    ids = {int(row[4]) for row in target["atoms"]}
    for link in chem["links"]:
        ends = link.get("source", {}).get("ends", [])
        if len(ends) != 2 or any(not str(e.get("id", "")).isdigit() for e in ends):
            problems.append("unknown_endpoints")
        elif any(int(e["id"]) in ids for e in ends):
            problems.append("target_link")
    if chem["omitted"]:
        problems.append("unresolved_external_link")
    atoms = chem["components"].get("chem_comp_atom", [])
    bonds = chem["components"].get("chem_comp_bond", [])
    if atoms:
        elements = Counter((a["atom_id"],a["type_symbol"].upper()) for a in atoms
                           if a["type_symbol"].upper() not in ("H","D"))
        if elements != expected:
            problems.append("embedded_atom_set")
        stereo = {a["atom_id"]: a.get("pdbx_stereo_config") for a in atoms}
        if any(v[2] not in ("N", None, False) and stereo.get(k) != v[2]
               for k, v in ref["atoms"].items()):
            problems.append("stereo_unconfirmed")
    else:
        problems.append("no_embedded_atom_table")
    if bonds:
        rows = sorted([*sorted((b["atom_id_1"], b["atom_id_2"])),
                       str(b["value_order"]).upper(), b.get("pdbx_stereo_config")] for b in bonds
                      if {b["atom_id_1"], b["atom_id_2"]} <= ref["atoms"].keys())
        if rows != ref["bonds"]:
            problems.append("bond_or_stereo_difference")
    elif ref["bonds"]:
        problems.append("no_embedded_bonds")
    return ref["inchi"], problems


def project(record, ccd):
    """Project only unambiguous residues, leaving unmatched positions missing."""
    raw = record
    key, issues = ligand_check(raw, ccd)
    n = len(raw["apo"])
    grid = np.full((n, 3), np.nan)
    index = {}
    for i, j, size in raw["segments"]:
        require(i > 0 and j > 0 and size > 0 and j + size <= n + 1 and
                i + size <= len(raw["names"]) + 1, "Invalid segment")
        for k in range(size):
            require(i+k not in index, "Ambiguous mapping")
            index[i+k] = j+k
    require(len(set(index.values())) == len(index), "Non-injective mapping")
    require(len(raw["ids"]) == len(raw["ca"]), "Invalid trace")
    for i, xyz in zip(raw["ids"], raw["ca"]):
        if i + 1 in index:
            j = index[i+1]
            if raw["names"][i] == raw["apo"][j-1]:
                grid[j-1] = xyz
    residues = {}
    for hch, h, _, hc, ach, a, _, ac in raw["site"]:
        require(index.get(h) == a and a not in residues and ach in (None, raw["src"][3]),
                "Pocket mapping mismatch")
        side = raw["pocket"].get(str(h-1))
        if not side or hc != ac or hc != side["comp"] or ac != raw["apo"][a-1]:
            residues[a] = (None, None)
            continue
        atoms = side["atoms"]
        pos = {name: np.array(xyz) for _,name,_,alt,occ,xyz in atoms if not alt and occ >= .5}
        valid = len(pos) == len(atoms)
        residues[a] = (hc, pos if valid else None)
    core = raw["fit"]
    arm = None
    if core.get("status") == "fit":
        arm = Frame(np.array(core["rotation"]), np.array(core["translation"]))
    return dict(src=raw["src"], cid=raw["cid"], seq=raw["apo"], sid=raw["sid"],
                pdb=raw["pdb"], code=raw["chem"], identity=key, chem_flags=issues,
                grid=grid, sites=residues, construct=raw["construct"],
                ligand=np.array(raw["target"]["xyz"]), arm=arm, quality=raw["quality"],
                links=len(raw["chemistry"]["links"]), context=raw["profiles"], risk=raw["risks"], role=raw["role"])


def compare_holos(left, right, minimum=0.7):
    a, b = left, right
    require(a["src"] == b["src"] and a["cid"] == b["cid"] and a["seq"] == b["seq"],
            "Different Apo source, assembly, chain or sequence")
    require(a["pdb"] != b["pdb"] and a["sid"] != b["sid"], "Same Holo source")
    common = sorted(a["sites"].keys() & b["sites"].keys())
    union = a["sites"].keys() | b["sites"].keys()
    require(len(common) >= 3 and len(common) >= minimum*len(union)-1e-9, "Insufficient overlap")
    out = dict(common=common, union=sorted(union), min_quality=min(a["quality"], b["quality"]),
               same_ccd=a["code"] == b["code"], inchi=[a["identity"], b["identity"]],
               chemistry=[a["chem_flags"], b["chem_flags"]], roles=[a["role"],b["role"]])
    limitations = []
    if any(out["chemistry"]) or not all(out["inchi"]):
        limitations.append("chemistry")
    elif out["same_ccd"] != (a["identity"] == b["identity"]) or (
            not out["same_ccd"] and a["identity"][:14] == b["identity"][:14]):
        limitations.append("same_graph_or_stereo_only")
    if not a["construct"] or not b["construct"]:
        limitations.append("construct")
    out["structure_link_context"] = [a.get("links"), b.get("links")]
    if out["min_quality"] < 2:
        limitations.append("source_flags")
    changed = [k for k in ("metal_5.0","component_5.0","polymer_5.0")
               if a["context"].get(k) != b["context"].get(k)]
    if changed:
        limitations.append("environment")
    out.update(context_change=changed, limitations=limitations, clean=False)
    x, y = a["grid"], b["grid"]
    ok = np.isfinite(x).all(1) & np.isfinite(y).all(1)
    core = ok.copy()
    core[np.array(sorted(union))-1] = False
    ids = np.flatnonzero(core)
    out.update(anchors=len(ids), anchor_index=ids.tolist())
    frame, info = fit(x[core], y[core])
    if frame is None or len(ids)<12 or a["arm"] is None or b["arm"] is None:
        limitations.append("no_common_fit")
        return out
    through = b["arm"].inverse().after(a["arm"])
    xyz = a["ligand"]
    shift = frame.apply(xyz)
    # Evaluate both targets, in both directions, without subtracting unrelated RMSDs.
    diff = max(float(np.linalg.norm(shift-through.apply(xyz),axis=1).max()),
               float(np.linalg.norm(frame.inverse().apply(b["ligand"]) -
                                    through.inverse().apply(b["ligand"]),axis=1).max()))
    near = min(float(cKDTree(b["ligand"]).query(shift)[0].min()),
               float(cKDTree(a["ligand"]).query(frame.inverse().apply(b["ligand"]))[0].min()))
    if diff >= 1-1e-6:
        limitations.append("frame_disagreement")
    if near > 4:
        limitations.append("separate_target_positions")
    out.update(core_A=info["anchor_rmsd"], projection_max_A=diff,
               closest_ligand_atoms_A=near, transform=frame.record())
    idx = np.array(common)-1
    if not ok[idx].all():
        limitations.append("missing_pocket_ca")
    valid = idx[ok[idx]]
    if len(valid)<3:
        return out
    vectors = frame.apply(x[valid])-y[valid]
    via = through.apply(x[valid])-y[valid]
    side = []
    for i in common:
        ca, pa = a["sites"][i]
        cb, pb = b["sites"][i]
        if not ca or ca != cb or pa is None or pb is None:
            limitations.append("conditional_residue")
            continue
        # Single unambiguous first torsion only. Do not infer a flip for symmetric termini.
        if ca in ("VAL","LEU","PRO","ALA","GLY"):
            continue
        f, g = chis(ca, pa), chis(ca, pb)
        angle = circular(f[0],g[0]) if f and g else None
        if angle is not None:
            side.append([i,ca,float(angle)])
    peak = float(np.linalg.norm(vectors,axis=1).max())
    out.update(visible=(valid+1).tolist(), local_rms_A=rms(vectors),
               pivot_rms_A=rms(via), max_ca_A=peak, chi1_deg=side,
               limitations=sorted(set(limitations)), clean=not limitations)
    return out


def refine_context(evidence, status):
    """Apply the independent Holo contact audit, preserving the preliminary grade."""
    allowed = {"unchecked", "conditional", "inventory_difference",
               "same_components_only", "neither_observed"}
    require(status in allowed and "pre_context_clean" not in evidence,
            "Invalid or repeated contact comparison")
    flags = list(evidence["limitations"])
    if status != "neither_observed":
        flags.append("holo_5A_" + status)
    return dict(evidence, pre_context_clean=evidence["clean"], contact_check=status,
                limitations=sorted(set(flags)),
                clean=bool(evidence["clean"] and status == "neither_observed"))
