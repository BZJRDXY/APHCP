"""Export each accepted assembly and validate the actual pocket and coordinates."""

import argparse
import gzip
import os
import tempfile
import json
import time
from pathlib import Path
from itertools import product

import apo_c_autopilot as auto
import gemmi
import numpy as np
from apo_c_coordinate_screen import prepare, rank_sites
from apo_c_discovery_routes import routed_entity_proof
from apo_c_holo_reference import HoloReferenceFileError, check_reference_file, resolve_holo_reference
from apo_c_site_fetch import DeliveryGeometryRejected, publish_pair
from apo_c_copy_route import ROUTE, readback_clearance
from apo_c_component_routes import (COFACTOR, CONFORMERS, MIXED, NONMETAL, retained_cofactor,
                                     measured_nonmetal_clearance, mixed_components_complete)
from apo_c_site_guard import (NEIGHBORHOOD_VERSION, PERIPHERAL_STERIC, candidate_neighborhood,
                             crystal_steric_clearance, flatten, holo_neighborhood, steric_margin)
from apo_c_pilot import now, read_json, sha
from apo_c_screen_evidence import read_screen_evidence
from apo_c_site_run import query, site_path, writer_lock
from apo_c_use_decisions import UsePolicyError, current_decisions
from holo_archive_runtime import durable_json, sync_path
from holo_source_mapping import assembly_instances
from scipy.spatial import cKDTree
from verify_apo_c_autopilot import (
    atoms,
    audit_delivery_assembly,
    check_observation,
    instances,
)



def readback_construct(case, holo, candidate_path, observation, proof, *, run=None):
    import hashlib
    from apo_c_discovery_routes import EXACT_SITE_PROOF, fixed_deposited_chain_site, matching_deposited_species
    from apo_c_pair import reference_positions

    if proof.get('basis') == EXACT_SITE_PROOF:
        positions = {row['label_seq'] for row in holo['site_residues']}
        sides = ((case['source_uri'], holo['binding_label'], holo['site_residues'][0]['author_chain'], 'holo'),
                 (candidate_path, observation['label_asym'], observation['author_chain'], 'candidate'))
        for path, label, author, side in sides:
            block = gemmi.cif.read(path).sole_block()
            expected = proof[side]
            if fixed_deposited_chain_site(block,label,expected['entity'],author,positions,
                                           require_reference=expected['accession'] is not None) != expected:
                return False
        left, right = proof['holo']['taxon'], proof['candidate']['taxon']
        if left != right:
            if run is None or not proof.get('shared_species'):
                return False
            if matching_deposited_species(run, left, right, cached_only=True) != proof['shared_species']:
                return False
        mapping = observation['mapped_site']
        return (len(mapping) == len(positions) and {row['holo_label_seq'] for row in mapping} == positions
                and all(row['holo_label_seq'] == row['candidate_label_seq'] for row in mapping))

    signatures = []
    canonical = dict((int(k), int(v)) for k, v in proof['pocket_positions'])
    if set(canonical) != {row['label_seq'] for row in holo['site_residues']}:
        return False
    for path, label, author in ((case['source_uri'], holo['binding_label'], holo['site_residues'][0]['author_chain']),
                                 (candidate_path, observation['label_asym'], observation['author_chain'])):
        block = gemmi.cif.read(path).sole_block()
        structure = gemmi.make_structure_from_block(block)
        ids = {str(res.entity_id) for chain in structure[0] if chain.name == author for res in chain
               if res.subchain == label and res.entity_type == gemmi.EntityType.Polymer}
        if len(ids) != 1:
            return False
        entity = next((item for item in structure.entities if item.name in ids), None)
        if entity is None or not entity.full_sequence:
            return False
        reference = reference_positions(block, proof['deposited_accession'], author)
        if any(reference.get(n) != u for n,u in canonical.items()):
            return False
        signatures.append(hashlib.sha256(' '.join(entity.full_sequence).encode()).hexdigest())
    return signatures == [proof['monomer_sequence_sha256']]*2


def verify_native_end_reconciliation(case, holo, original, entity, observation):
    from apo_c_pair import deposited_native_end_scope, get_sequence, reconcile_native_ends, sequence_map
    from holo_source_mapping import assembly_instances

    trace = entity['sequence_alignment']
    accession, = entity['common_uniprot']
    h_block = gemmi.cif.read(case['source_uri']).sole_block()
    c_block = gemmi.cif.read(original).sole_block()
    hs, cs = (gemmi.make_structure_from_block(block) for block in (h_block, c_block))
    hi = assembly_instances(hs, holo['identity']['assembly'], hs[0])
    ci = assembly_instances(cs, observation['assembly'], cs[0])
    q = get_sequence(hs, hi[holo['binding_instance']][2])
    c = get_sequence(cs, ci[observation['instance']][2])
    h_author = holo['site_residues'][0]['author_chain']
    prior, comparison = sequence_map(q, c)
    positions = {row['holo_label_seq']: row['candidate_label_seq'] for row in observation['mapped_site']}
    recalculated = reconcile_native_ends(
        q, c, prior, comparison, positions,
        deposited_native_end_scope(h_block, accession, h_author, len(q)),
        deposited_native_end_scope(c_block, accession, observation['author_chain'], len(c)))
    return bool(recalculated and recalculated[1] == trace
                and all(recalculated[0].get(i) == j for i, j in positions.items()))


def compatible_local_placements(hr, cr, ho, co, register, target_atoms, budget=64):
    """Test independent, observed anchor alternatives without synchronizing unrelated labels."""
    def observed(residue, operator):
        if residue is None:
            return []
        coords = [operator.transform.apply(atom.pos) for atom in residue if atom.name=="CA" and atom.occ>0]
        return list({tuple(point):point for point in coords}.values())

    anchors=[(observed(hr.get(i),ho), observed(cr.get(j),co)) for i,j in register.items()]
    if len(anchors)<4 or any(not h or not c for h,c in anchors):
        return None,"NONMETAL_CONFORMER_ANCHORS_INCOMPLETE"
    possibilities=1
    choices=[]
    for h,c in anchors:
        choices.append(list(product(h,c)))
        possibilities*=len(choices[-1])
    if possibilities>budget:
        return None,"NONMETAL_CONFORMER_BUDGET"
    trials=[]
    for variant in product(*choices):
        left,right=zip(*variant)
        for keep in (range(len(left)), [i for i in range(len(left)) if i!=len(left)//2]):
            l,r=[left[i] for i in keep],[right[i] for i in keep]
            arrays=tuple(np.array([tuple(v) for v in points]) for points in (l,r))
            if min(np.linalg.matrix_rank(x-x.mean(axis=0)) for x in arrays)<2:
                return None,"NONMETAL_CONFORMER_ANCHORS_DEGENERATE"
            fit=gemmi.superpose_positions([gemmi.Position(*x) for x in r], [gemmi.Position(*x) for x in l])
            if not np.isfinite(fit.rmsd) or fit.rmsd>1.5:
                return None,"NONMETAL_CONFORMER_ALIGNMENT_UNSTABLE"
            trials.append(np.array([tuple(fit.transform.apply(pos)) for _,pos in target_atoms]))
    if not trials or max(float(np.max(np.linalg.norm(x-trials[0],axis=1))) for x in trials)>1.5:
        return None,"NONMETAL_CONFORMER_PROJECTION_UNSTABLE"
    return trials,None


def complete_nonmetal_assessment(candidate, obs, c, ci, co, hr, cr, ho, target_atoms, target_elements, footprint):
    probes,reason=compatible_local_placements(hr,cr,ho,co,footprint,target_atoms)
    if probes is None:
        return {"status":reason}
    block=gemmi.cif.read(candidate).sole_block()
    fixed=assembly_instances(c,obs["assembly"],c[0],include_water=True)
    clearance=measured_nonmetal_clearance(block,fixed,obs,probes,target_elements)
    if clearance["status"]!="OBSERVED_PERIPHERAL_NONMETAL":
        return clearance
    for points in probes:
        crystal=crystal_steric_clearance(c,obs,co,points,target_elements)
        if not (crystal or {}).get("separated"):
            return {"status":"NONMETAL_CRYSTAL_PROJECTION_UNRESOLVED","component_checks":clearance}
    tree=cKDTree(probes[0])
    for key,(operator,rows) in ci.items():
        for _,residue in rows:
            if residue.is_water() or (key==obs["instance"] and residue.entity_type==gemmi.EntityType.Polymer):
                continue
            heavy=[a for a in residue if not a.element.is_hydrogen]
            positions=[tuple(operator.transform.apply(a.pos)) for a in heavy]
            if not positions or min(tree.query(positions)[0])>6:
                continue
            if any(a.occ<=0 for a in heavy):
                return {"status":"NONMETAL_CONTEXT_ZERO_OCCUPANCY","component_checks":clearance}
            elements=[a.element.name for a in heavy]
            if any((margin:=steric_margin(t,target_elements,positions,elements)) is None or margin<0 for t in probes):
                return {"status":"NONMETAL_ASSEMBLY_PROJECTION_UNRESOLVED","component_checks":clearance}
    return clearance | {"tested_anchor_placements":len(probes)}


def real_site(case, holo, candidate, obs, *, measure_neighborhood=False, review_peripheral_context=False,
              review_deep_overlap=False):
    h = gemmi.read_structure(case["source_uri"])
    c = gemmi.read_structure(candidate)
    hi = instances(h, holo["identity"]["assembly"])
    ci = instances(c, obs["assembly"])
    hk = holo["binding_instance"]
    ck = obs["instance"]
    ho, hrows = hi[hk]
    co, crows = ci[ck]
    hr = {r.label_seq: r for _, r in hrows if r.label_seq}
    cr = {r.label_seq: r for _, r in crows if r.label_seq}
    target_points = []
    target_atoms = []
    target_elements = []
    for key, _, _, _, chain, num, comp in case["identity"]["target_residue_instances"]:
        ope, rows = hi[key]
        selected = [r for a, r in rows if a == chain and str(r.seqid) == num and r.name == comp]
        assert len(selected) == 1
        target_points.extend(atoms(selected[0], ope))
        if measure_neighborhood:
            target_atoms.extend((a.altloc, ope.transform.apply(a.pos)) for a in selected[0]
                                if a.occ > 0 and not a.element.is_hydrogen)
            target_elements.extend(a.element.name for a in selected[0] if a.occ > 0 and not a.element.is_hydrogen)
    footprint = {row["holo_label_seq"]: row["candidate_label_seq"] for row in obs["mapped_site"]}
    ha = []
    ca = []
    candidate_site = []
    missing = []
    n_atoms = 0

    def names(res):
        return {a.name for a in res if a.occ > 0 and not a.element.is_hydrogen}

    def coord(r, op):
        aa = sorted([a for a in r if a.name == "CA" and a.occ > 0], key=lambda a: (-a.occ, a.altloc))
        return None if not aa else list(op.transform.apply(aa[0].pos))

    for i, j in footprint.items():
        if i not in hr or j not in cr or hr[i].name != cr[j].name or not names(hr[i]) <= names(cr[j]):
            missing.append(i)
        if j in cr:
            candidate_site.extend(atoms(cr[j], co))
        if i in hr and j in cr:
            x, y = coord(hr[i], ho), coord(cr[j], co)
            if x is not None and y is not None:
                ha.append(x)
                ca.append(y)
        if j in cr:
            n_atoms += len(names(cr[j]))
    proof = (retained_cofactor(case, holo, candidate, obs, h, c,
                               review_peripheral_context=review_peripheral_context)
             if measure_neighborhood and obs.get("readback_route")==COFACTOR else None)
    peripheral_shell = proof.get("peripheral_shell_variation") if proof else None
    rivals = []
    near = []
    projects = None
    placed = None
    if target_points and len(ha) >= 3 and all(
        np.linalg.matrix_rank(np.asarray(points) - np.mean(points, axis=0)) >= 2 for points in (ha, ca)
    ):
        # Gemmi superposition is a different implementation than the screening SVD.
        sup = gemmi.superpose_positions(
            [gemmi.Position(*v) for v in ca], [gemmi.Position(*v) for v in ha]
        )
        placed = np.array([list(sup.transform.apply(gemmi.Position(*p))) for p in target_points])
        if np.isfinite(sup.rmsd) and np.isfinite(placed).all():
            projects = cKDTree(placed)
    steric_component = any(row.get("basis") == PERIPHERAL_STERIC
                           for row in obs["decision"].get("noncompetitive_companions", ()))
    require_surface_check = steric_component or peripheral_shell is not None
    surface_check = None
    if require_surface_check and measure_neighborhood and projects is not None and sup.rmsd <= 1 and all(
            alt == chr(0) for alt, _ in target_atoms):
        surface_check = crystal_steric_clearance(c, obs, co, placed, target_elements)
        if peripheral_shell is not None:
            margin = steric_margin(placed, target_elements, peripheral_shell["candidate_atom_coordinates"],
                                   peripheral_shell["elements"])
            if margin is None or margin < 0:
                surface_check = {"separated": False, "independent_shell_margin_A": margin}
            elif surface_check is not None:
                surface_check["independent_shell_margin_A"] = round(margin, 5)
    if peripheral_shell is not None and not (surface_check or {}).get("separated"):
        proof = None
    retained = (proof["candidate"], ci[proof["candidate"]["instance"]][0].transform) if proof else None
    if surface_check and surface_check["separated"]:
        for key, (op, rows) in ci.items():
            for _, res in rows:
                if res.is_water() or (key == ck and res.entity_type == gemmi.EntityType.Polymer):
                    continue
                heavy = [a for a in res if a.occ > 0 and not a.element.is_hydrogen]
                xyz = [list(op.transform.apply(a.pos)) for a in heavy]
                if not xyz or min(projects.query(xyz)[0]) > 6:
                    continue
                margin = steric_margin(placed, target_elements, xyz, [a.element.name for a in heavy])
                if margin is None or margin < 0:
                    surface_check.update(separated=False, assembly_margin_A=margin)
                    break
            if not surface_check["separated"]:
                break
    if peripheral_shell is not None and surface_check and not surface_check["separated"]:
        proof = None
        retained = None
    tree = cKDTree(candidate_site) if candidate_site else None
    if tree:
        for key, (op, rows) in ci.items():
            if key == ck:
                continue
            for auth, res in rows:
                if res.is_water():
                    continue
                points = atoms(res, op)
                if not points:
                    continue
                ds = float(np.min(tree.query(points)[0]))
                dprobe = None if projects is None else float(np.min(projects.query(points)[0]))
                item = {
                    "instance": key,
                    "chain": auth,
                    "residue": str(res.seqid),
                    "component": res.name,
                    "distance_to_pocket_A": round(ds, 4),
                    "distance_to_placed_ligand_A": None if dprobe is None else round(dprobe, 4),
                }
                if ds <= 4:
                    near.append(item)
                retained_this = proof and (
                    key, auth, str(res.seqid), res.name) == tuple(
                    proof["candidate"][k] for k in ("instance", "author_chain", "author_seq", "component"))
                if dprobe is not None and dprobe <= 2 and not retained_this:
                    rivals.append(item)
    expanded = {}
    if measure_neighborhood:
        target_conformers, local_fits = [], []
        if projects is not None:
            alternatives = sorted({alt for alt, _ in target_atoms if alt != chr(0)}) or [chr(0)]
            positions = {}
            for alt in alternatives:
                indices = [i for i, (atom_alt, _) in enumerate(target_atoms) if atom_alt in (alt, chr(0))]
                positions[alt] = [target_atoms[i][1] for i in indices]
                probes = [tuple(sup.transform.apply(pos)) for pos in positions[alt]]
                elements = [target_elements[i] for i in indices]
                target_conformers.append((alt, probes, elements) if review_deep_overlap else (alt, probes))
            if (review_deep_overlap or obs.get("readback_route")==NONMETAL) and len(ha) >= 4:
                hca, cca = np.array(ha), np.array(ca)
                for drop in sorted({0, len(ha) // 2, len(ha) - 1}):
                    keep = np.arange(len(ha)) != drop
                    anchors = (hca[keep], cca[keep])
                    if any(np.linalg.matrix_rank(x - x.mean(axis=0)) < 2 for x in anchors):
                        continue
                    other = gemmi.superpose_positions([gemmi.Position(*p) for p in anchors[1]],
                                                      [gemmi.Position(*p) for p in anchors[0]])
                    if np.isfinite(other.rmsd) and other.rmsd <= 1.5:
                        local_fits.append({alt: [tuple(other.transform.apply(pos)) for pos in pts]
                                           for alt, pts in positions.items()})
        expanded = dict(
            neighborhood_version=NEIGHBORHOOD_VERSION,
            candidate_neighborhood=candidate_neighborhood(
                c, obs, co, target_conformers,
                sup.rmsd if projects is not None else None, retained=retained, additional_fits=local_fits,
            ),
            holo_neighborhood=holo_neighborhood(
                case["source_uri"], holo["source_sha256"], int(holo["identity"]["model_scope"][0]), hk.split(".", 1)[1], flatten(ho.transform),
                tuple(tuple(point) for point in target_points),
                tuple((key.split(".", 1)[1], flatten(op.transform)) for key, (op, _) in hi.items()),
            ),
        )
    if require_surface_check:
        expanded["peripheral_surface_readback"] = surface_check
    if obs.get("readback_route") == NONMETAL:
        expanded["nonmetal_readback"] = (complete_nonmetal_assessment(candidate,obs,c,ci,co,hr,cr,ho,
            target_atoms,target_elements,footprint) if measure_neighborhood and projects is not None
            else {"status":"NONMETAL_CONFORMER_PROJECTION_UNRESOLVED"})
    complete_projection = False
    if obs.get("readback_route") == CONFORMERS and measure_neighborhood:
        from apo_c_complete_site import single_receptor_conformer_clearance

        hb = gemmi.cif.read(case["source_uri"]).sole_block()
        cb = gemmi.cif.read(candidate).sole_block()
        clearance = single_receptor_conformer_clearance(case, hb, h, cb, c, obs)
        expanded["complete_conformer_readback"] = clearance
        if (projects is None and expanded["candidate_neighborhood"]["status"] == "UNMEASURED"
                and clearance["status"] == "NO_COMPETING_NEIGHBORHOOD_OBSERVED"):
            expanded["candidate_neighborhood"] = clearance["crystal"]
            complete_projection = True
    if obs.get("readback_route") == COFACTOR:
        expanded["retained_cofactor"] = proof
    elif obs.get("readback_route") == MIXED:
        clearance = readback_clearance(obs["decision"], {"nonwater_near_pocket":near,
                                        "local_ca_rmsd_independent_A":None if projects is None else sup.rmsd})
        clearance["observed_component_atoms_complete"] = mixed_components_complete(candidate, obs)
        expanded["mixed_component_clearance"] = clearance
    return dict(
        **expanded,
        missing_or_different=missing,
        mapped=len(footprint),
        atom_names_observed=n_atoms,
        nonwater_near_pocket=near,
        projected_ligand_clashes=rivals,
        target_projection=("UNLOCATABLE" if projects is None and not complete_projection else
                           "MEASURED_OVERLAP" if rivals else "MEASURED_NO_OVERLAP"),
        local_ca_rmsd_independent_A=None if projects is None else sup.rmsd,
    )


def audit_asset(source, metadata, assembly, model, asset, links=()):
    rec = audit_delivery_assembly(source, metadata, assembly, model, asset, links,
                                  require_first_model=True)
    keys = [
        "source_identity_revision_and_hash_ok",
        "output_model_matches",
        "atom_ids_and_altloc_ok",
        "coordinates_ok",
        "occupancy_ok",
        "applicable_connection_endpoints_ok",
        "hash_ok",
    ]
    if not all(rec[k] for k in keys):
        raise ValueError(f"assembly export differs from fixed original: {rec}")
    return rec


def independent_domain(holo, holo_path, candidate_path, proof):
    """Read deposited ranges independently from the source mmCIF category."""

    def spans(block, accession, author):
        cat = block.get_mmcif_category("_struct_ref_seq.")
        out = []
        for i, pdb_acc in enumerate(cat["pdbx_db_accession"]):
            if pdb_acc != accession or author not in [
                s.strip() for s in cat["pdbx_strand_id"][i].split(",")
            ]:
                continue
            out.append(
                tuple(
                    int(cat[k][i])
                    for k in ("seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end")
                )
            )
        return out

    hb = gemmi.cif.read(str(holo_path)).sole_block()
    cb = gemmi.cif.read(str(candidate_path)).sole_block()
    canonical = proof["accession"]
    site = []
    for row in holo["site_residues"]:
        n = row["label_seq"]
        found = {
            k + n - i
            for i, j, k, l in spans(hb, canonical, row["author_chain"])
            if i <= n <= j and j - i == l - k
        }
        if len(found) != 1:
            raise ValueError("ambiguous Holo reference position")
        site.extend(found)
    if set(site) != set(proof["holo_site_uniprot"]):
        raise ValueError("Holo domain mismatch")
    structure = gemmi.make_structure_from_block(cb)
    for chain in proof["candidate_chains"]:
        deposited = spans(cb, canonical, chain["author_chain"])
        if {tuple(s) for s in chain["reference_segments"]} != set(deposited):
            raise ValueError("reference spans differ")
        entity = structure.get_entity(chain["entity"])
        positions = {n for i, j, k, l in deposited if j - i == l - k for n in range(i, j + 1)}
        sequence_positions = set(range(1, len(entity.full_sequence) + 1))
        if sequence_positions - positions != set(chain["expression_tag_or_initiator_positions"]):
            raise ValueError("incomplete reference coverage")
        if any(k <= n <= l for i, j, k, l in deposited for n in site):
            raise ValueError("candidate contains a pocket position")
    return {
        "matches": True,
        "holo_position_count": len(site),
        "candidate_chains_checked": len(proof["candidate_chains"]),
    }


def store_pair_evidence(path, evidence):
    if path.suffix != ".gz":
        durable_json(path, evidence)
        return
    data = json.dumps(evidence, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf8")
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".evidence-") as directory:
        temp = Path(directory) / path.name
        with temp.open("wb") as stream:
            stream.write(gzip.compress(data, compresslevel=1, mtime=0))
            stream.flush()
            os.fsync(stream.fileno())
        if gzip.decompress(temp.read_bytes()) != data:
            raise ValueError("compressed candidate evidence differs on readback")
        os.replace(temp, path)
        if os.name == "posix":
            sync_path(path.parent)


def _native_receipt(root, sid, p):
    site = site_path(root, sid)
    folder, pth = site / "deliveries", site / "screen" / p
    folder.mkdir(parents=True, exist_ok=True)
    checked = folder / (p + ".verified.json")
    fingerprint = sha(pth / "screen.json")
    policy = current_decisions(root)
    cfg = read_json(root / "run.json")
    flags = ("review_native_ends", "review_peripheral_context", "review_deep_overlap", "review_site_variants",
             "review_candidate_conformers", "review_three_anchor_neighbor")
    manifest = root / "site_inputs.json"
    frozen = read_json(manifest) if manifest.is_file() else {}
    if any(frozen.get(k, False) != cfg.get(k, False) for k in flags):
        raise ValueError("frozen review profile changed; screen into a new run")
    if any(cfg.get(k) for k in flags):
        if any(frozen.get(k) != cfg.get(k) for k in ("component_route", "use_decisions")):
            raise ValueError("component route or use evidence does not match frozen screening")
        fingerprints = frozen["code_sha256"]
        modules = ("verify_apo_c_coordinate_screen", "apo_c_use_decisions", "apo_c_site_guard",
                   "apo_c_component_routes", "apo_c_pair", "apo_c_science")
        if cfg.get("review_three_anchor_neighbor"):
            modules += ("apo_c_copy_route",)
        if cfg.get("review_candidate_conformers"):
            modules += ("apo_c_complete_site", "apo_c_complex_pilot", "apo_c_target_scope",
                        "apo_c_chain_equivalence", "apo_c_local_alignment")
        for module in modules:
            if fingerprints.get(module) != sha(Path(__file__).with_name(module + ".py")):
                raise ValueError("frozen readback program changed; screen into a new run")
    routing = cfg.get("route_complete_nearby_copies") or cfg.get("component_route") or cfg.get("review_candidate_conformers")
    if routing and not policy.neighborhood_required:
        raise ValueError("copy route requires the registered neighborhood use qualification")
    first_verified = None
    if checked.is_file():
        prior = read_json(checked)
        if prior["system_id"] != sid or prior["pdb"] != p:
            raise ValueError("pair receipt belongs to another site")
        references = set()
        for record in prior['records']:
            if 'holo_system' in record:
                references.update((record['holo_original'], record['holo_system']['path'],
                                   record['holo_source_mapping']['path']))
                if complete := record['holo_assembly']:
                    references.add(complete['path'])
        for path, checksum in prior["file_sha256"].items():
            if path in references:
                check_reference_file(path, checksum)
            elif sha(Path(path)) != checksum:
                raise ValueError(f"verified file changed: {path}")
        if prior["screen_sha256"] == fingerprint:
            return prior
        first_verified = prior["verified_utc"]
    case, holo, prepared = prepare(root, sid)
    h = case["pdb"]
    records, audits, assets = [], [], {}
    if not (folder / "holo.json").exists():
        durable_json(folder / "holo.json", holo)
    result = read_json(pth / "screen.json")
    if result["system_id"] != sid:
        raise ValueError("candidate decision belongs to another site")
    evidence = read_screen_evidence(pth, result)
    started = time.time()
    clock = time.monotonic()
    outcome = 'error'
    try:
        reference, holo_audit = resolve_holo_reference(read_json(root / 'run.json')['catalog'], case, holo)
        outcome = 'verified'
    except HoloReferenceFileError as error:
        outcome = error.reason
        raise
    finally:
        previous = folder / (p + '.holo-reference-timing.json')
        timings = read_json(previous) if previous.is_file() else []
        timings.append(dict(system_id=sid, pdb=p, started_epoch=started, finished_epoch=time.time(),
                            elapsed_seconds=time.monotonic()-clock, outcome=outcome))
        durable_json(previous, timings)
    assets[holo_audit['path']] = holo_audit
    # A recheck can add an observed copy. Stage its evidence separately so an
    # interruption cannot invalidate the evidence of an already published pair.
    evidence_name = p + (f".{fingerprint}.evidence.json" if first_verified else ".evidence.json")
    asset_record = folder / evidence_name
    if cfg.get("compress_screen_evidence") and not asset_record.exists():
        asset_record = folder / (evidence_name + ".gz")
    if asset_record.is_file() and read_json(asset_record).get("screen_sha256") == fingerprint:
        evidence["materialized_assemblies"] = read_json(asset_record)["materialized_assemblies"]
    else:
        assembly_options = {}
        if cache := cfg.get("ordinary_assembly_cache"):
            assembly_options = {"assembly_cache": cache, "compress_assembly": cfg.get("gzip_assemblies", False)}
        evidence["materialized_assemblies"] = auto.materialize_candidate(
            evidence, p, folder, 0, include_routed=routing, **assembly_options)
    evidence["screen_sha256"] = fingerprint
    store_pair_evidence(asset_record, evidence)
    row = {"pdb": p, "evidence_path": str(asset_record)}
    delivered = auto.deliver_observations(case, holo, prepared, [row], folder, holo_reference=reference, include_routed=routing)
    if len(delivered) != len(result["copies"]):
        raise ValueError("accepted copy omitted")
    for v in delivered:
        obs = v["apo_observation"]
        cp = next(
            c
            for c in result["copies"]
            if c["assembly"] == obs["assembly"] and c["instance"] == obs["instance"]
        )
        v.update(
            geometry=cp["geometry"],
            construct=cp["construct"],
            resolution_A=cp["resolution_A"],
            R_free=cp["R_free"],
            scope="fixed experimental assembly/model/receptor copy, specified target site",
        )
        v["author_annotation"] = result["author_annotation"]
        records.append(v)
        original, asset = v['apo_original'], v['apo_assembly']
        if asset['path'] not in assets:
            assets[asset['path']] = audit_asset(original['path'], original | {'pdb': p},
                                                obs['assembly'], obs['model'], asset)
        e, o = next(
            (entity, raw)
            for entity in evidence["entities"]
            for raw in entity["assembly_observations"]
            if raw.get("instance") == obs["instance"] and raw["assembly"] == obs["assembly"]
        )
        v['construct_comparison'] = o['decision']['construct_comparison']
        v['site_observation'] = o['decision']['site_observation']
        if v['construct_comparison']['status']=="DEPOSITED_VARIANT_WITH_OBSERVED_SITE_SUPPORT":
            from apo_c_science import compare_deposited_site_variant
            hb,hs=prepared[:2]
            cb=gemmi.cif.read(original['path']).sole_block()
            cs=gemmi.make_structure_from_block(cb)
            base=dict(v['construct_comparison'],status="UNRESOLVED")
            if compare_deposited_site_variant(holo,hb,cb,hs,cs,e,o,base)!=v['construct_comparison']:
                raise DeliveryGeometryRejected(f"site variant scope differs on readback: {h} {p}")
        if e['sequence_alignment'].get('native_end_evidence'):
            if not verify_native_end_reconciliation(case, holo, original['path'], e, o):
                raise DeliveryGeometryRejected(f'deposited termini differ on readback: {h} {p}')
        route = query(root, sid)
        if "entity_route_basis" in route:
            block = gemmi.cif.read(original["path"]).sole_block()
            if str(cp["entity"])!=str(e["entity_id"]) or (o["label_asym"],str(e["entity_id"])) not in {
                    tuple(row) for row in block.find("_struct_asym.",["id","entity_id"])}:
                raise DeliveryGeometryRejected("frozen entity route refers to a different physical chain")
            proof, current_route = routed_entity_proof(root,route,holo,prepared,block,p,e,o,cached_only=True)
            if (current_route != cp.get("entity_identity_route") or current_route != o.get("entity_identity_route")
                    or proof != o.get("deposited_identity_proof")
                    or ("accession" not in current_route["bases"] and not proof)):
                raise DeliveryGeometryRejected("frozen entity identity evidence differs on original readback")
            v["entity_identity_route"] = current_route
        if o.get('deposited_identity_proof'):
            if not readback_construct(case, holo, v['apo_original']['path'], o, o['deposited_identity_proof'], run=root):
                raise DeliveryGeometryRejected(f'construct identity differs on readback: {h} {p}')
            v['deposited_identity_proof'] = o['deposited_identity_proof']
            v['query_accession'] = query(root, sid)['accession']
        qc = check_observation(case, holo, evidence, e, o)
        extra = real_site(case, holo, v["apo_original"]["path"], o,
                          measure_neighborhood=policy.neighborhood_required,
                          review_peripheral_context=cfg.get("review_peripheral_context", False),
                          review_deep_overlap=cfg.get("review_deep_overlap", False))
        if "peripheral_surface_readback" in extra:
            v["peripheral_surface_check_required"] = True
        if routed := o.get("readback_route"):
            v["readback_route"] = routed
            if routed == ROUTE:
                extra["copy_route_clearance"] = readback_clearance(o["decision"], extra)
            if routed == COFACTOR:
                v["retained_cofactor"] = extra["retained_cofactor"]
            if routed == MIXED:
                v["mixed_component_clearance"] = extra["mixed_component_clearance"]
        measured = extra["local_ca_rmsd_independent_A"]
        saved = cp["geometry"].get("pocket_after_pocket_fit_A")
        # An unlocatable copy still has native observations. The current-use
        # policy filters it independently of measurable copies of this pair.
        same_measure = measured is None or (saved is not None and abs(measured - saved) < 0.0002)
        checks_ok = (
            all(
                qc[k]
                for k in (
                    "holo_site_matches_source",
                    "candidate_site_observed_count_matches",
                    "candidate_contact_set_and_distances_match",
                )
            )
            and not extra["missing_or_different"]
            and (routing or not extra["projected_ligand_clashes"])
            and same_measure
        )
        if not checks_ok:
            raise DeliveryGeometryRejected(f"geometry cross-check failed: {h} {p} {qc} {extra}")
        audits.append(dict(holo=h, pdb=p, pass_all=checks_ok, **qc, **extra))
    hashes = {f: sha(Path(f)) for f in (*assets, str(asset_record))}
    hashes[reference['holo_original']] = holo['source_sha256']
    locator = reference['holo_source_mapping']
    hashes[locator['path']] = locator['sha256']
    if whole := reference['holo_assembly']:
        hashes[whole['path']] = whole['qc']['sha256']
    for v in records:
        original = v['apo_original']
        hashes[original['path']] = original['sha256']
    receipt = dict(system_id=sid, pdb=p, screen_sha256=fingerprint, records=records, audits=audits,
                   assets=assets, file_sha256=hashes, verified_utc=first_verified or now())
    durable_json(checked, receipt, compact=True)
    return receipt


def deliver_pair(root, sid, p):
    current_decisions(root)
    raw = _native_receipt(root, sid, p)
    return current_decisions(root).receipt(raw)


def audit_run(root, controls, *, require_use_policy=False):
    decisions = current_decisions(root, required=require_use_policy)
    rank = read_json(root / "site_ranking.json")
    all_deliveries, site_entries, audits, challenge = [], [], [], []
    vetoes = []
    samples = read_json(root / "sample.json")
    pdbs = [entry["case"]["pdb"] for entry in samples]
    if any(not c.get("system_id") and pdbs.count(c["holo"]) != 1 for c in controls):
        raise ValueError("ambiguous control: supply its System ID")
    t, cpu, start = time.monotonic(), time.process_time(), now()
    assets = {}
    for entry in samples:
        sid = entry["case"]["id"]
        case, holo, prepared = prepare(root, sid)
        h = case["pdb"]
        folder = site_path(root, sid) / "deliveries"
        durable_json(folder / "holo.json", holo)
        records = []
        accepted = []
        for spec in rank[sid]:
            p = spec["pdb"]
            pair = publish_pair(root, sid, p, _native_receipt)
            if pair is None:
                current_decisions(root, expected=decisions.binding, required=require_use_policy)
                vetoes.append([sid, p])
                continue
            accepted.append((spec, pair))
            audits.extend(pair["audits"])
            assets.update(pair["assets"])
            site_entries.append([sid, p])
            all_deliveries.append([h if pdbs.count(h) == 1 else sid, p])
        config = read_json(root / "run.json")
        if config.get("route_complete_nearby_copies") or config.get("component_route"):
            from apo_c_coordinate_screen import order_key

            def final_key(item):
                spec, receipt = item
                screen = read_json(site_path(root, sid) / "screen" / spec["pdb"] / "screen.json")
                fields = ("assembly", "model", "instance")
                copies = {tuple(row[k] for k in fields): row for row in screen["copies"]}
                keys = [tuple(row["apo_observation"][k] for k in fields) for row in receipt["records"]]
                return min((int(bool(copies[key].get("readback_route"))), *order_key(copies[key]))
                           for key in keys)

            ordered = sorted(accepted, key=lambda item: (final_key(item), item[0]["pdb"]))
            accepted = []
            previous = None
            for number, (spec, receipt) in enumerate(ordered, 1):
                key = final_key((spec, receipt))
                if key != previous:
                    final_rank = number
                    previous = key
                accepted.append((dict(spec, rank=final_rank), receipt))
        # A geometry veto in offline mode can remove a member of a rank tie.
        ties = {}
        for spec, _ in accepted:
            ties[spec['rank']] = ties.get(spec['rank'], 0) + 1
        ranks = {}
        for spec, pair in accepted:
            rank_no = ranks.setdefault(spec['rank'], 1 + sum(n for k, n in ties.items() if k < spec['rank']))
            records.extend(dict(v, rank=rank_no, tied_entries=ties[spec['rank']]) for v in pair['records'])
        current_decisions(root, expected=decisions.binding, required=require_use_policy)
        durable_json(folder / "pairs.json", records)
        for control in (c for c in controls if c.get("system_id") == sid or (not c.get("system_id") and c["holo"] == h)):
            p, expected = control["pdb"], control["expected"]
            path = site_path(root, sid) / "screen" / p
            res = read_json(path / "screen.json")
            if res["status"] == "EXCLUDE_DOMAIN" and expected == "EXCLUDE":
                proof = read_json(path / "domain.json")
                src = read_json(root / "resolved_sources.json" if (root / "resolved_sources.json").exists() else root / "sources.json")[p]["source"][0]
                challenge.append(
                    dict(
                        holo=h,
                        pdb=p,
                        status=res["status"],
                        independent=independent_domain(holo, case["source_uri"], src, proof),
                    )
                )
                continue
            ev = read_screen_evidence(path, res)
            obs = ev["entities"][0]["assembly_observations"][0]
            extra = real_site(case, holo, ev["candidate_source"]["path"], obs)
            qc = check_observation(case, holo, ev, ev["entities"][0], obs)
            if res["status"] != expected or not all(
                qc[k]
                for k in (
                    "holo_site_matches_source",
                    "candidate_site_observed_count_matches",
                    "candidate_contact_set_and_distances_match",
                )
            ):
                raise ValueError("control changed")
            if expected == "REVIEW" and not extra["missing_or_different"]:
                raise ValueError("unobserved control has complete site")
            if expected == "EXCLUDE" and not (
                extra["projected_ligand_clashes"]
                or any(
                    x["component"] == holo["target_members"][0]["component"]
                    for x in extra["nonwater_near_pocket"]
                )
            ):
                raise ValueError("target occupancy control not reproduced")
            challenge.append(dict(holo=h, pdb=p, status=expected, geometry=extra, independent=qc))
    if vetoes:
        from collections import Counter
        rank_sites(root, samples, Counter(pdbs), online=True)
    current_decisions(root, expected=decisions.binding, required=require_use_policy)
    durable_json(
        root / "delivery_audit.json",
        dict(
            start=start,
            finish=now(),
            seconds=time.monotonic() - t,
            cpu_s=time.process_time() - cpu,
            entries=all_deliveries,
            site_entries=site_entries,
            copies=audits,
            assembly_assets=list(assets.values()),
            controls=challenge,
            use_evidence_binding=decisions.binding,
            readback_vetoes=sorted((v['system_id'], v['pdb']) for v in
                                  (read_json(p) for p in root.glob('by_site/*/deliveries/*.rejected.json'))),
            pending_technical_deliveries=[read_json(p) for p in
                                          sorted(root.glob('by_site/*/deliveries/*.technical.json'))],
        ),
    )
    print("VERIFIED", len(all_deliveries), len(audits), len(assets), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--controls", type=Path, help="Independent controls used only after screening")
    parser.add_argument("--require-use-policy", action="store_true",
                        help="require the same registered decision artifact as screening")
    args = parser.parse_args()
    root = args.run.resolve()
    with writer_lock(root / ".site-writer.lock"):
        try:
            audit_run(root, read_json(args.controls) if args.controls else [],
                      require_use_policy=args.require_use_policy)
        except UsePolicyError as error:
            gap = dict(error.as_receipt(), updated_utc=now())
            durable_json(root / "use_policy.technical.json", gap)
            parser.exit(2, json.dumps(gap) + "\n")
        (root / "use_policy.technical.json").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
