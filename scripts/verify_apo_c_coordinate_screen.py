"""Export each accepted assembly and validate the actual pocket and coordinates."""

import argparse
import json
import time
from pathlib import Path

import apo_c_autopilot as auto
import gemmi
import numpy as np
from apo_c_coordinate_screen import prepare, rank_sites
from apo_c_site_fetch import DeliveryGeometryRejected, publish_pair
from apo_c_pilot import now, open_catalog, read_json, sha
from apo_c_site_run import query, site_path, writer_lock
from holo_archive_runtime import durable_json
from scipy.spatial import cKDTree
from verify_apo_c_autopilot import (
    atoms,
    audit_delivery_assembly,
    check_observation,
    instances,
)



def readback_construct(case, holo, candidate_path, observation, proof):
    import hashlib
    from apo_c_pair import reference_positions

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


def real_site(case, holo, candidate, obs):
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
    for key, _, _, _, chain, num, comp in case["identity"]["target_residue_instances"]:
        ope, rows = hi[key]
        selected = [r for a, r in rows if a == chain and str(r.seqid) == num and r.name == comp]
        assert len(selected) == 1
        target_points.extend(atoms(selected[0], ope))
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
    rivals = []
    near = []
    projects = None
    if len(ha) >= 3 and np.linalg.matrix_rank(np.asarray(ha) - np.mean(ha, axis=0)) >= 2:
        # Gemmi superposition is a different implementation than the screening SVD.
        sup = gemmi.superpose_positions(
            [gemmi.Position(*v) for v in ca], [gemmi.Position(*v) for v in ha]
        )
        projects = cKDTree(
            np.array([list(sup.transform.apply(gemmi.Position(*p))) for p in target_points])
        )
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
                if dprobe is not None and dprobe <= 2:
                    rivals.append(item)
    return dict(
        missing_or_different=missing,
        mapped=len(footprint),
        atom_names_observed=n_atoms,
        nonwater_near_pocket=near,
        projected_ligand_clashes=rivals,
        local_ca_rmsd_independent_A=None if projects is None else sup.rmsd,
    )


def audit_asset(source, metadata, assembly, model, asset, links=(), *, source_chain_names=False):
    rec = audit_delivery_assembly(source, metadata, assembly, model, asset, links,
                                  source_chain_names=source_chain_names)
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


def sealed_holo_asset(catalog, case, holo):
    """Resolve a sealed system whose deposited coordinates cover the full Assembly."""
    with open_catalog(Path(catalog)) as db:
        row = db.execute("SELECT error_message FROM run_item WHERE object_id=? AND stage='STRUCTURE_OBSERVATION' "
                         "AND output_uri IS NOT NULL ORDER BY updated_at DESC,run_id DESC LIMIT 1",
                         (case['id'],)).fetchone()
    if row is None:
        raise ValueError('Holo System ID is absent from the sealed catalog')
    record = json.loads(row[0])
    identity = case['identity']
    if record['identity'] != identity or not all(
        record['qc'].get(k) == 'PASS' for k in
        ('coordinate_identity', 'experimental_fidelity', 'topology', 'partner_scope_qc')
    ):
        raise ValueError('sealed Holo identity or structure QC differs')
    asset = record['files']['system_cif']
    mapping_ref = record['files']['source_mapping']
    mapping_path = Path(mapping_ref['path'])
    if asset['path'] != case['system_uri'] or sha(mapping_path) != mapping_ref['sha256']:
        raise ValueError('sealed Holo asset or source mapping differs')
    mapping = read_json(mapping_path)
    artifact = mapping['artifact']
    if (any(mapping[k] != identity[k] for k in ('pdb_id', 'revision', 'source_sha256', 'assembly'))
            or mapping['source_model'] != holo['model'] or artifact['model_ids'] != identity['model_scope']
            or artifact['altloc_policy'] != identity['altloc_scope'] or artifact['sha256'] != asset['sha256']
            or mapping['partner_member_identities'] != identity['target_residue_instances']
            or sorted(mapping['binding_protein_instances']) != sorted(x[0] for x in identity['binding_instances'])
            or artifact.get('output_instances')):
        raise ValueError('sealed Holo source mapping does not match the requested untransformed assembly')
    return {'path': asset['path'], 'qc': {'sha256': asset['sha256']}, 'source_mapping': mapping_ref}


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


def deliver_pair(root, sid, p, *, reuse_sealed_holo=False):
    site = site_path(root, sid)
    folder, pth = site / "deliveries", site / "screen" / p
    folder.mkdir(parents=True, exist_ok=True)
    checked = folder / (p + ".verified.json")
    fingerprint = sha(pth / "screen.json")
    first_verified = None
    if checked.is_file():
        prior = read_json(checked)
        if prior["system_id"] != sid or prior["pdb"] != p:
            raise ValueError("pair receipt belongs to another site")
        if prior.get('reuse_sealed_holo', False) != reuse_sealed_holo:
            raise ValueError('use a separate delivery directory for the sealed Holo comparison')
        for path, checksum in prior["file_sha256"].items():
            if sha(Path(path)) != checksum:
                raise ValueError(f"verified file changed: {path}")
        if prior["screen_sha256"] == fingerprint:
            return prior
        first_verified = prior["verified_utc"]
    case, holo, prepared = prepare(root, sid)
    h = case["pdb"]
    records, audits, assets = [], [], {}
    if not (folder / "holo.json").exists():
        durable_json(folder / "holo.json", holo)
    if read_json(pth / "screen.json")["system_id"] != sid:
        raise ValueError("candidate decision belongs to another site")
    evidence = read_json(pth / "evidence.json")
    result = read_json(pth / "screen.json")
    # A recheck can add an observed copy. Stage its evidence separately so an
    # interruption cannot invalidate the evidence of an already published pair.
    evidence_name = p + (f".{fingerprint}.evidence.json" if first_verified else ".evidence.json")
    asset_record = folder / evidence_name
    if asset_record.is_file() and read_json(asset_record).get("screen_sha256") == fingerprint:
        evidence["materialized_assemblies"] = read_json(asset_record)["materialized_assemblies"]
    else:
        evidence["materialized_assemblies"] = auto.materialize_candidate(evidence, p, folder, 0)
    evidence["screen_sha256"] = fingerprint
    durable_json(asset_record, evidence)
    row = {"pdb": p, "evidence_path": str(asset_record)}
    sealed = sealed_holo_asset(read_json(root / 'run.json')['catalog'], case, holo) if reuse_sealed_holo else None
    delivered = auto.deliver_observations(case, holo, prepared, [row], folder, verified_holo_asset=sealed)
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
        checks = [
            (
                v["apo_original"]["path"],
                v["apo_original"] | {"pdb": p},
                obs["assembly"],
                obs["model"],
                v["apo_assembly"],
                [],
            ),
            (
                v["holo_original"],
                {
                    "pdb": h,
                    "revision": holo["source_revision"],
                    "sha256": holo["source_sha256"],
                },
                holo["identity"]["assembly"],
                holo["model"],
                v["holo_assembly"],
                [c["id"] for c in holo["target_connections"]],
            ),
        ]
        for src, md, asm, m, asset, links in checks:
            if asset["path"] not in assets:
                assets[asset["path"]] = audit_asset(src, md, asm, m, asset, links,
                                                   source_chain_names=asset is sealed)
        e, o = next(
            (entity, raw)
            for entity in evidence["entities"]
            for raw in entity["assembly_observations"]
            if raw.get("instance") == obs["instance"] and raw["assembly"] == obs["assembly"]
        )
        v['construct_comparison'] = o['decision']['construct_comparison']
        v['site_observation'] = o['decision']['site_observation']
        if o.get('deposited_identity_proof'):
            if not readback_construct(case, holo, v['apo_original']['path'], o, o['deposited_identity_proof']):
                raise DeliveryGeometryRejected(f'construct identity differs on readback: {h} {p}')
            v['deposited_identity_proof'] = o['deposited_identity_proof']
            v['query_accession'] = query(root, sid)['accession']
        qc = check_observation(case, holo, evidence, e, o)
        extra = real_site(case, holo, v["apo_original"]["path"], o)
        measured = extra["local_ca_rmsd_independent_A"]
        saved = cp["geometry"].get("pocket_after_pocket_fit_A")
        same_measure = (measured is None and saved is None) or (
            measured is not None and saved is not None and abs(measured - saved) < 0.0002
        )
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
            and not extra["projected_ligand_clashes"]
            and same_measure
        )
        if not checks_ok:
            raise DeliveryGeometryRejected(f"geometry cross-check failed: {h} {p} {qc} {extra}")
        audits.append(dict(holo=h, pdb=p, pass_all=checks_ok, **qc, **extra))
    receipt = dict(system_id=sid, pdb=p, screen_sha256=fingerprint, records=records, audits=audits,
                   assets=assets, file_sha256={f: sha(Path(f)) for f in (*assets, str(asset_record))},
                   verified_utc=first_verified or now())
    if sealed:
        receipt['reuse_sealed_holo'] = True
        locator = sealed['source_mapping']
        receipt['file_sha256'][locator['path']] = locator['sha256']
    durable_json(checked, receipt)
    return receipt


def audit_run(root, controls):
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
            pair = publish_pair(root, sid, p, deliver_pair)
            if pair is None:
                vetoes.append([sid, p])
                continue
            accepted.append((spec, pair))
            audits.extend(pair["audits"])
            assets.update(pair["assets"])
            site_entries.append([sid, p])
            all_deliveries.append([h if pdbs.count(h) == 1 else sid, p])
        # A geometry veto in offline mode can remove a member of a rank tie.
        ties = {}
        for spec, _ in accepted:
            ties[spec['rank']] = ties.get(spec['rank'], 0) + 1
        ranks = {}
        for spec, pair in accepted:
            rank_no = ranks.setdefault(spec['rank'], 1 + sum(n for k, n in ties.items() if k < spec['rank']))
            records.extend(dict(v, rank=rank_no, tied_entries=ties[spec['rank']]) for v in pair['records'])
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
            ev = read_json(path / "evidence.json")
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
            readback_vetoes=sorted((v['system_id'], v['pdb']) for v in
                                  (read_json(p) for p in root.glob('by_site/*/deliveries/*.rejected.json'))),
        ),
    )
    print("VERIFIED", len(all_deliveries), len(audits), len(assets), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--controls", type=Path, help="Independent controls used only after screening")
    args = parser.parse_args()
    root = args.run.resolve()
    with writer_lock(root / ".site-writer.lock"):
        audit_run(root, read_json(args.controls) if args.controls else [])


if __name__ == "__main__":
    main()
