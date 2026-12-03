"""Measure and publish complete fixed-assembly Apo observations."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_autopilot import read_holo_role
from apo_c_complex_pilot import holo_view, inspect_observation, open_original
from apo_c_discovery_routes import site_mapping_segments
from apo_c_holo_reference import check_reference_file, resolve_holo_reference
from apo_c_pair import align_coordinates, ca, sequence_map, write_assembly
from apo_c_pilot import now, read_json, rcsb, sha, uniprot_mappings
from apo_c_science import compare_construct, compare_deposited_site_variant, complete_altlocs
from apo_c_site_fetch import DeliveryGeometryRejected, publish_pair
from apo_c_site_guard import (
    NEIGHBORHOOD_VERSION, candidate_neighborhood, steric_margin,
)
from apo_c_site_run import digest, outside_xray_scope, site_path, writer_lock
from apo_c_triplet_regression import positive_heavy, residue_index
from apo_c_use_decisions import current_decisions, live_index
from holo_archive_runtime import durable_json
from holo_source_mapping import assembly_instances


SCOPE = "complete_target_and_required_copies_v1"
EMPTY = "NO_COMPETING_NEIGHBORHOOD_OBSERVED"
HOLD = "NEIGHBORHOOD_OVERLAP_UNRESOLVED"
OUT = "OBSERVED_COMPETING_NEIGHBORHOOD"


@lru_cache(maxsize=16)
def holo_case(root, sid):
    inputs = read_json(root/"complete_holo_inputs.json")
    case = inputs[sid]
    hi = case["identity"]
    block, structure, _ = open_original(case["source_uri"], hi["pdb_id"], hi["revision"], hi["source_sha256"])
    if hi["model_scope"] != [structure[0].num]:
        raise ValueError("Holo first model differs from the complete-system identity")
    view = holo_view(block, structure, structure[0], hi)
    return case, block, structure, view


def discover_complete(root, sid):
    """Search each independently anchored required chain, then intersect entry IDs."""
    case, block, _, view = holo_case(root, sid)
    mapping, receipt = uniprot_mappings(root, case["identity"]["pdb_id"])
    anchors, gaps = {}, []
    for copy,label,_ in case["identity"]["binding_instances"]:
        auth_entity = {(str(a), str(r.entity_id)) for a,r in view[0][copy][2]
                       if r.entity_type==gemmi.EntityType.Polymer}
        if len(auth_entity)!=1 or view[1][copy] is None:
            gaps.append({"copy":copy,"reason":"deposited chain identity is ambiguous"})
            continue
        author, entity = auth_entity.pop()
        accession = view[1][copy][0]
        wanted = {n for k,n in view[5] if k==copy}
        segments = mapping.get(accession,{}).get("mappings",())
        register = site_mapping_segments(segments,label,entity,author,wanted)
        deposited = view[1][copy][3]
        basis = "compatible_segmented_sifts"
        if register is None:
            partial = {r:deposited[r] for r in wanted if r in deposited}
            aligned = [partial[r] for r in sorted(partial)]
            distinct = len(set(aligned))==len(aligned) and sorted(aligned)==aligned
            covering = [row for row in segments if row.get("struct_asym_id")==label
                        and row.get("chain_id")==author and str(row.get("entity_id"))==entity]
            conflict = any(
                site_mapping_segments(covering,label,entity,author,{n}) != {n:partial.get(n)}
                for n in wanted if any(isinstance(row["start"]["residue_number"],int)
                    and isinstance(row["end"]["residue_number"],int)
                    and row["start"]["residue_number"]<=n<=row["end"]["residue_number"] for row in covering))
            if wanted and partial.keys()==wanted and distinct and not conflict:
                register = partial
                basis = "fixed_deposited_unique_observed_side"
            else:
                gaps.append({"copy":copy,"reason":"SIFTS/deposited evidence does not resolve every observed side position"})
                continue
        elif any(p in deposited and deposited[p]!=n for p,n in register.items()):
            gaps.append({"copy":copy,"reason":"deposited reference and SIFTS disagree"})
            continue
        anchors[copy]={"accession":accession,"site":sorted(register.items()),"basis":basis}
    entries={}
    queries=[]
    if not gaps:
        per_accession=[]
        for accession in sorted({x["accession"] for x in anchors.values()}):
            query=rcsb(root,accession)
            queries.append({k:v for k,v in query.items() if k!="hits"})
            group={}
            for h in query["hits"]:
                ident=h["identifier"].upper()
                pdb=ident.split("_")[0]
                if pdb!=case["pdb"]:
                    group.setdefault(pdb,[]).append(ident)
            per_accession.append(group)
        entries={p:sorted({x for g in per_accession for x in g[p]})
                 for p in sorted(set.intersection(*(set(g) for g in per_accession)))}
    return dict(entities=entries,required_chain_register=anchors,required_chain_gaps=gaps,
                queries=queries,sifts_receipt=receipt,
                status="REQUIRED_CHAIN_MAPPING_UNRESOLVED" if gaps else
                "HAS_JOINT_CANDIDATES" if entries else "ZERO_JOINT_CANDIDATES")


def footprint_anchors(hi, ci, observation):
    arrays = [], []
    for row in observation["site_residues"]:
        hk, ck = row["holo_instance"], row["candidate_instance"]
        i, j = row["holo_label_seq"], row["candidate_label_seq"]
        h = residue_index(hi[hk][2]).get(i)
        c = residue_index(ci[ck][2]).get(j)
        if h is None or c is None:
            return None
        hp, cp = ca(h[1],hi[hk][0]),ca(c[1],ci[ck][0])
        if hp is None or cp is None:
            return None
        arrays[0].append(hp)
        arrays[1].append(cp)
    h,c=map(np.asarray, arrays)
    if len(h)<3 or min(np.linalg.matrix_rank(a-a.mean(axis=0)) for a in (h,c))<2:
        return None
    return h,c


def placements(points, h, c, independent):
    if independent:
        fit = gemmi.superpose_positions([gemmi.Position(*p) for p in c],[gemmi.Position(*p) for p in h])
        full = np.array([tuple(fit.transform.apply(gemmi.Position(*p))) for p in points])
    else:
        rot, trans, _ = align_coordinates(h,c)
        full = points@rot+trans
    variants = []
    for drop in sorted({0,len(h)//2,len(h)-1}) if len(h)>3 else ():
        keep = np.arange(len(h))!=drop
        if min(np.linalg.matrix_rank(a[keep]-a[keep].mean(axis=0)) for a in (h,c))<2:
            continue
        rot, trans, err = align_coordinates(h[keep],c[keep])
        if np.isfinite(err) and err <= 1.5:
            variants.append(points@rot+trans)
    return full, variants


def partner_clearance(structure, copies, model, assignment, projections, elements):
    """Check all observed nonwater atoms outside the selected receptor copies."""
    selected = set(dict(assignment).values())
    minimum = None
    nearby = []
    tree = cKDTree(projections[0])
    for key, (operator, _, residues) in copies.items():
        for author,residue in residues:
            if residue.is_water() or (key in selected and residue.entity_type==gemmi.EntityType.Polymer):
                continue
            atoms = positive_heavy(residue,operator)
            zeros = [tuple(operator.transform.apply(a.pos)) for a in residue if a.occ<=0 and not a.element.is_hydrogen]
            if zeros and min(tree.query(zeros)[0])<=3.5:
                nearby.append((key,author,str(residue.seqid),residue.name,"ZERO_OCCUPANCY"))
            xyz = [x["xyz"] for x in atoms]
            if not xyz or min(tree.query(xyz)[0])>6:
                continue
            radii = [x["element"] for x in atoms]
            margins = [steric_margin(pts,elements,xyz,radii) for pts in projections]
            if any(x is None for x in margins):
                nearby.append((key,author,str(residue.seqid),residue.name,"UNKNOWN_ATOMIC_SURFACE"))
                continue
            low=min(margins)
            minimum=low if minimum is None else min(minimum,low)
            if low < 0:
                nearby.append((key,author,str(residue.seqid),residue.name, [round(x,4) for x in margins]))
    return {"status": EMPTY if not nearby else HOLD, "surface_margin_A":minimum,
            "unresolved_assembly_contacts":nearby, "model":model}


def compatible_receptor_anchors(hi, ci, measured, *, maximum=32):
    """Use Cartesian local alternatives conservatively; labels across chains are not synchronized."""
    rows = []
    count = 1
    for pair in measured["site_residues"]:
        observed = []
        inventories = []
        for side,copies in (("holo",hi),("candidate",ci)):
            op,_,members = copies[pair[side+"_instance"]]
            residue = residue_index(members).get(pair[side+"_label_seq"])
            if residue is None:
                return None,"MISSING_REQUIRED_CONFORMER_RESIDUE"
            atoms=positive_heavy(residue[1],op)
            inventories.append(atoms)
            observed.append(sorted({tuple(a["xyz"]) for a in atoms if a["name"]=="CA"}))
        required={a["name"] for a in inventories[0]}
        if (not all(observed) or any(not complete_altlocs(atoms,required) for atoms in inventories)):
            return None,"INCOMPLETE_REQUIRED_CONFORMER_ATOMS"
        states=list(product(*observed))
        count *= len(states)
        if count>maximum:
            return None,"RECEPTOR_CONFORMER_BUDGET"
        rows.append(states)
    return [tuple(map(np.asarray,zip(*rows))) for rows in product(*rows)],None


def construct_evidence(hb, cb, hs, cs, hi, ci, measured):
    """Reuse the ordinary changed-construct checks for each required side in the joint site."""
    groups=[]
    footprints={}
    for label, copies in (("holo",hi),("candidate",ci)):
        atoms=[]
        for row in measured["site_residues"]:
            operator,_,residues=copies[row[label+"_instance"]]
            residue=residue_index(residues).get(row[label+"_label_seq"])
            if residue is None:
                return None
            atoms.extend(a["xyz"] for a in positive_heavy(residue[1],operator))
        if not atoms:
            return None
        footprints[label]=cKDTree(atoms)
    for reg in measured["joint_chain_register"]:
        h,c=reg["holo_copy"],reg["candidate_copy"]
        if reg["construct_scope"]=="EXACT":
            groups.append(dict(holo_copy=h,candidate_copy=c,status="IDENTICAL"))
            continue
        ho,hl,hr=hi[h]
        co,cl,cr=ci[c]
        hres,cres=residue_index(hr),residue_index(cr)
        hseq,cseq=reg["holo_monomers"],reg["candidate_monomers"]
        mapping,alignment=sequence_map(hseq,cseq)
        site=[r for r in measured["site_residues"] if r["holo_instance"]==h]
        if any(mapping.get(r["holo_label_seq"])!=r["candidate_label_seq"] for r in site):
            return None
        left,right=set(alignment["unaligned_holo_positions"]),set(alignment["unaligned_candidate_positions"])
        for change in alignment["mismatches"]:
            left.add(change["holo_label_seq"])
            right.add(change["candidate_label_seq"])
        for label,index,op,positions in (("holo",hres,ho,left),("candidate",cres,co,right)):
            for n in positions:
                xyz=[a["xyz"] for a in positive_heavy(index[n][1],op)] if n in index else []
                if not xyz or min(footprints[label].query(xyz)[0])<=6:
                    return None
        positions=[r["holo_label_seq"] for r in site]
        xyz=[a["xyz"] for r in site for a in positive_heavy(cres[r["candidate_label_seq"]][1],co)]
        alignment["native_ranges"]={"basis":"fixed_deposited_joint_chain_correspondence"}
        alignment["expression_tag_positions"]={}
        check=compare_construct(alignment,hres,ho,positions,cres,co,xyz,
                                {"holo":(hi,h),"candidate":(ci,c)})
        if check["status"]=="UNRESOLVED":
            author={r["candidate_author_chain"] for r in site}
            if len(author)!=1:
                return None
            adapted=dict(assembly=measured["candidate_assembly"],instance=c,author_chain=next(iter(author)),
                         mapped_site=[r|{"same_residue_component":r["holo_component"]==r["candidate_component"]} for r in site])
            holo={"binding_instance":h,"identity":{"assembly":measured["holo_assembly"]}}
            ent={"common_uniprot":[reg["accession"]],"sequence_alignment":alignment}
            check=compare_deposited_site_variant(holo,hb,cb,hs,cs,ent,adapted,check)
        if not check:
            return None
        groups.append(dict(holo_copy=h,candidate_copy=c,**check))
    return groups



def crystal_environment(structure, method):
    if method == "ELECTRON MICROSCOPY":
        return "NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"
    if method != "X-RAY DIFFRACTION":
        raise ValueError("complete-site method is not registered")
    cell = structure.cell
    if (not cell.is_crystal() or not np.isfinite(cell.volume) or cell.volume <= 0
            or not all(0 < angle < 180 for angle in (cell.alpha, cell.beta, cell.gamma))):
        return "XRAY_UNIT_CELL_MISSING_OR_INVALID"
    if not structure.spacegroup_hm or not structure.find_spacegroup():
        return "XRAY_SPACE_GROUP_MISSING_OR_INVALID"
    return None


def check_assignment(view, structure, copies, assembly, measured, independent=False, *, method="X-RAY DIFFRACTION"):
    hi, _, members, points, _, footprint, scope_reasons, target = view
    assignment = measured["assignment"]
    by_holo = Counter(x["holo_instance"] for x in measured.get("site_residues",()))
    scope_failures=set(scope_reasons)-{"HOLO_TARGET_OR_SITE_ALTERNATIVES"}
    if (scope_failures or set(by_holo)!=set(dict(assignment))
            or measured.get("site_residues_with_missing_or_different_atoms")
            or measured.get("zero_occupancy_nearby_review")
            or measured.get("global_ca_rmsd_A",float("inf"))>3
            or measured.get("local_pocket_ca_rmsd_A",float("inf"))>1.5):
        return dict(status="COMPLETE_SITE_REQUIREMENTS_UNRESOLVED")
    if not target["complete"]:
        return dict(status="COMPLETE_TARGET_SCOPE_UNRESOLVED")
    with_alternatives = ("HOLO_TARGET_OR_SITE_ALTERNATIVES" in scope_reasons or
                         measured.get("candidate_site_alternatives"))
    if with_alternatives:
        conformers,reason = compatible_receptor_anchors(hi,copies,measured)
        if conformers is None:
            return dict(status=reason)
    else:
        anchors=footprint_anchors(hi,copies,measured)
        if anchors is None:
            return dict(status="COMPLETE_SITE_PROJECTION_UNRESOLVED")
        conformers=[anchors]
    fits=[]
    for h,c in conformers:
        if len(h)<3 or min(np.linalg.matrix_rank(x-x.mean(axis=0)) for x in (h,c))<2:
            return dict(status="COMPLETE_SITE_PROJECTION_UNRESOLVED")
        rot, trans, err=align_coordinates(h,c)
        errors=np.linalg.norm(h@rot+trans-c,axis=1)
        if err>1.5 or any(x>2.0 for x in errors):
            return dict(status="REQUIRED_SIDE_LOCAL_FIT_UNRESOLVED",largest_anchor_error_A=float(max(errors)))
        full,trials=placements(points,h,c,independent)
        if not trials:
            return dict(status="COMPLETE_TARGET_PLACEMENT_NOT_STABLE", alternate_fits=0)
        fits.extend([full,*trials])
    full,*trials=fits
    if max(float(np.max(np.linalg.norm(x-full,axis=1))) for x in trials)>1.5:
        return dict(status="COMPLETE_TARGET_PLACEMENT_NOT_STABLE",alternate_fits=len(trials))
    elements=[atom["element"] for member in members for atom in member["observed_heavy_atoms"]]
    selected=sorted(dict(assignment).values())
    assembled=partner_clearance(structure,copies,structure[0].num,assignment,[full,*trials],elements)
    anchor=copies[selected[0]][0]
    environment = crystal_environment(structure, method)
    if environment is None:
        crystal = candidate_neighborhood(structure,{"model":structure[0].num},anchor,[(chr(0),full,elements)],
            measured["local_pocket_ca_rmsd_A"],additional_fits=[{chr(0):xyz} for xyz in trials],
            selected_copies=[(copies[key][1],copies[key][0].transform) for key in selected])
    else:
        crystal = {"status":environment,"groups":[]}
    steric=assembled["status"]
    if crystal["status"]==OUT:
        status=OUT
    elif steric!=EMPTY or crystal["status"] not in (EMPTY,"NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"):
        status=HOLD
    else:
        status=EMPTY
    return dict(status=status,assembly=assembled,crystal=crystal,site_rows=measured["site_residues"],
                assignment=assignment,projections=len(trials)+1,scope=SCOPE,
                per_holo_chain_residue_counts=dict(by_holo),
                **({"receptor_conformer_count":len(conformers)} if with_alternatives else {}))


def measure(root, sid, pdb, pin, metadata, assignment_budget, assembly_budget, *, independent=False, selected_assemblies=None):
    if outside_xray_scope(metadata) and metadata.get("complete_method_scope")!="REVIEWED_ELECTRON_MICROSCOPY":
        return dict(status="SCOPE",reason="EXPERIMENT_METHOD_OUTSIDE_TESTED_SCOPE",system_id=sid,pdb=pdb)
    if not pin.get("source"):
        return dict(status="TECHNICAL",reason="PINNED_ORIGINAL_UNAVAILABLE",system_id=sid,pdb=pdb)
    case, hb, hs, view = holo_case(root,sid)
    role=read_holo_role(read_json(root/"run.json")["catalog"],case)
    signed=read_json(root/"holo_role_review.json").get(sid)
    scope_file=root/"reviewed_holo_complete_scope.json"
    scope=read_json(scope_file).get(sid) if scope_file.is_file() else None
    ident=case["identity"]
    supplied_role = bool(signed and signed.get("system_id")==sid and signed["identity"]==ident
                         and signed["assertion"]=="OBSERVED_BOUND_TARGET")
    signed_complete = bool(scope and scope["system_id"]==sid and scope["identity"]==ident
        and scope["assertion"]=="OBSERVED_COMPLETE_TARGET_SCOPE" and scope["basis"]
        and scope["source_mmcif_sha256"]==ident["source_sha256"]
        and scope["first_model"]==ident["model_scope"][0] and str(scope["assembly"])==ident["assembly"]
        and scope["target_heavy_atom_count"]==len(view[3])
        and {r["copy"] for r in scope["required_receptor_copies"]}=={r[0] for r in ident["binding_instances"]}
        and {(r["copy"],r["label_asym"],r["author_chain"],str(r["author_seq"]),r["ccd"])
             for r in scope["target_members"]}=={(r[0],r[1],r[4],str(r[5]),r[6]) for r in ident["target_residue_instances"]}
        and not scope["scope_readback_issues"] and view[7]["complete"])
    scope_role = "SEALED_HOLO_ROLE" if role["role"]=="PASS" else "REVIEWED_EXACT_TARGET_INSTANCE" if supplied_role else (
        "INDEPENDENT_COMPLETE_TARGET_WITH_OBSERVED_CONTACTS" if role["role"]=="REVIEW" and signed_complete else "UNRESOLVED")
    if scope_role=="UNRESOLVED":
        view=(*view[:6],view[6]+["HOLO_ROLE_UNRESOLVED"],view[7])
    path,digest,_,version=pin["source"]
    if version!=pin.get("revision") or (pin.get("expected_sha256") and pin["expected_sha256"]!=digest):
        raise ValueError("resolved original differs from frozen source identity")
    cb, cs, _ = open_original(path,pdb,version,digest)
    methods=[gemmi.cif.as_string(m) for m in cb.find_values("_exptl.method")]
    permitted = (["ELECTRON MICROSCOPY"] if metadata.get("complete_method_scope")=="REVIEWED_ELECTRON_MICROSCOPY"
                 else ["X-RAY DIFFRACTION"])
    if methods != permitted or len(cs)!=1:
        return dict(status="SCOPE",reason="FIXED_SOURCE_METHOD_OR_MODEL_OUTSIDE_SCOPE",system_id=sid,pdb=pdb)
    assemblies = sorted({x.name for x in cs.assemblies})
    if not assemblies or len(assemblies)>assembly_budget:
        return dict(status="REVIEW",reason="ASSEMBLY_ENUMERATION_BUDGET",system_id=sid,pdb=pdb)
    method = methods[0]
    crystal_gap = crystal_environment(cs, method)
    if crystal_gap and method == "X-RAY DIFFRACTION":
        return dict(status="REVIEW",reason=crystal_gap,system_id=sid,pdb=pdb)
    if selected_assemblies is not None:
        assemblies = [x for x in assemblies if x in selected_assemblies]
    reports, candidates = [], []
    for assembly in assemblies:
        observations=inspect_observation(view,hs,cb,cs,cs[0],assembly,assignment_budget)
        copies=assembly_instances(cs,assembly,cs[0],include_water=True)
        scanned=[]
        for measured in observations.get("assignments",()):
            tested=check_assignment(view,cs,copies,assembly,measured,independent,method=method)
            scanned.append({"assignment":measured["assignment"],"status":tested["status"]})
            if tested["status"]!=EMPTY:
                continue
            if any(x["construct_scope"]!="EXACT" for x in measured["joint_chain_register"]):
                measured.update(holo_assembly=ident["assembly"],candidate_assembly=assembly)
                support=construct_evidence(hb,cb,hs,cs,view[0],copies,measured)
                if support is None:
                    scanned[-1]["status"]="COMPLETE_SITE_CONSTRUCT_COMPATIBILITY_UNRESOLVED"
                    continue
                tested["construct_evidence"]=support
            register=[list(row) for row in measured["assignment"]]
            anchor=register[0][1]
            _,label,rows=copies[anchor]
            candidates.append(dict(assembly=assembly,model=cs[0].num,instance=anchor,
                author_chain=next(a for a,r in rows if r.entity_type==gemmi.EntityType.Polymer),
                label_asym=label,required_chain_assignment=register,measurement=tested))
        reports.append({"assembly":assembly,"mapping_status":observations["status"],
                        "assignment_groups":observations.get("equivalent_assignment_classes",[]),
                        "candidate_measurements":scanned})
    # Do not merge assignments sharing one anchor, or place one copy into multiple necessary sides.
    return dict(status="PASS" if candidates else "REVIEW",system_id=sid,pdb=pdb,
                 target_members=view[2],target_scope=view[7],holo_scope_reasons=view[6],holo_role_basis=scope_role,
                 candidate_source={"path":path,"sha256":digest,"revision":version},
                 candidate_copies=candidates,assemblies=reports,policy=SCOPE)


def source_signature(pin):
    if not (source := pin.get("source")):
        return {"source":None,"error":pin.get("source_error"),"origin":pin.get("origin")}
    path = Path(source[0])
    try:
        stat = path.stat()
        state = [stat.st_dev,stat.st_ino,stat.st_size,stat.st_ctime_ns,stat.st_mtime_ns]
    except OSError as error:
        state = [type(error).__name__,error.errno]
    return {"source":list(source),"file_state":state}


def measure_one(args):
    root,sid,pdb,pin,metadata,assignment_budget,assembly_budget=args
    folder=site_path(root,sid)/"screen"/pdb
    result=folder/"screen.json"
    folder.mkdir(parents=True,exist_ok=True)
    with writer_lock(folder/".complete-screen.lock"):
        binding=digest({"sid":sid,"pdb":pdb,"metadata":metadata,"revision":pin.get("revision"),
                        "manifest":sha(root/"complete_inputs.json"),
                        "assignments":assignment_budget,"assemblies":assembly_budget})
        evidence=source_signature(pin)
        snapshots=folder/"attempts"
        snapshots.mkdir(exist_ok=True)
        history=sorted(snapshots.glob("*.json"))
        if history:
            last=read_json(history[-1])
            if last["complete_binding"]!=binding:
                raise ValueError("complete-site recovery history has different frozen inputs")
            if not result.is_file() or last["complete_attempt"]>read_json(result)["complete_attempt"]:
                durable_json(result,last)
        if result.is_file():
            saved=read_json(result)
            if saved["complete_binding"]!=binding:
                raise ValueError("complete-site screen does not match the frozen Run")
            if saved["status"]=="SCOPE" or saved["source_signature"]==evidence:
                return saved["status"]
            before=saved["source_signature"].get("source")
            after=evidence.get("source")
            if before and after and before[1]!=after[1]:
                raise ValueError("complete-site source content pin changed within a Run")
            if saved["status"]!="TECHNICAL":
                # Preserve committed geometry and its receipt. The publisher
                # checks the actual asset bytes before serving this result.
                return saved["status"]
        previous=len(history)
        if previous>=4:
            return "TECHNICAL"
        try:
            row=measure(root,sid,pdb,pin,metadata,assignment_budget,assembly_budget)
        except (OSError,ValueError,RuntimeError,np.linalg.LinAlgError) as error:
            row=dict(status="TECHNICAL",reason=str(error),system_id=sid,pdb=pdb)
        # A change while reading is retryable even when the returned measurement succeeded.
        if source_signature(pin)!=evidence:
            row=dict(status="TECHNICAL",reason="SOURCE_CHANGED_DURING_MEASUREMENT",system_id=sid,pdb=pdb)
        row.update(complete_binding=binding,source_signature=evidence,complete_attempt=previous+1)
        durable_json(snapshots/f"{previous+1:03d}.json",row)
        durable_json(result,row)
    return row["status"]


def complete_screen_job(job):
    root,sid,pdb,_,pin,metadata,_ = job
    cfg=read_json(root/"complete_inputs.json")
    status = measure_one((root,sid,pdb,pin,metadata,cfg["max_assignments"],cfg["max_assemblies"]))
    return sid,pdb,status


def online_complete_receipt(root,sid,pdb):
    cfg=read_json(root/"complete_inputs.json")
    row=read_json(site_path(root,sid)/"screen"/pdb/"screen.json")
    original=row["candidate_source"]
    check_reference_file(original["path"],original["sha256"])
    pins={pdb:{"revision":original["revision"],"source":[original["path"],original["sha256"],
              Path(original["path"]).stat().st_size,original["revision"]]}}
    return complete_receipt(root,sid,pdb,pins,read_json(root/"metadata.json"),cfg)


@lru_cache(maxsize=64)
def holo_reference(root,sid,source_sha,catalog):
    case,_,_,_=holo_case(root,sid)
    assert case["identity"]["source_sha256"]==source_sha
    return resolve_holo_reference(catalog,case,{"source":case["source_uri"]})


def complete_receipt(root,sid,pdb,pins,metadata,cfg):
    site=site_path(root,sid)
    p=site/"screen"/pdb/"screen.json"
    measured=read_json(p)
    folder=site/"deliveries"
    old=folder/(pdb+".verified.json")
    if old.is_file():
        receipt=read_json(old)
        if receipt["screen_sha256"]!=sha(p) or receipt["complete_site_configuration_sha256"]!=sha(root/"complete_inputs.json"):
            raise ValueError("complete site readback has different frozen inputs")
        for source,digest in receipt["file_sha256"].items():
            check_reference_file(source,digest)
        return receipt
    case,_,_,_=holo_case(root,sid)
    ref,ref_audit=holo_reference(root,sid,case["identity"]["source_sha256"],cfg["catalog"])
    requested={o["assembly"] for o in measured["candidate_copies"]}
    holo_case.cache_clear()
    reread=measure(root,sid,pdb,pins[pdb],metadata[pdb],cfg["max_assignments"],cfg["max_assemblies"],
                   independent=True,selected_assemblies=requested)
    def key(o):
        return (o["assembly"],o["model"],tuple(map(tuple,o["required_chain_assignment"])))
    confirmed={key(o):o for o in reread.get("candidate_copies",())}
    assets={ref_audit["path"]:ref_audit}
    records,audits=[],[]
    source=measured["candidate_source"]
    _,structure,_=open_original(source["path"],pdb,source["revision"],source["sha256"])
    folder.mkdir(parents=True,exist_ok=True)
    done={}
    for item in measured["candidate_copies"]:
        final=confirmed.get(key(item))
        if (final is None or final["measurement"]["site_rows"]!=item["measurement"]["site_rows"]
                or final["measurement"].get("construct_evidence")!=item["measurement"].get("construct_evidence")):
            continue
        if item["assembly"] not in done:
            asset=folder/f"complete_{pdb}_{item['assembly']}.cif"
            qc_path=asset.with_suffix(".readback.json")
            if asset.exists() and qc_path.exists():
                qc=read_json(qc_path)
                check_reference_file(asset,qc["sha256"])
            else:
                # A stop after exporting but before writing the QC can be recovered.
                staged=asset.with_suffix(".partial.cif")
                staged.unlink(missing_ok=True)
                qc=write_assembly(structure,item["assembly"],staged)
                if asset.exists():
                    check_reference_file(asset,qc["sha256"])
                    staged.unlink()
                else:
                    staged.replace(asset)
                durable_json(qc_path,qc)
            done[item["assembly"]]={"path":str(asset),"qc":qc}
            assets[str(asset)]=qc
        obs={k:v for k,v in item.items() if k!="measurement"}
        records.append(dict(ref,system_id=sid,candidate=pdb,apo_original=source,
            apo_observation=obs,apo_assembly=done[item["assembly"]],mapped_site=final["measurement"]["site_rows"],
            scope=SCOPE,holo_target_members=measured["target_members"],complete_target_scope=measured["target_scope"],
            role_evidence={"basis":measured["holo_role_basis"]},
            **({"construct_comparison":final["measurement"]["construct_evidence"]} if
                "construct_evidence" in final["measurement"] else {})))
        audits.append(dict(system_id=sid,pdb=pdb,neighborhood_version=NEIGHBORHOOD_VERSION,
            candidate_neighborhood={"status":EMPTY,"whole_site":final["measurement"]},
            holo_neighborhood={"status":"ALL_REQUIRED_RECEPTORS_SCOPE_OBSERVED"},
            target_projection="MEASURED_NO_OVERLAP",
            complete_site_readback=dict(required_chain_count=len(obs["required_chain_assignment"]),
                target_member_count=len(measured["target_members"]),same_map=True,full_target=True)))
    if not records:
        raise DeliveryGeometryRejected("no complete assignment survived physical source readback")
    file_sha256={source["path"]:source["sha256"],case["source_uri"]:case["identity"]["source_sha256"],
                 ref["holo_system"]["path"]:ref["holo_system"]["sha256"],
                 ref["holo_source_mapping"]["path"]:ref["holo_source_mapping"]["sha256"]}
    for asset in done.values():
        file_sha256[asset["path"]]=asset["qc"]["sha256"]
    if ref["holo_assembly"]:
        asset=ref["holo_assembly"]
        file_sha256[asset["path"]]=asset["qc"]["sha256"]
    receipt = dict(system_id=sid,pdb=pdb,screen_sha256=sha(p),verified_utc=now(),records=records,audits=audits,
                   assets=assets,file_sha256=file_sha256,complete_site_configuration_sha256=sha(root/"complete_inputs.json"))
    durable_json(old,receipt)
    return receipt


def verify_complete_inputs(root):
    cfg=read_json(root/"complete_inputs.json")
    for name, digest in cfg["artifacts"].items():
        if sha(root/name)!=digest:
            raise ValueError(f"complete-site inputs changed: {name}")
    for name, digest in cfg["code"].items():
        if sha(Path(__file__).with_name(name))!=digest:
            raise ValueError(f"complete-site code changed: {name}")
    return cfg


def execute_complete(root,workers=4):
    cfg=verify_complete_inputs(root)
    source=read_json(root/"sources.json")
    meta=read_json(root/"metadata.json")
    outcomes=read_json(root/"discovery_outcomes.json")
    current_decisions(root,required=True)
    jobs=[(root,sid,pdb,source[pdb],meta[pdb],cfg["max_assignments"],cfg["max_assemblies"])
          for sid,pdbs in read_json(root/"complete_pairs.json").items() for pdb in pdbs]
    def readback(job_root,sid,pdb):
        return complete_receipt(job_root,sid,pdb,source,meta,cfg)

    def publish(sid,pdb):
        try:
            return publish_pair(root,sid,pdb,readback)
        except (OSError, ValueError, RuntimeError, KeyError, IndexError) as error:
            folder=site_path(root,sid)/"deliveries"
            folder.mkdir(parents=True,exist_ok=True)
            durable_json(folder/(pdb+".complete-technical.json"),
                         dict(system_id=sid,pdb=pdb,reason=str(error),status="TECHNICAL_COMPLETE_SITE_READBACK"))
            return None
    counts=Counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job,result in zip(jobs,pool.map(measure_one,jobs,chunksize=1),strict=True):
            counts[result]+=1
            if result=="PASS":
                publish(job[1],job[2])
    index=live_index(root)
    assert len(index["sites"])==len(outcomes)
    durable_json(root/"complete_screen_summary.json",dict(relationships=len(jobs),outcomes=dict(counts)))
    durable_json(root/"controlled_use_index.json",index)
