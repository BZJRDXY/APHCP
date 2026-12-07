"""Independent coordinate evidence for ordinary sites with nearby recorded components."""
from collections import defaultdict
from math import isfinite

import gemmi
import numpy as np

from apo_c_pair import get_sequence, sequence_map
from apo_c_science import component_key, site_metal_coordination
from apo_c_site_guard import steric_margin
from apo_c_triplet_regression import ccd_heavy_atoms, positive_heavy, residue_index
from holo_source_mapping import assembly_instances, connection_edges


COFACTOR = "MEASURE_RETAINED_COFACTOR"
MIXED = "MEASURE_MIXED_PERIPHERAL_COMPONENTS"
NONMETAL = "MEASURE_NONMETAL_COMPONENT_CONFORMERS"
CONFORMERS = "MEASURE_COMPLETE_SITE_CONFORMERS"
NEAR = "NONWATER_CONTACT_IN_MAPPED_SITE"
METAL = "SITE_METAL_COORDINATION_REQUIRES_REVIEW"
ALT = "ALTERNATE_CONFORMATIONS_REQUIRE_REVIEW"


def preparation_allows_conformer_readback(experiment):
    details = experiment.get("preparation_conflicts_or_unresolved_additions", ())
    if not details:
        return experiment.get("status") != "CONFLICT"
    return all(row.get("field") == "_exptl_crystal_grow.pdbx_details"
               and row.get("reason") == "added component requires context" for row in details)


def candidate_conformer_route(observation):
    decision = observation["decision"]
    reasons = set(decision.get("reasons", ()))
    contacts = decision.get("unresolved_nonwater_contacts", ())
    return (
        observation["status"] == "ACTUAL_CONTACTS_MEASURED"
        and decision["status"] == "REVIEW" and ALT in reasons and reasons <= {ALT, NEAR, METAL}
        and decision.get("identity_basis") not in (None, "UNRESOLVED")
        and decision.get("candidate_site_altloc_positions")
        and not decision.get("holo_site_altloc_positions")
        and decision.get("construct_comparison", {}).get("status") == "IDENTICAL"
        and not any(decision.get(key) for key in ("unknown_holo_positions", "incomplete_site_altloc_positions",
                                                  "occupied_subsites"))
        and (bool(contacts) or reasons == {ALT})
        and all(row.get("kind") in {"nonpolymer", "single_atom"} for row in contacts)
        and (METAL not in reasons or any(row.get("contains_observed_metal") for row in contacts))
    )


def route(observation, enabled):
    decision = observation["decision"]
    reasons = set(decision.get("reasons", ()))
    if (observation["status"] != "ACTUAL_CONTACTS_MEASURED" or decision["status"] != "REVIEW"
            or not reasons or not reasons <= {NEAR, METAL, ALT}
            or decision.get("identity_basis") in (None,"UNRESOLVED")
            or decision.get("unknown_holo_positions") or decision.get("incomplete_site_altloc_positions")
            or decision.get("occupied_subsites")):
        return None
    rows = observation["mapped_site"]
    if not rows or len({row["candidate_label_seq"] for row in rows}) != len(rows):
        return None
    contacts = decision.get("unresolved_nonwater_contacts", ())
    kinds = {row["kind"] for row in contacts}
    if enabled == "cofactor" and contacts and kinds <= {"nonpolymer","single_atom"}:
        if all(row.get("contains_observed_metal") is False for row in contacts) and METAL not in reasons:
            return NONMETAL
        if (len({component_key(row) for row in contacts}) == 1
                and (METAL in reasons or any(row.get("contains_observed_metal") is not False for row in contacts))):
            return COFACTOR
    if enabled == "mixed" and kinds == {"polymer","nonpolymer"} and NEAR in reasons and METAL not in reasons:
        fit = decision.get("local_ca_rmsd_A")
        count = decision["local_alignment_ca_count"]
        if fit is not None and isfinite(fit) and fit <= 1.5 and count >= 4 and 4 * count >= 3 * len(rows):
            return MIXED
    return None


def observation_residue(assembly, contact):
    instance,author,number,ccd=component_key(contact)
    if instance not in assembly:
        return None
    op,label,rows=assembly[instance]
    matches=[(chain,res) for chain,res in rows if chain==author and str(res.seqid)==number and res.name==ccd]
    if len(matches)!=1 or matches[0][1].entity_type!=gemmi.EntityType.NonPolymer:
        return None
    return op,label,matches[0]


def complete_component(block, residue, op):
    atoms=positive_heavy(residue,op)
    by_name={a["name"]:a for a in atoms}
    if (not atoms or len(by_name)!=len(atoms) or any(a["altloc"] or a["occupancy"]<0.99 for a in atoms)
            or sorted(by_name)!=ccd_heavy_atoms(block,residue.name)):
        return None
    return by_name


def receptor_linked_cofactor(block, assembly, contact, receptor, canonical_positions, target_keys):
    fixed = observation_residue(assembly,contact)
    if fixed is None:
        return None
    op,label,(author,residue)=fixed
    atoms=complete_component(block,residue,op)
    if not atoms:
        return None
    metals=[a.name for a in residue if a.occ>0 and a.element.is_metal and not a.element.is_hydrogen]
    if len(metals)!=1:
        return None
    donors={}
    bound_to_target = False
    links=site_metal_coordination(list(connection_edges(block)),assembly,contact["instance"],[(author,residue)])
    for link in links:
        if link["status"]!="COORDINATION_OBSERVED":
            return None
        metal,partner=link["site_atoms"][0],link["partner_atoms"][0]
        if metal["atom"]!=metals[0] or not metal["is_metal"]:
            return None
        if partner["instance"]==receptor:
            q=canonical_positions.get(partner["label_seq"])
            if q is None or not 1.5<=link["observed_distance_A"]<=3:
                return None
            donors[(q,partner["component"],partner["atom"],partner["element"])]=partner["xyz"]
        elif component_key(partner) in target_keys:
            bound_to_target = True
        elif not (partner["component"] in {"HOH","DOD"} and partner["element"]=="O"):
            return None
    minimum=2 if len(atoms)==1 else 1
    declared_positions={row[0] for row in donors}
    if len(declared_positions)<minimum:
        return None
    if len(atoms)==1:
        receptor_op,_,receptor_rows=assembly[receptor]
        center=np.asarray(atoms[metals[0]]["xyz"])
        for _,donor_residue in receptor_rows:
            q=canonical_positions.get(donor_residue.label_seq)
            if q not in declared_positions:
                continue
            for atom in positive_heavy(donor_residue,receptor_op):
                if (not atom["altloc"] and atom["element"] in {"N","O","S"}
                        and 1.5<=np.linalg.norm(np.asarray(atom["xyz"])-center)<=3):
                    donors[(q,donor_residue.name,atom["name"],atom["element"])]=atom["xyz"]
    return dict(atoms=atoms,metal=metals[0],donors=donors,declared_positions=declared_positions,
                link_count=len(links),label_asym=label,bound_to_target=bound_to_target,
                identity={"instance":contact["instance"],"author_chain":author,"author_seq":str(residue.seqid),
                          "component":residue.name,"label_asym":label})


def ca_position(row, op):
    atoms=[a for a in row[1] if a.name=="CA" and a.occ>0.99 and a.altloc==chr(0)]
    if len(atoms)!=1:
        return None
    point=op.transform.apply(atoms[0].pos)
    return gemmi.Position(point.x,point.y,point.z)


def peripheral_shell_variation(ref, candidate, shared, hr, cr, hop, cop, mapping, target_atoms, transform):
    """Resolve only observable changes in an otherwise equivalent peripheral monatomic shell."""
    if (len(ref['atoms']) != 1 or len(candidate['atoms']) != 1 or ref['bound_to_target']
            or candidate['bound_to_target'] or len({x[0] for x in shared}) < 2
            or not target_atoms or any(a['altloc'] for a in target_atoms)):
        return None
    changed = ref['donors'].keys() ^ candidate['donors'].keys()
    allowed_positions = {x[0] for x in shared}
    h_metal = next(iter(ref['atoms'].values()))
    c_metal = next(iter(candidate['atoms'].values()))
    h_xyz, c_xyz, kinds = [h_metal['xyz']], [c_metal['xyz']], [h_metal['element']]
    records = []
    for n, component, atom, element in sorted(changed):
        if n not in allowed_positions or atom in ('N', 'O', 'OXT'):
            return None
        candidate_pos = mapping.get(n)
        if n not in hr or candidate_pos not in cr:
            return None
        pair = []
        for res, op in ((hr[n][1], hop), (cr[candidate_pos][1], cop)):
            found = [a for a in positive_heavy(res, op) if res.name == component
                     and a['name'] == atom and a['element'] == element
                     and not a['altloc'] and a['occupancy'] >= .99]
            if len(found) != 1:
                return None
            pair.append(found[0]['xyz'])
        h_xyz.append(pair[0])
        c_xyz.append(pair[1])
        kinds.append(element)
        records.append(dict(holo_position=n, candidate_position=candidate_pos, atom=atom,
                            coordinating_in='holo' if (n, component, atom, element) in ref['donors'] else 'candidate'))
    h_target = [a['xyz'] for a in target_atoms]
    c_target = [list(transform.apply(gemmi.Position(*x))) for x in h_target]
    elements = [a['element'] for a in target_atoms]
    margins = (steric_margin(h_target, elements, h_xyz, kinds), steric_margin(c_target, elements, c_xyz, kinds))
    if any(value is None or value < 0 for value in margins):
        return None
    return dict(changed_donors=records, native_and_shell_fit_margin_A=[round(x, 5) for x in margins],
                candidate_atom_coordinates=c_xyz, elements=kinds)


def retained_cofactor(case, holo, candidate_path, observation, hs, cs, *, review_peripheral_context=False):
    if len(hs)!=1 or len(cs)!=1:
        return None
    hrec=holo["binding_instance"]
    crec=observation["instance"]
    hblock=gemmi.cif.read(case["source_uri"]).sole_block()
    cblock=gemmi.cif.read(candidate_path).sole_block()
    hi=assembly_instances(hs,holo["identity"]["assembly"],hs[0],include_water=True)
    ci=assembly_instances(cs,observation["assembly"],cs[0],include_water=True)
    hop,_,hrows=hi[hrec]
    cop,_,crows=ci[crec]
    mapping,_=sequence_map(get_sequence(hs,hrows),get_sequence(cs,crows))
    if any(mapping.get(row["holo_label_seq"])!=row["candidate_label_seq"] for row in observation["mapped_site"]):
        return None
    inverse={c:h for h,c in mapping.items()}
    contacts={component_key(c):c for c in observation["decision"]["unresolved_nonwater_contacts"]}
    if len(contacts)!=1:
        return None
    contact=next(iter(contacts.values()))
    candidate=receptor_linked_cofactor(cblock,ci,contact,crec,inverse,set())
    if not candidate:
        return None
    target={component_key(x) for x in holo["target_members"]}
    matches=[]
    hr,cr=residue_index(hrows),residue_index(crows)
    for key,(_,_,rows) in hi.items():
        for author,residue in rows:
            if residue.name!=contact["component"] or residue.entity_type!=gemmi.EntityType.NonPolymer:
                continue
            item=dict(instance=key,author_chain=author,author_seq=str(residue.seqid),component=residue.name)
            if component_key(item) in target:
                continue
            ref=receptor_linked_cofactor(hblock,hi,item,hrec,{n:n for n in mapping},target)
            if (not ref or ref["metal"]!=candidate["metal"]
                    or ref["declared_positions"]!=candidate["declared_positions"]
                    or {n:a["element"] for n,a in ref["atoms"].items()}!={n:a["element"] for n,a in candidate["atoms"].items()}):
                continue
            shared = ref['donors'].keys() & candidate['donors'].keys()
            different = ref['donors'].keys() != candidate['donors'].keys()
            if not shared or (different and not review_peripheral_context):
                continue
            hmetal=gemmi.Position(*ref["atoms"][ref["metal"]]["xyz"])
            cmetal=gemmi.Position(*candidate["atoms"][candidate["metal"]]["xyz"])
            ca_pairs=[]
            for q,j in mapping.items():
                if q not in hr or j not in cr or hr[q][1].name!=cr[j][1].name:
                    continue
                hp,cp=ca_position(hr[q],hop),ca_position(cr[j],cop)
                if hp is not None and cp is not None and hp.dist(hmetal)<=10 and cp.dist(cmetal)<=10:
                    ca_pairs.append((q,hp,cp))
            if len(ca_pairs)<4 or any(np.linalg.matrix_rank(a-np.mean(a,axis=0))<2 for a in
                [np.array([list(row[i]) for row in ca_pairs]) for i in (1,2)]):
                continue
            fit=gemmi.superpose_positions([row[2] for row in ca_pairs],[row[1] for row in ca_pairs])
            if not isfinite(fit.rmsd) or fit.rmsd>1.25:
                continue
            def distance(hp,cp):
                xyz=fit.transform.apply(gemmi.Position(*hp))
                return gemmi.Position(xyz.x,xyz.y,xyz.z).dist(gemmi.Position(*cp))
            atom_ds=[distance(a["xyz"],candidate["atoms"][n]["xyz"]) for n,a in ref["atoms"].items()]
            donor_keys = sorted(shared) if different else list(ref["donors"])
            donor_ds = [distance(ref["donors"][n], candidate["donors"][n]) for n in donor_keys]
            metal_dist=distance(list(hmetal),list(cmetal))
            atom_rmsd=float(np.sqrt(np.mean(np.square(atom_ds))))
            if metal_dist<=0.85 and atom_rmsd<=0.9 and max(atom_ds)<=1.8 and max(donor_ds)<=1.25:
                alternative = {}
                if different:
                    if (observation['decision']['holo_site_altloc_positions']
                            or observation['decision']['candidate_site_altloc_positions']):
                        continue
                    proof = peripheral_shell_variation(
                        ref, candidate, shared, hr, cr, hop, cop, mapping,
                        [a for member in holo['target_members'] for a in member['observed_heavy_atoms']], fit.transform)
                    if proof is None:
                        continue
                    alternative['peripheral_shell_variation'] = proof
                matches.append(dict(candidate=candidate["identity"],holo=ref["identity"],metal=ref["metal"],
                   **alternative,
                   comparable_heavy_atoms=len(atom_ds),metal_displacement_A=metal_dist,cofactor_heavy_atom_rmsd_A=atom_rmsd,
                   local_receptor_ca_rmsd_A=fit.rmsd,local_receptor_anchors=[row[0] for row in ca_pairs],
                   protein_donors=[dict(holo_position=k[0],component=k[1],atom=k[2],element=k[3],displacement_A=v)
                                   for k,v in zip(donor_keys,donor_ds,strict=True)],
                   deposited_links=[ref["link_count"],candidate["link_count"]]))
    return matches[0] if len(matches)==1 else None


def mixed_components_complete(candidate_path, observation):
    candidate=gemmi.read_structure(candidate_path)
    block=gemmi.cif.read(candidate_path).sole_block()
    assembly=assembly_instances(candidate,observation["assembly"],candidate[0],include_water=True)
    relevant=[x for x in observation["decision"]["unresolved_nonwater_contacts"] if x["kind"]=="nonpolymer"]
    if not relevant:
        return False
    for contact in relevant:
        fixed=observation_residue(assembly,contact)
        if fixed is None:
            return False
        composition=complete_component(block,fixed[2][1],fixed[0])
        if not composition or any(a.element.is_metal for a in fixed[2][1]):
            return False
    return True


def measured_nonmetal_clearance(block, fixed_assembly, observation, projections, elements):
    """Require the whole component to be separated in every per-residue physical state."""
    contacts=observation["decision"]["unresolved_nonwater_contacts"]
    checks=[]
    for contact in contacts:
        fixed=observation_residue(fixed_assembly,contact)
        if fixed is None:
            return {"status":"COMPONENT_INSTANCE_UNRESOLVED"}
        operator,_,(_,residue)=fixed
        atoms=positive_heavy(residue,operator)
        if any(gemmi.Element(a["element"]).is_metal for a in atoms):
            return {"status":"METAL_REQUIRES_COORDINATION_PROOF"}
        expected=set(ccd_heavy_atoms(block,residue.name) or ())
        choices=sorted({a["altloc"] for a in atoms if a["altloc"]}) or [""]
        variants=[]
        for alt in choices:
            subset=[a for a in atoms if a["altloc"] in ("",alt)]
            if not expected or {a["name"] for a in subset}!=expected or len(subset)!=len(expected):
                return {"status":"NONMETAL_CONFORMER_ATOMS_UNRESOLVED"}
            margins=[steric_margin(coords,elements,[a["xyz"] for a in subset],
                                   [a["element"] for a in subset]) for coords in projections]
            variants.append({"altloc":alt,"margins_A":margins})
        checks.append({"instance":component_key(contact),"conformers":variants})
    clear=checks and all(
        all(v is not None and v >= 0 for v in state["margins_A"])
        for item in checks for state in item["conformers"])
    return {"status":"OBSERVED_PERIPHERAL_NONMETAL" if clear else "NONMETAL_PROJECTION_OVERLAP_UNRESOLVED",
            "components":checks}
