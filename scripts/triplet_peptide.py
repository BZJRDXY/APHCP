"""Conditional backbone adjacency. Keeps the original unqualified link field unchanged."""
from collections import defaultdict
from math import dist
import gemmi
from triplet_sources import checked, require


def adjacencies(expected, atoms):
    """expected: (copy, deposited position, component, member index or None).
    atoms: (member index, name, alternative, serial, occupancy, xyz).
    Never pair an unobserved member or silently choose an alternate.
    """
    by_pos = defaultdict(list)
    by_atom = defaultdict(list)
    for inst, n, comp, member in expected:
        by_pos[inst,n].append((comp,member))
    for m, name, alt, serial, occupancy, xyz in atoms:
        if name in ("C","N") and m is not None and occupancy > 0:
            by_atom[m,name].append((alt,serial,occupancy,xyz))
    result = []
    for inst,n in sorted(by_pos):
        if (inst,n+1) not in by_pos:
            continue
        ends=[by_pos[inst,n],by_pos[inst,n+1]]
        row=dict(copy=inst,positions=[n,n+1],members=ends,options=[])
        result.append(row)
        if any(len(x)!=1 for x in ends):
            row["status"]="ambiguous_member"
            continue
        left,right=[x[0][1] for x in ends]
        if left is None or right is None or left==right:
            row["status"]="missing_or_repeated_member"
            continue
        atoms_cn = [by_atom[left,"C"],by_atom[right,"N"]]
        labels=sorted({v[0] for col in atoms_cn for v in col if v[0]}) or [""]
        for alt in labels:
            opts = [[a for a in col if a[0] in ("",alt)] for col in atoms_cn]
            item=dict(alt=alt)
            row["options"].append(item)
            if alt=="?":
                item["status"]="unknown_alt"
            elif not all(opts):
                item["status"]="missing_endpoint"
            elif any(len(v)>1 for v in opts):
                item["status"]="ambiguous_endpoint"
            else:
                a,b=[v[0] for v in opts]
                d=dist(a[3],b[3])
                item.update(serial=[a[1],b[1]],alt_pair=[a[0],b[0]],occ=[a[2],b[2]],
                            distance_A=d,status="observed" if 1.1<=d<=1.8 else "distance_unresolved")
        row["status"]=("conditional" if labels!=[""] else "observed") if all(
            v["status"]=="observed" for v in row["options"]) else "incomplete"
    return result


def peptide_evidence(record):
    e=record["evidence"]
    r=e["source"]
    t=e["target"]
    checked(r["holo_path"],r["holo_sha"])
    block=gemmi.cif.read(r["holo_path"]).sole_block()
    position={int(s):(lab,int(n),comp) for s,lab,n,comp in block.find(
        ["_atom_site."+k for k in ("id","label_asym_id","label_seq_id","label_comp_id")]) if n.isdigit()}
    sequences=defaultdict(list)
    for ent,n,comp in block.find(["_entity_poly_seq."+k for k in ("entity_id","num","mon_id")]):
        sequences[ent].append((int(n),comp))
    chains={}
    mapping=defaultdict(set)
    atoms=[]
    for (m,name,alt,el,serial,occ),xyz in zip(t["atoms"],t["xyz"],strict=True):
        inst,label,_,ent,_,_,comp=t["members"][m]["identity"]
        require(serial in position and (position[serial][0],position[serial][2])==(label,comp),
                "Wrong peptide source")
        require(chains.setdefault(inst,ent)==ent,"Mixed polymer entities")
        mapping[inst,position[serial][1],comp].add(m)
        atoms.append((m,name,alt,serial,occ,xyz))
    expected=[]
    for inst,ent in sorted(chains.items()):
        for n,comp in sequences[ent]:
            for m in sorted(mapping.get((inst,n,comp),{None})):
                expected.append((inst,n,comp,m))
    found={v[3] for v in expected}
    return dict(scope="deposited_adjacent_CN_geometry_only",expected=expected,
                members_complete=found==set(range(len(t["members"]))) and len(expected)==len(t["members"]),
                edges=adjacencies(expected,atoms))
