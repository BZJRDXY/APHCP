"""Optional context from pinned coordinates. No role, bond, vacancy or mechanism inference."""
from collections import Counter, defaultdict
from pathlib import Path
import json

import gemmi
import numpy as np

from triplet_motion_atoms import Neighborhood
from triplet_motion_space import Window, PADDING, PROBE, RADII, SPACING
from triplet_science import frame, EPS, identity
from triplet_sources import checked, require


def near(probe,points,metals):
    """All non-receptor contacts, not just the closest per type and target member."""
    if points is None:
        require(metals is None,'Metal data without projection')
        return None
    rows=[]
    cross=[]
    for j,inst,i,d,image in probe.neighbors(points,5.+EPS):
        lab,pos,seq,comp,entity,atom=probe.model.atom_table[i]
        metal=gemmi.Element(atom.element).is_metal
        if metal and d<=5.:
            cross.append([j,inst,lab,seq,comp,atom.name,atom.element,atom.serial,
                          atom.alt,atom.occupancy,d,image])
        if inst in probe.receptor and not metal:
            continue
        kind=('metal' if metal else 'water' if entity=='Water' else 'polymer' if entity=='Polymer'
              else 'component')
        rows.append(dict(j=j,inst=inst,label=lab,seq=seq,pos=pos,comp=comp,name=atom.name,
                         element=atom.element,serial=atom.serial,alt=atom.alt,occ=atom.occupancy,
                         A=d,image=image,kind=kind,receptor=inst in probe.receptor))
    require(len(cross)==len(metals),'Missing metal neighbors')
    for x,y in zip(sorted(cross),metals):
        require(x[:10]==y[:10] and x[11]==y[11] and abs(x[10]-y[10])<=EPS,'Metal identity or distance')
    return sorted(rows,key=lambda a:(a['j'],a['inst'],a['serial']))


def signature(contacts,exact=False):
    # Keep atom-to-target multiplicity within an actual copy. Source IDs have no
    # meaning between depositions, but are essential when comparing two Apo fits.
    groups=defaultdict(list)
    for v in contacts:
        key=(v['inst'],v['label'],v['seq'],v['pos'],v['comp'])
        groups[key].append((v['j'],v['name'],v['element'],v['serial'] if exact else 0))
    return sorted((repr(key) if exact else key[-1],sorted(items)) for key,items in groups.items())


def contrast(hits,kind,cut,valid):
    if not valid or any(hits[k] is None for k in ('holo','core','pocket')):
        return 'limited'
    values=[]
    for k in ('holo','core','pocket'):
        v=[q for q in hits[k] if not q['image'] and q['kind']==kind and q['A']<=cut+EPS]
        if any(q['alt'] or q['occ']<.5 or abs(q['A']-cut)<=EPS for q in v):
            return 'conditional'
        values.append(v)
    h,c,p=values
    if signature(c,True)!=signature(p,True): return 'frame_dependent'
    if not h and not c: return 'unobserved'
    return 'same_profile' if signature(h)==signature(c) else 'different_profile'


def declared(r,side,model,serials):
    """Index deposited metalc rows by a unique raw endpoint, not by spatial proximity."""
    if not serials: return dict(status='no_selected_metal',rows=[])
    path=Path(r[side+'_path'])
    checked(path,model.pin)
    block=gemmi.cif.read(str(path)).sole_block()
    items=block.get_mmcif_category('_struct_conn.')
    columns='label_asym_id auth_asym_id auth_seq_id label_comp_id label_atom_id'.split()
    fields=['id','pdbx_PDB_model_num',*columns,'pdbx_PDB_ins_code','label_alt_id']
    ids=defaultdict(list)
    for row in block.find(['_atom_site.'+k for k in fields]):
        if int(row[1])==model.model:
            ids[tuple(gemmi.cif.as_string(v) for v in list(row)[2:])].append(int(row[0]))
    require(serials <= {k for a in ids.values() for k in a},'Missing selected metal ID')
    def endpoint(row,i):
        return tuple((row.get(f'ptnr{i}_'+k) or '') for k in columns)+(
               row.get(f'pdbx_ptnr{i}_PDB_ins_code') or '',row.get(f'pdbx_ptnr{i}_label_alt_id') or '')
    rows=[]
    for values in zip(*items.values()):
        v=dict(zip(items,values))
        if v['conn_type_id']!='metalc': continue
        ends=[endpoint(v,i) for i in (1,2)]
        matches=[ids.get(k,[]) for k in ends]
        if any(serials.intersection(m) for m in matches):
            rows.append(dict(id=v['id'],endpoints=ends,serials=matches,
                             unique=all(len(a)==1 for a in matches),
                             symmetry=[v.get(f'ptnr{i}_symmetry') for i in (1,2)],
                             stated_A=v.get('pdbx_dist_value')))
    return dict(status='raw_endpoint_only',selected=sorted(serials),rows=rows)


def local_quality(probe,points):
    """Only alternatives close enough to affect the finite receptor envelope."""
    radius=PADDING+PROBE+max(RADII.values())+EPS
    ids=probe.tree.query_ball_point(points,radius)
    alt,low=[],[]
    for ix in sorted({i for group in ids for i in group}):
        inst,i=probe.ids[ix]
        a=probe.model.atom_table[i][-1]
        if inst not in probe.receptor or (inst,a.serial) in probe.exclude: continue
        if a.alt: alt.append([inst,a.serial,a.alt])
        if a.occupancy<.5: low.append([inst,a.serial,a.occupancy])
    return dict(alt=alt,low=low,radius_A=radius)


def volume_delta(v):
    if v['status']!='local_receptor_envelope': return None
    return [v['apo_A3']-v['holo_A3'],v['apo_boundary_voxels']-v['holo_boundary_voxels']]


def agreement(deltas,index):
    if len(deltas)!=3 or any(v is None for v in deltas): return 'limited'
    signs={int(np.sign(v[index])) for v in deltas}
    if len(signs)!=1: return 'frame_dependent'
    return {-1:'less_in_apo',0:'equal_count',1:'more_in_apo'}[signs.pop()]


def footprint(probe,xyz,arms,core,before):
    if not arms: return dict(status='unresolved',source=before['status'],contacts=None)
    predictions=[f.apply(xyz) for f in arms]
    require(len(arms)==2 and np.max(np.abs(np.asarray(predictions)-before['projected']))<EPS,
            'Local projection mismatch')
    center=core.apply(xyz) if core else None
    found=[]
    for j,v in enumerate(probe.tree.query_ball_point(predictions[0],1.8+EPS)):
        for ix in sorted(v):
            inst,i=probe.ids[ix]
            _,pos,author,name,entity,a=probe.model.atom_table[i]
            if inst not in probe.receptor or a.alt or a.occupancy<.5 or entity!='Polymer': continue
            distances=[float(np.linalg.norm(p[j]-probe.tree.data[ix])) for p in predictions]
            if max(distances)>=1.8: continue
            d=None if center is None else float(np.linalg.norm(center[j]-probe.tree.data[ix]))
            found.append(dict(j=j,receptor=[inst,pos,author,name,a.name,a.serial],arms_A=distances,
                              core_A=d,boundary=any(abs(q-1.8)<=EPS for q in distances+([d] if d is not None else []))))
    require(sorted((z['j'],z['receptor']) for z in found)==
            sorted((z['target'],z['receptor']) for z in before['contacts']),'Contact identity')
    def repeated(contacts):
        return len({x['j'] for x in contacts})>=2 and len({(x['receptor'][0],x['receptor'][-1]) for x in contacts})>=2
    require(repeated(found)==(before['status']=='repeated_overlap'),'Changed overlap')
    common=[z for z in found if z['core_A'] is not None and z['core_A']<1.8-EPS and not z['boundary']]
    return dict(status=before['status'],contacts=found,also_core=repeated(common) if core else None,
                single=bool(found and not repeated(found)))


def enrich(record,a,cache):
    assignment=identity(record)
    require(record['motion']=='measured' and a['assignment']==assignment,'Restricted or different copy')
    e=record['evidence']
    r,t,ha,placement=e['source'],e['target'],e['HA'],e['placement']
    h=json.loads(r['holo_identity'])
    hm=cache.model(r,'holo',h['model_scope'][0])
    am=cache.model(r,'apo',r['apo_model'])
    for pair in e['register']['pairs']:
        hm.receptor(pair['holo'])
        am.receptor(pair['apo'])
    xyz=np.asarray(t['xyz'])
    original=hm.target(h,e['original_members'])
    require(original['atoms']==t['atoms'] and np.max(np.abs(original['xyz']-xyz))<EPS,'Target changed')
    exclude={(t['members'][z[0]]['identity'][0],z[4]) for z in t['atoms']}
    hp=Neighborhood(hm,h['assembly'],assignment,exclude)
    ap=Neighborhood(am,r['apo_assembly'],assignment.values())
    core=frame(ha['fits']['core'])
    pocket=frame(ha['fits']['pocket'])
    arms=[frame(z) for z in placement.get('arms',[])]
    require(len(arms) in (0,2) and all(arms),'Unpaired projections')
    frames={'core':core,'pocket':pocket}
    hits={'holo':near(hp,xyz,e['metals']['holo'])}
    for k,f in frames.items(): hits[k]=near(ap,f.apply(xyz) if f else None,e['metals'][k])
    c=Counter()
    valid=not (a['target']['alt'] or a['target']['low']) and all(
          ha['projection']['by_frame'][k]['status']=='observed' for k in frames)
    profiles={}
    for kind in ('metal','component','polymer','water'):
        for cut in (2.5,5.):
            key=kind+'_'+str(cut)
            profiles[key]=contrast(hits,kind,cut,valid)
            c[key+'_'+profiles[key]]+=1
    metal_ids={k:{v['serial'] for v in rows or [] if v['kind']=='metal'} for k,rows in hits.items()}
    metal_ids['holo'].update(z[4] for z in t['atoms'] if gemmi.Element(z[3]).is_metal)
    declarations=dict(holo=declared(r,'holo',hm,metal_ids['holo']),
                      apo=declared(r,'apo',am,metal_ids['core']|metal_ids['pocket']))
    for z in declarations.values():
        c['metalc_rows']+=len(z['rows'])
        c['metalc_unique']+=sum(v['unique'] for v in z['rows'])
    c['with_metal_declaration']+=int(any(z['rows'] for z in declarations.values()))
    for rows in hits.values():
        for v in rows or []:
            if v['A']<=5.: c[('image_' if v['image'] else 'assembly_')+v['kind']+'_hits']+=1
    window=Window(xyz,hp)
    check=window.measure(ap,core)
    require(check==ha['space'],'Wrong finite window or core projection')
    observations={'core':check}
    quality={'holo':local_quality(hp,xyz)}
    if core: quality['core']=local_quality(ap,core.apply(xyz))
    for i,f in enumerate(arms):
        key='local'+str(i)
        observations[key]=window.measure(ap,f)
        quality[key]=local_quality(ap,f.apply(xyz))
    deltas={k:volume_delta(z) for k,z in observations.items()}
    free,edge=(agreement(list(deltas.values()),i) for i in (0,1))
    risks=list(a['registration']['issues'])
    if a['target']['alt'] or a['target']['low']: risks.append('conditional_target')
    for key in ('alt','low'):
        if any(v[key] for v in quality.values()): risks.append('local_'+key)
    if any('partial_side' in q['flags'] or 'partial_backbone' in q['flags'] or
           'not_comparable' in q['flags'] for q in a['pocket'].values()): risks.append('partial_site')
    if any(not q['identical_sequence'] for q in a['construct']): risks.append('sequence_difference')
    if any(v is None for v in deltas.values()): risks.append('no_envelope')
    if not all(q.crystal for q in (hp,ap)): risks.append('crystal_unchecked')
    c.update('risk_'+k for k in risks)
    c['volume_'+free]+=1
    c['edge_'+edge]+=1
    overlap=footprint(ap,xyz,arms,core,placement)
    c['overlap_'+overlap['status']]+=1
    c['single_contact']+=int(overlap.get('single',False))
    c['repeated_also_core']+=int(bool(overlap.get('also_core')))
    if overlap['status']=='repeated_overlap':
        c['overlap_volume_'+free]+=1
        if free=='less_in_apo' and edge=='less_in_apo': c['overlap_both_less']+=1
    return dict(counts=dict(c),profiles=profiles,hits=hits,declarations=declarations,
                crystal_checked=[hp.crystal,ap.crystal],risks=risks,footprint=overlap,
                window=dict(spacing_A=SPACING,probe_A=PROBE,padding_A=PADDING,quality=quality,
                            observations=observations,apo_minus_holo_A3_edge_voxels=deltas,
                            volume=free,edge=edge),scope='observed_geometry_only')
