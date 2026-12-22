"""Descriptive Holo-to-Apo diagnostics on one frozen aphcp-native-1 observation."""
from collections import Counter
from itertools import combinations
import json

import numpy as np
from scipy.spatial import cKDTree

from triplet_manifest import chain_map, check_map
from triplet_motion_math import Frame, fit, rms, angle
from triplet_sources import require

FORMAT = 'aphcp-science-1'
SCOPE = 'STAGED_STRUCTURAL_ONLY'
EPS = 1e-6


def identity(record):
    e = record['evidence']
    r, reg = e['source'], e['register']
    for k in ('sid', 'pid', 'qualified_no'):
        require(record[k] == r[k] == reg[k], 'Wrong observation '+k)
    require(reg['record_no'] == r['record_no'] and record['flags'] == reg['flags'], 'Source row')
    require(record['scope'] == r['structural_use'] == e['scope']['eligibility'] == SCOPE
            and e['scope']['direction'] == 'Holo_to_Apo', 'Changed use or direction')
    pairs = reg['pairs']
    corr = json.loads(r['correspondence'])
    assignment = {x['holo']['instance']:x['apo']['instance'] for x in pairs}
    h = json.loads(r['holo_identity'])
    require(h['source_sha256']==r['holo_sha'], 'Wrong Holo source')
    for pair in pairs:
        for side,assembly,model in (('holo',h['assembly'],h['model_scope'][0]),
                                    ('apo',r['apo_assembly'],r['apo_model'])):
            v=pair[side]
            require((v['assembly'],v['model'])==(assembly,model) and
                    v['instance'].partition('.')[2]==v['label'], 'Wrong registered copy')
    require(len(pairs) == len(corr) == len(assignment) == len(set(assignment.values())) > 0
            and assignment == dict(corr) and set(assignment) == {x[0] for x in h['binding_instances']}
            and set(assignment.values()) == set(json.loads(r['apo_chains'])), 'Wrong chain assignment')
    # A restricted observation has no fitted states to catch a coordinated copy swap.
    require('observation' in r and 'mapped_site' in r and 'mapped_site' in reg, 'Missing copy evidence')
    obs = json.loads(r['observation'])
    expected, _ = chain_map([x[0] for x in h['binding_instances']], obs)
    require(dict(expected) == assignment and str(obs['assembly']) == r['apo_assembly']
            and obs['model'] == r['apo_model'], 'Wrong source observation')
    require(sorted([p['holo'][k] for k in ('instance','label','operator')] for p in pairs)
            == sorted(h['binding_instances']), 'Wrong Holo binding copy')
    require(reg['mapped_site'] == json.loads(r['mapped_site']), 'Wrong pocket register')
    check_map(expected, reg['mapped_site'])
    require([m['identity'] for m in e['target']['members']] == h['target_residue_instances'], 'Target identity')
    limited = bool(record['flags'] & 255)
    require(record['motion'] == ('limited' if limited else 'measured') and
            e['scope']['full_register'] == (not limited), 'Restriction mismatch')
    if limited:
        require(e['restriction']['flags'] == record['flags'] and not set(e).intersection(
            {'HA','metals','guard_HA','layout','holo_state','apo_state','placement','holo_environment'}), 'Restricted measurement')
        return assignment
    key = f"{r['pid']}.{r['qualified_no']}"
    ha = e['HA']
    require('restriction' not in e and ha['assignment'] == assignment and
            ha['source'] == e['holo_state']['key'] == 'H' and
            ha['target'] == e['apo_state']['key'] == e['placement']['key'] == key, 'Reversed or stale HA')
    for side in ('holo','apo'):
        state = e[side+'_state']
        require(state['source_sha'] == r[side+'_sha'] and set(state['chains']) == set(assignment), 'Wrong chains')
        for pair in pairs:
            c = state['chains'][pair['holo']['instance']]
            require(all(c[k] == pair[side][k] for k in ('model','assembly','instance','operator','label','chain_id')),
                    'Wrong chain, model, assembly or operator')
    return assignment


def frame(obj):
    if 'rotation' not in obj:
        return None
    r,t = np.asarray(obj['rotation']),np.asarray(obj['translation'])
    require(r.shape == (3,3) and t.shape == (3,) and np.isfinite(t).all() and
            abs(np.linalg.det(r)-1) < 1e-7 and np.linalg.norm(r.T@r-np.eye(3)) < 1e-7, 'Improper frame')
    return Frame(r,t)


def axis(e):
    lay = e['layout']
    n = len(lay['names'])
    arrays = []
    for side in ('holo_state','apo_state'):
        state = e[side]
        a = np.full((n,3), np.nan)
        ids = state['ca_index']
        require(all(0 <= i < n for i in ids) and sorted(set(ids)) == ids, 'Axis indices')
        a[ids] = np.asarray(state['ca']).reshape((-1,3))
        require(np.isfinite(a[ids]).all(), 'Bad CA')
        arrays.append(a)
    x,y = arrays
    good = np.isfinite(x[:,0]) & np.isfinite(y[:,0])
    site = np.zeros(n,bool)
    site[lay['pocket']] = True
    require(np.packbits(good,bitorder='little').tobytes().hex() == e['HA']['ca_mask']
            and int((good & site).sum()) == e['HA']['pocket_n'], 'Changed CA mask')
    for key,mask in [('core',good & ~site),('global',good),('pocket',good & site)]:
        require(np.packbits(mask,bitorder='little').tobytes().hex()==e['HA']['fits'][key]['mask'],
                'Changed fit mask')
    return x,y,good,site


def blocked_fit(x,y,ids,points,base):
    """Omit contiguous quarters of ordered common anchors. Do not select a best fit."""
    if base is None or len(ids) < 12:
        return dict(n=len(ids),status='no_fit' if base is None else 'few_anchors', folds=[])
    rows = []
    for block in np.array_split(ids,4):
        train = ids[(ids < block[0]) | (ids > block[-1])]
        action,meta = fit(x[train],y[train])
        item = dict(first=int(block[0]),last=int(block[-1]),held=len(block),status=meta['status'])
        if action is not None:
            delta = np.linalg.norm(action.apply(points)-base.apply(points),axis=1)
            item.update(heldout_A=rms(action.apply(x[block])-y[block]),max_target_A=float(delta.max()),
                        train_A=meta['anchor_rmsd'],rotation_deg=angle(action.r@base.r.T))
        rows.append(item)
    if any(v['status'] != 'fit' for v in rows):
        return dict(n=len(ids),status='incomplete',folds=rows)
    peak = max(v['max_target_A'] for v in rows)
    return dict(n=len(ids),folds=rows,max_target_A=peak,max_heldout_A=max(v['heldout_A'] for v in rows),
                status='boundary' if abs(peak-1) <= EPS else 'sensitive' if peak>1 else 'within_1A')


def register_check(e,x,y,good,pocket):
    ha = e['HA']
    core = np.flatnonzero(good & ~pocket)
    points = np.asarray(e['target']['xyz'])
    actions = {name:frame(meta) for name,meta in ha['fits'].items()}
    t = actions['core']
    blocks = blocked_fit(x,y,core,points,t)
    shifts = {}
    if t is not None:
        for name,f in actions.items():
            if name != 'core' and f is not None:
                shifts[name] = rms(f.apply(points)-t.apply(points))
    arms = e['placement'].get('arms',[])
    local = None
    if len(arms)==2 and t is not None:
        local = max(float(np.linalg.norm(frame(a).apply(points)-t.apply(points),axis=1).max()) for a in arms)
    issues = []
    if ha['fits']['core']['status']!='fit':
        issues.append('core_'+ha['fits']['core']['status'])
    if blocks['status'] != 'within_1A':
        issues.append('blocks_'+blocks['status'])
    if local is None or local >= 1-EPS:
        issues.append('no_local_check' if local is None else 'local_core_disagreement')
    if ha['fits']['core'].get('missing_chain_support'):
        issues.append('unsupported_chain')
    if (pocket & ~good).any():
        issues.append('partial_pocket')
    return dict(blocks=blocks, target_rms_from_core_A=shifts, local_core_max_A=local,
                global_anchor_A=ha['fits']['global'].get('anchor_rmsd'),
                core_anchor_A=ha['fits']['core'].get('anchor_rmsd'),
                pocket_anchor_A=ha['fits']['pocket'].get('anchor_rmsd'),issues=issues)


def interface(x,y,left,right,cut=8.):
    """Union of inter-chain CA pairs within cut on either side, same observed mask."""
    if not len(left) or not len(right):
        return dict(status='missing_side',pairs=None)
    pairs = set()
    for z in (x,y):
        adjacent = cKDTree(z[left]).query_ball_tree(cKDTree(z[right]),cut+EPS)
        pairs.update((int(left[i]),int(right[j])) for i,js in enumerate(adjacent) for j in js)
    rows = []
    totals = Counter()
    for i,j in sorted(pairs):
        a,b = (float(np.linalg.norm(z[i]-z[j])) for z in (x,y))
        kind = ('boundary' if min(abs(a-cut),abs(b-cut)) <= EPS else
                'lost' if b>cut else 'gained' if a>cut else 'retained')
        totals[kind] += 1
        rows.append([i,j,a,b,kind])
    return dict(status='common_ca',pairs=rows,counts=dict(totals),cut_A=cut)


def chains(e,x,y,good):
    regions = e['layout']['regions']
    motion = e['HA'].get('chain_motion',{})
    results = []
    for a,b in combinations(sorted(regions),2):
        ids = []
        issues = []
        for name in (a,b):
            lo,hi = regions[name]
            ids.append(np.flatnonzero(good[lo:hi])+lo)
            body = motion['bodies'][name]
            if body['status']!='fit' or body['n'] < 6 or body.get('anchor_rmsd',0)>1.5:
                issues.append('weak_body:'+name)
            if len(ids[-1]) != hi-lo:
                issues.append('partial:'+name)
        rel, = [v for v in motion['relative'] if set(v['pair'])=={a,b}]
        results.append(dict(pair=rel['pair'],issues=issues,relative_status=rel['status'],
                            degrees=rel.get('degrees'),shift_A=rel.get('max_centroid_shift'),
                            separation_delta_A=rel.get('delta_separation'),
                            body_fit_A=[motion['bodies'][i].get('anchor_rmsd') for i in rel['pair']],
                            interface=interface(x,y,*ids)))
    return results


def constructs(reg):
    out = []
    for pair in reg['pairs']:
        h,a = pair['holo'],pair['apo']
        x,y = h['deposited'],a['deposited']
        row = dict(holo=h['instance'],apo=a['instance'],lengths=[len(x),len(y)],
                   identical_sequence=x==y,method=pair['method'],nopt=pair['nopt'],conflicts=pair['conflicts'])
        if not reg['flags'] & 255:
            mapped = [(i+k,j+k) for i,j,n in pair['segments'] for k in range(n)]
            require(len({i for i,j in mapped}) == len(mapped) == len({j for i,j in mapped}) and
                    all(1<=i<=len(x) and 1<=j<=len(y) for i,j in mapped),'Invalid segments')
            row.update(unmapped=[len(x)-len(mapped),len(y)-len(mapped)],
                       substitutions=[[i,j,x[i-1],y[j-1]] for i,j in mapped if x[i-1]!=y[j-1]],
                       unobserved=[sum(str(i) not in h['observations'] for i,j in mapped),
                                   sum(str(j) not in a['observations'] for i,j in mapped)])
        out.append(row)
    return out


def residue_metrics(e,x,y,good):
    ha,guard = e['HA'],e['guard_HA']
    ids = np.flatnonzero(good)
    ca = dict(axis=ids.tolist(),expected=len(x),missing=np.flatnonzero(~good).tolist(),
              ambiguous_by_side=[e[k]['ca_ambiguous'] for k in ('holo_state','apo_state')])
    for name in ('global','core'):
        f = frame(ha['fits'][name])
        ca[name+'_A'] = None if f is None else np.linalg.norm(y[ids]-f.apply(x[ids]),axis=1).round(6).tolist()
    local = {}
    for i in e['layout']['pocket']:
        k = str(i)
        h,a = (e[state]['pocket'].get(k) for state in ('holo_state','apo_state'))
        atoms = [row for res in (h,a) if res for row in res['atoms']]
        opts = ha['local'][k].get('comparisons',[])
        g = guard['side_evidence'].get(k)
        if g is None:
            require(opts,'Missing side evidence')
            g = dict(status='not_applicable' if (h or {}).get('comp')=='GLY' else 'no_witness')
        flags = []
        if not good[i]: flags.append('ca_not_common')
        if not opts: flags.append('not_comparable')
        if any(z[3] for z in atoms): flags.append('alternate')
        if any(z[4]<.5 for z in atoms): flags.append('low_occupancy')
        if any(not q['backbone_complete'] for q in opts): flags.append('partial_backbone')
        if any(q['sidechain']['status']=='partial' for q in opts): flags.append('partial_side')
        if any(q['sidechain']['status']=='nonstandard' for q in opts): flags.append('unknown_side')
        if g.get('boundary'): flags.append('boundary')
        if (h or {}).get('comp') in ('VAL','LEU','PHE','TYR','ASP','GLU','ARG'):
            flags.append('check_terminal_permutation')
        values = []
        for q in opts:
            side = q['sidechain']
            v = q['backbone'].get('core',{}).get('ca_vector')
            values.append(dict(alt=[q['source'],q['target']],ca_core_vector_A=v,
                               bb_core_A=q['backbone'].get('core',{}).get('backbone_rmsd'),
                               phi_psi_deg=q['phi_psi_delta'],raw_chi_deg=side.get('raw_chi_change'),
                               side_core_A=side.get('rmsd'),permutation=side.get('permutation'),
                               chi_deg=side.get('chi_change'),status=side['status']))
        local[k] = dict(labels=[u.get('label_seq') if u else None for u in (h,a)],flags=flags,
                        components=[u.get('comp') if u else None for u in (h,a)],
                        min_occ=min((z[4] for z in atoms),default=None),status=g['status'],
                        strict=g.get('first_torsion_witness',[]),options=values)
    require(sorted(int(k) for k,v in local.items() if v['strict']) == guard['first_torsion_positions'],
            'Wrong strict evidence')
    return ca,local


def links(e):
    t = e['target']
    chem = e['chemistry']
    evidence = chem['member_links']
    members = t['members']
    ids = t['atoms']
    raw = {(s['source']['id'],s['source']['kind'],tuple(int(u['id']) for u in s['source']['ends']))
           for s in chem['links'] if s['source']['kind'].startswith('covale') or s['source']['kind']=='disulf'}
    rows = []
    for kind in ('explicit','adjacent_CN'):
        for z in evidence[kind]:
            i,j = z['atoms']
            require(0<=i<len(ids) and 0<=j<len(ids) and [ids[i][0],ids[j][0]]==z['members']
                    and ids[i][0]!=ids[j][0], 'Connection endpoints')
            d = float(np.linalg.norm(np.subtract(t['xyz'][i],t['xyz'][j])))
            require(abs(d-z['distance_A'])<EPS,'Link length')
            if kind=='explicit':
                require((z['id'],z['kind'],(ids[i][4],ids[j][4])) in raw,'Wrong deposited link')
            else:
                require(ids[i][1]=='C' and ids[j][1]=='N' and 1.1<=d<=1.8 and
                        members[ids[i][0]]['identity'][0]==members[ids[j][0]]['identity'][0], 'Bad adjacent CN')
            rows.append(dict(kind=kind,atoms=[i,j],members=z['members'],distance_A=d,
                             conditional=any(ids[q][2] or ids[q][5]<.5 for q in (i,j))))
    reached={0}
    for _ in members:
        for item in rows:
            if reached.intersection(item['members']): reached.update(item['members'])
    require(sorted(set(range(len(members)))-reached)==evidence['unreached'],'Disconnected members')
    return dict(n=len(members),links=rows,unreached=evidence['unreached'],
                dictionary_unassessed=[i for i,m in enumerate(members) if m['missing_in_dictionary_comparison'] is None],
                dictionary_difference=[i for i,m in enumerate(members) if m['missing_in_dictionary_comparison']],
                alt=t['has_alt'],low=any(z[5]<.5 for z in ids))


def annotate(record):
    """Use the first return value of triplet_native_read.get. No lookup by similarity."""
    assignment = identity(record)
    e = record['evidence']
    result = dict(format=FORMAT,assignment=assignment,target=links(e),construct=constructs(e['register']),
                  motion=record['motion'],flags=record['flags'],direction='Holo_to_Apo')
    if record['motion']=='limited':
        result['restriction'] = e['restriction']['reason']
        return result
    x,y,good,pocket = axis(e)
    ca,local = residue_metrics(e,x,y,good)
    result.update(registration=register_check(e,x,y,good,pocket),ca=ca,pocket=local,
                  chain_pairs=chains(e,x,y,good))
    return result
