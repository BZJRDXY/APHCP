"""Research-only evidence against collapsing two observations into one.

The flagger does not merge, rank, confer apo status, or classify a cryptic pocket.
Lengths in angstroms. Indices refer to the frozen Holo axis in the source record.
"""
from itertools import combinations
import numpy as np
from scipy.spatial import cKDTree

from triplet_motion_math import BACKBONE, SIDE, fit, side_measure, RING
from triplet_sources import require

# Numerical repeatability only, never a wider definition of a strong witness.
POSITION_EPS = 1e-6
ANGLE_EPS = 1e-5


def support_pair(x, y, ids, distances, points, trim):
    """Rebuild two independent, non-pocket placements. Keep rejected support visible."""
    if len(ids) < (24 if trim else 12):
        return None, "few_anchors"
    frames, records = [], []
    for arm in (ids[::2], ids[1::2]):
        initial = len(arm)
        transform, info = fit(x[arm], y[arm])
        if transform is None:
            return None, info["status"]
        if trim:
            residual = np.linalg.norm(transform.apply(x[arm])-y[arm], axis=1)
            arm = arm[residual <= 2.5]
            if len(arm) < max(8, .6*initial) or np.count_nonzero(distances[arm] <= 18) < 3:
                return None, "lost_local_support"
            transform, info = fit(x[arm], y[arm])
        if transform is None or info["anchor_rmsd"] > 1.5:
            return None, "poor_fit"
        records.append(dict(indices=arm.tolist(), initial=initial, rmsd=info["anchor_rmsd"],
                            **transform.record()))
        frames.append(transform.apply(points))
    spread = float(np.linalg.norm(frames[0]-frames[1],axis=1).max())
    if spread > 1.:
        return None, "unstable_projection"
    return (frames, records, spread), None


def receptor_atoms(model, assembly, copies):
    """Unambiguous receptor heavy atoms for repeatable, positive contact witnesses only."""
    points, identifiers = [], []
    for inst in sorted(copies):
        lab, _, t = model.assembly(assembly)[inst]
        for i in model.indices[lab]:
            _, pos, auth, comp, ent, a = model.atom_table[i]
            if a.alt or a.occupancy < .5 or ent != "Polymer":
                continue
            points.append(t.apply(a.xyz))
            identifiers.append([inst,pos,auth,comp,a.name,a.serial])
    return np.asarray(points), identifiers


def witness(placements, atoms, ids):
    """The same target/receptor atom pair must be close under both placements."""
    require(len(placements)==2 and placements[0].shape==placements[1].shape, "Need two placements")
    require(len(atoms)==len(ids), "Receptor identities")
    if not len(atoms):
        return dict(status="no_receptor_observations", contacts=[])
    contacts, receptor, target = [], set(), set()
    tree = cKDTree(atoms)
    for i, hits in enumerate(tree.query_ball_point(placements[0], 1.8)):
        for j in sorted(hits):
            ds = [float(np.linalg.norm(p[i]-atoms[j])) for p in placements]
            if max(ds) < 1.8:
                target.add(i)
                receptor.add((ids[j][0],ids[j][-1]))
                contacts.append(dict(target=i, receptor=ids[j], distances=ds,
                                     kind="backbone" if ids[j][4] in (*BACKBONE,"OXT") else "sidechain"))
    return dict(status="repeated_overlap" if min(len(target),len(receptor))>=2 else "below_witness",
                contacts=contacts, target_atoms=len(target), receptor_atoms=len(receptor))


def placement(layout, holo, state, target, model, assembly, eligible=None):
    """Return only a local geometric observation. An empty hit list is never proof of vacancy."""
    xyz = target["xyz"]
    require(len(xyz)==len(target["atoms"]) and np.isfinite(xyz).all(), "Invalid target")
    status = dict(key=state.key, status="unresolved", attempts={}, scope="geometry_only")
    if len(xyz)<3 or target["has_alt"] or any(a[-1]<.5 for a in target["atoms"]):
        status["reason"]="alternative_or_low_occupancy_target"
        return status
    valid = holo.valid & state.valid & ~layout.mask
    if eligible is not None:
        valid &= eligible
    dist = np.full(len(valid),np.inf)
    dist[valid]=cKDTree(xyz).query(holo.ca[valid])[0]
    valid &= dist>=7
    atoms, names = receptor_atoms(model,assembly,state.instances.values())
    for method, trim in (("shell",False),("trimmed",True)):
        ids = np.flatnonzero(valid if trim else valid & (dist<=18))
        candidate, reason = support_pair(holo.ca,state.ca,ids,dist,xyz,trim)
        if reason:
            status["attempts"][method]=reason
            continue
        points, arms, spread = candidate
        hit = witness(points,atoms,names)
        status["attempts"][method]=hit["status"]
        status.update(method=method, projected=np.array(points), spread=spread, arms=arms,
                      members=[a[0] for a in target["atoms"]], **hit)
        return status
    status["reason"]="no_stable_support"
    return status


def distance_interval(a, b):
    low,high = float(b.min()-a.max()),float(b.max()-a.min())
    for shift, near, direction in ((low,a.max(),"away"),(-high,b.max(),"toward")):
        if shift>=1.5-POSITION_EPS and near<=4+POSITION_EPS:
            result=dict(direction=direction,lower=low,upper=high)
            if abs(shift-1.5)<=POSITION_EPS or abs(near-4)<=POSITION_EPS:
                result["boundary"]=True
            return result
    return None


def distance_effects(x, y, before, after, groups=None):
    """Compare like members, even if a different member masks the nearest distance."""
    if before is None or after is None:
        return None, []
    a,b = [np.linalg.norm(z-p,axis=2) for z,p in [(before,x),(after,y)]]
    whole = distance_interval(a.min(axis=1),b.min(axis=1))
    effects = []
    if groups and len(groups)>1:
        for member, idx in groups.items():
            effect = distance_interval(a[:,idx].min(axis=1),b[:,idx].min(axis=1))
            if effect and (effect.get("boundary") or not whole or effect["direction"]!=whole["direction"]):
                effects.append(dict(member=member,**effect))
    return whole,effects


def target_distance(x, y, before, after):
    return distance_effects(x,y,before,after)[0]


def rotamer(left, right, before, after, prior=None, groups=None):
    """Local, backbone-conditioned torsion and distal atom evidence.

    A large torsion alone or an exchange of indistinguishable atom labels
    cannot establish a gate. Uncertain chemistry stays unresolved.
    """
    if not left or not right or left.name!=right.name or left.name not in SIDE:
        return dict(status="unresolved_identity")
    name = left.name
    if not SIDE[name]:
        return dict(status="not_applicable")
    if (len(left.states)!=1 or len(right.states)!=1 or
            any(a.alt or a.occupancy<.5 for p in (left,right) for a in p.raw)):
        return dict(status="conditional_atoms")
    x, y = next(iter(left.states.values())),next(iter(right.states.values()))
    if not all(k in x and k in y for k in BACKBONE+SIDE[name]):
        return dict(status="partial_side_or_backbone")
    t,info = fit(*(np.array([s[k] for k in BACKBONE[:3]]) for s in (x,y)))
    if t is None or info["anchor_rmsd"]>.35+POSITION_EPS:
        return dict(status="unstable_local_frame")
    safe = left.ring_safe and right.ring_safe
    # For non-rings the raw angle difference is intrinsic and independent of
    # the reference frame. The ring assignment itself depends on the fit.
    if prior is not None and name not in ("PHE","TYR"):
        side = {"permutation":"identity","chi_change":prior["raw_chi_change"]}
    else:
        side = side_measure(name,x,y,t,safe)
    if side["permutation"]=="coupled_ring":
        y = {k:y[RING.get(k,k)] for k in y}
    # Only accept invariant distal witnesses when the exchange of terminal
    # atom names could explain a large change by itself.
    exchange = {"ASP":{"OD1","OD2"}, "GLU":{"OE1","OE2"}, "ARG":{"NH1","NH2"},
                "LEU":{"CD1","CD2"}, "VAL":{"CG1","CG2"}}.get(name,set())
    if name in ("PHE","TYR") and not safe:
        exchange = set(RING)
    chi = side["chi_change"]
    informative = chi[:]
    if name in ("ASP","GLU","LEU","VAL") or (name in ("PHE","TYR") and not safe):
        informative = informative[:-1]
    large = [i+1 for i,z in enumerate(informative) if z is not None and abs(z)>60+ANGLE_EPS]
    boundary = []
    if abs(info["anchor_rmsd"]-.35)<=POSITION_EPS:
        boundary.append("local_backbone")
    chi_boundary = [i+1 for i,z in enumerate(informative)
                    if z is not None and abs(abs(z)-60)<=ANGLE_EPS]
    if chi_boundary:
        boundary.append("chi")
    # A marginal torsion must not invalidate a different, well-resolved torsion.
    frame_boundary = "local_backbone" in boundary or (bool(chi_boundary) and not large)
    result = dict(status="no_witness", backbone_rmsd=info["anchor_rmsd"],
                  permutation=side["permutation"], large_chi=large, chi_change=chi, atoms=[])
    # A short side chain can turn far without moving two angstroms. A long one
    # can move its tip substantially without any individual 60-degree change.
    ambiguous = any(z is None or abs(z)>60+ANGLE_EPS for z in chi) and not large
    strict, short, lever = [], [], []
    result["distal"] = []
    transfers = []
    for k in SIDE[name]:
        if k in exchange or k=="CB":
            continue
        movement = float(np.linalg.norm(t.apply(x[k])-y[k]))
        effect, members = distance_effects(x[k],y[k],before,after,groups)
        if members:
            transfers.append(dict(atom=k,effects=members))
        if any(m.get("boundary") for m in members):
            boundary.append("member:"+k)
        if (frame_boundary or (effect and effect.get("boundary")) or
                abs(movement-2)<=POSITION_EPS):
            boundary.append(k)
            continue
        if not large and movement<2. and not effect:
            continue
        evidence = dict(name=k, displacement=movement, target_effect=effect)
        result["distal"].append(evidence)
        if not large:
            if effect and movement>=2.:
                lever.append(k)
        elif movement>=2.:
            result["atoms"].append(evidence)
            # An independent first-torsion control must not depend on the
            # decision to exchange a ring or on a terminal methyl label.
            if (effect and 1 in large and name not in ("VAL","LEU")
                    and not (name in ("PHE","TYR") and k in RING)):
                strict.append(k)
        elif effect:
            short.append(k)
    result["first_torsion_witness"] = strict
    result["short_target_effect"] = short
    result["distal_target_effect"] = lever
    result["member_effects"] = transfers
    result["boundary"] = boundary
    if chi_boundary:
        result["boundary_chi_indices"] = chi_boundary
    if result["atoms"]:
        result["status"] = ("target_facing_change" if any(a["target_effect"] for a in result["atoms"])
                            else "local_rotation")
    elif short:
        result["status"] = "short_target_effect"
    elif lever:
        result["status"] = "distal_target_effect"
    elif boundary:
        result["status"] = "numeric_boundary"
    elif transfers:
        result["status"] = "member_distance_only"
    elif ambiguous:
        result["status"] = "ambiguous_angle_or_symmetry"
    elif not large and any(ev["target_effect"] for ev in result["distal"]):
        # Relative distance can change through the reference frame alone.
        result["status"] = "projection_distance_only"
    return result


def small_by_ca(result, threshold):
    """A deliberately simple comparator, never a deduplication decision."""
    v = [result["fits"][name].get("anchor_rmsd") for name in ("global","pocket")]
    return None if None in v else max(v)<=threshold


def check_proposed_group(keys, representative, comparisons, threshold):
    """Audit a proposed view. One score per unordered edge on a common mask.

    comparisons maps sorted endpoint tuples to (distance or None, mask ID, guard result).
    Does not create clusters or remove observations.
    """
    require(len(keys)==len(set(keys)) and representative in keys and threshold>0,"Group identity")
    blockers, masks = [], set()
    center, maximum, worst = True, None, None
    for a,b in combinations(sorted(keys),2):
        value, mask, guard = comparisons.get((a,b),(None,None,{}))
        if mask is not None:
            masks.add(mask)
        measured = value is not None and np.isfinite(value) and value>=0 and mask is not None
        if representative in (a,b) and (not measured or value>threshold):
            center = False
        if measured and (maximum is None or value>maximum):
            maximum, worst = value, (a,b)
        if not measured or value>threshold or guard.get("decision")!="no_trigger":
            blockers.append((a,b))
    return dict(center_covers=center and len(masks)==1, max_measured=maximum, endpoints=worst,
                blocked=blockers, consistent_mask=len(masks)==1,
                scope="diagnostic_only")


def mask_sensitivity(left, right, holo, pair_fit=None):
    """Compare the same two states on both a pair mask and a three-way mask."""
    common = left.valid & right.valid
    masks = (common, common & holo.valid)
    if pair_fit is None:
        _, pair_fit = fit(left.ca[common], right.ca[common])
    else:
        require(pair_fit["mask"]==np.packbits(common,bitorder="little").tobytes().hex(),
                "Global fit mask changed")
    triple = pair_fit
    if not np.array_equal(common,masks[1]):
        _, triple = fit(left.ca[masks[1]],right.ca[masks[1]])
    return dict(pair_n=int(common.sum()), triple_n=int(masks[1].sum()),
                pair_A=pair_fit.get("anchor_rmsd"), triple_A=triple.get("anchor_rmsd"),
                omitted=np.flatnonzero(common & ~holo.valid).tolist())


def measured_target(holo, target):
    """Actual ligand position for the reference side of an HA comparison."""
    if target["has_alt"] or any(a[-1]<.5 for a in target["atoms"]):
        return dict(key=holo.key, status="unresolved")
    return dict(key=holo.key, status="holo_target",
                members=[a[0] for a in target["atoms"]],
                projected=np.stack([target["xyz"],target["xyz"]]))


def assess(layout, left, right, result, before, after, holo=None):
    """Conservative evidence to *keep* observations. No automatic merge even if clear."""
    require((left.key,right.key)==(result["source"],result["target"]), "Wrong motion direction")
    require(before["key"]==left.key and after["key"]==right.key, "Wrong projection key")
    reasons, unknown = set(), set(result["flags"])
    fixed = result["fixed"]
    fits = result["fits"]
    if fixed["n"]!=result["expected_n"]:
        unknown.add("fixed_pocket_incomplete")
    sensitivity = None
    if holo is not None:
        sensitivity = mask_sensitivity(left,right,holo,fits["global"])
        if sensitivity["omitted"]:
            full, reduced = sensitivity["pair_A"], sensitivity["triple_A"]
            local_fit = fits["pocket"].get("anchor_rmsd")
            if None in (full,reduced,local_fit):
                unknown.add("limited_common_support")
            else:
                flips = [v for v in (.5,1.,2.) if local_fit<=v and (full<=v)!=(reduced<=v)]
                sensitivity["ca_threshold_changes"] = flips
                if flips:
                    unknown.add("mask_sensitive")
    for tag in ("global","pocket"):
        value = fits[tag].get("anchor_rmsd")
        if value is not None and value>=2.0:
            reasons.add(tag+"_large")
    # The fixed fit can be evaluated on two distinct sets. Preserve the
    # pair-visible measurement separately and score the fixed arm only on its mask.
    for tag in ("core","fixed_core"):
        peak = fits[tag].get("pocket_max")
        if tag=="fixed_core":
            peak=fixed.get("pocket_max",peak)
        if (peak or 0.)>=2.0:
            reasons.add("pocket_displacement")
    if (result["distances"]["all"]["max_abs"] or 0.)>=2.:
        reasons.add("internal_distance_change")
    for motion in ("domain_motion","chain_motion"):
        if motion not in result:
            continue
        parts = result[motion]
        for rel in parts["relative"]:
            if rel["status"]!="measured" or any(
                    parts["bodies"][k]["n"]<6 or parts["bodies"][k]["anchor_rmsd"]>2
                    for k in rel["pair"]):
                unknown.add(motion+"_limited")
            elif rel["degrees"]>=10 or rel["max_centroid_shift"]>=2:
                reasons.add(motion)
    # Subthreshold atom support is diagnostic only, never repeated overlap.
    if any(e.get("status")=="below_witness" and e.get("contacts") for e in (before,after)):
        unknown.add("single_atom_overlap")
    if any("projected" not in e for e in (before,after)):
        unknown.add("unstable_or_missing_projection")
    elif any(e["status"]=="no_receptor_observations" for e in (before,after)):
        unknown.add("missing_receptor_observations")
    elif before["status"]=="repeated_overlap" or after["status"]=="repeated_overlap":
        if before["status"]!=after["status"]:
            reasons.add("receptor_footprint_change")
        else:
            # Even two occluded observations can differ in which atoms block the site.
            unknown.add("both_have_receptor_overlap")
    local, groups = {}, {}
    if "projected" in before and "projected" in after:
        # Missing identifiers are allowed only for synthetic / legacy single-member tests.
        labels=before.get("members")
        require(labels==after.get("members"),"Mismatched target identity")
        if labels is not None:
            require(len(labels)==before["projected"].shape[1]==after["projected"].shape[1],
                    "Wrong member count")
            for j,label in enumerate(labels):
                groups.setdefault(label,[]).append(j)
    for i in layout.pocket:
        observed = result["local"][str(i)].get("comparisons",[])
        prior = observed[0]["sidechain"] if len(observed)==1 else None
        item = rotamer(left.site.get(i),right.site.get(i),before.get("projected"),after.get("projected"),prior,groups)
        kind = item["status"]
        if item.get("short_target_effect"):
            unknown.add("short_target_effect")
        if item.get("distal_target_effect"):
            unknown.add("distal_target_effect")
        if item.get("boundary"):
            unknown.add("numeric_boundary")
        if item.get("member_effects"):
            unknown.add("member_distance_only")
        if kind in ("target_facing_change","local_rotation"):
            reasons.add(kind)
        elif kind not in ("no_witness","not_applicable"):
            unknown.add(kind)
        if kind not in ("no_witness","not_applicable"):
            local[str(i)] = item
    strict_sites = sorted(int(i) for i,v in local.items() if v.get("first_torsion_witness"))
    return dict(scope="diagnostic_only",keep=sorted(reasons),uncertain=sorted(unknown),
                first_torsion_positions=strict_sites,
                mask_sensitivity=sensitivity,
                side_evidence=local,ca_only={str(t):small_by_ca(result,t) for t in (.5,1.,2.)},
                decision="protect" if reasons else "unresolved" if unknown else "no_trigger")
