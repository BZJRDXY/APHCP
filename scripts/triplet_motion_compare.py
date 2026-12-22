"""Compare two measured states directly, with explicit fitting and scoring masks."""
from itertools import product
import numpy as np

from triplet_motion_math import (BACKBONE, body_changes, circular, fit, pair_changes,
                                 rms, side_measure)
from triplet_sources import require


def packed(mask):
    return np.packbits(mask,bitorder="little").tobytes().hex()


def describe(values):
    if not values:
        return dict(n=0)
    a = np.array(values)
    return dict(n=len(values),rms=rms(a),max=float(np.max(np.abs(a))))


def measure_residue(left, right, frames):
    """Alternate combinations across the two observations of one residue only."""
    if left is None or right is None or left.name != right.name:
        return dict(status="not_comparable")
    details = []
    for (l,x),(r,y) in product(sorted(left.states.items()),sorted(right.states.items())):
        shared = sorted(x.keys() & y.keys())
        whole = all(k in shared for k in BACKBONE)
        main = {}
        for name, frame in frames.items():
            if frame is not None:
                delta = {k:y[k]-frame.apply(x[k]) for k in BACKBONE if k in shared}
                main[name] = dict(ca_vector=delta["CA"].tolist() if "CA" in delta else None,
                                  backbone_rmsd=rms(np.array(list(delta.values()))) if whole else None)
        side = side_measure(left.name, x, y, frames["core"], left.ring_safe and right.ring_safe)
        details.append(dict(source=l, target=r, common=shared, backbone_complete=whole,
                            phi_psi_delta=list(map(circular,left.angles[l],right.angles[r])),
                            backbone=main,sidechain=side))
    return dict(status="local_alternatives" if len(details)>1 else "single_state",
                component=left.name,comparisons=details)


def changes(layout, left, right, frames):
    data = {}
    for i in layout.pocket:
        data[str(i)] = measure_residue(left.site.get(i),right.site.get(i),frames)
    return data


def summarize_residues(data):
    counts = dict(expected=len(data),complete_backbone=0,complete_sidechain=0,
                  no_sidechain=0,sidechain_partial=0,unsupported_chemistry=0,
                  chi_defined=0,chi_measured=0,alternative_positions=0)
    bb, sc, chi = [], [], []
    for row in data.values():
        opts = row.get("comparisons", [])
        if not opts:
            continue
        counts["alternative_positions"] += int(len(opts)>1)
        if all(t["backbone_complete"] for t in opts):
            counts["complete_backbone"] += 1
        states = {t["sidechain"]["status"] for t in opts}
        if states == {"complete"}:
            counts["complete_sidechain"] += 1
        elif states == {"no_sidechain"}:
            counts["no_sidechain"] += 1
        elif "nonstandard" in states:
            counts["unsupported_chemistry"] += 1
        else:
            counts["sidechain_partial"] += 1
        for angles in zip(*(t["sidechain"].get("chi_change",[]) for t in opts)):
            counts["chi_defined"] += 1
            if None not in angles:
                counts["chi_measured"] += 1
        # Use single-state summaries only. All alternatives remain in the record.
        if len(opts)==1:
            row = opts[0]
            b = row["backbone"].get("core",{}).get("backbone_rmsd")
            s = row["sidechain"].get("rmsd")
            if b is not None:
                bb.append(b)
            if s is not None:
                sc.append(s)
            chi.extend(x for x in row["sidechain"].get("chi_change",[]) if x is not None)
    return dict(coverage=counts,single_state_backbone=describe(bb),
                single_state_sidechain=describe(sc),single_state_chi_deg=describe(chi))


def transformed_fit(base, action):
    """Re-use only fit transforms. Score on the current atoms and masks."""
    if base is None:
        return None
    frame = action.after(base)
    require(np.isfinite(frame.r).all() and np.linalg.det(frame.r)>0, "Bad restored frame")
    return frame


def add_fixed(layout, left, right, fixed, row):
    """Fit after streaming all input models, using only the small mapped CA arrays."""
    require(not (fixed & ~(left.valid & right.valid)).any(), "Inconsistent fixed mask")
    core, site = fixed & ~layout.mask, fixed & layout.mask
    t, stats = fit(left.ca[core],right.ca[core])
    stats["mask"] = packed(core)
    if any(not np.any(m & core) for m in layout.masks.values()):
        stats["missing_chain_support"] = True
    row["fixed"] = dict(n=int(site.sum()),mask=packed(site),rmsd=None,pocket_max=None)
    # fixed_core historically scored every pair-visible pocket position.
    # Retain it and expose the genuinely fixed score independently.
    stats["score_mask"] = packed(layout.mask & left.valid & right.valid)
    row["fixed"]["fit_mask"] = packed(core)
    if t is not None:
        stats.update(t.record())
        delta = right.ca[site]-t.apply(left.ca[site])
        row["fixed"].update(rmsd=rms(delta),vectors=delta.tolist(),
                            pocket_max=float(np.linalg.norm(delta,axis=1).max()) if len(delta) else None)
        p = layout.mask & left.valid & right.valid
        d = right.ca[p]-t.apply(left.ca[p])
        stats.update(pocket_rmsd=rms(d),pocket_shift=d.mean(0).tolist() if len(d) else None,
                     pocket_max=float(np.linalg.norm(d,axis=1).max()) if len(d) else None)
    row["fits"]["fixed_core"] = stats
    if stats["status"]!="fit" or stats.get("missing_chain_support"):
        row["flags"].append("fixed_core_limited")


def compare(layout, left, right, fixed, reference=None, reuse=None, domains=None):
    """All signed displacements are target minus transformed source, in target axes."""
    require(left.key != right.key, "Refuse self-comparison")
    ok = left.valid & right.valid
    x, y = left.ca, right.ca
    p = ok & layout.mask
    core = ok & ~layout.mask
    regions = layout.masks
    common_sides = {k:int((m&ok).sum()) for k,m in regions.items()}
    frames, metrics = {}, {}
    cached, action = reuse if reuse is not None else (None,None)
    def add_frame(name,mask,weights=None):
        if cached is None:
            t, stats = fit(x[mask],y[mask],weights)
            if any(not np.any(m & mask) for m in regions.values()):
                stats["missing_chain_support"] = True
        else:
            origin, previous = cached[name]
            stats = dict(previous)
            require(stats["mask"] == packed(mask),"Fit support changed")
            t = transformed_fit(origin,action)
            if t is not None:
                d = np.sum((t.apply(x[mask])-y[mask])**2,axis=1)
                stats["anchor_rmsd"] = float(np.sqrt(d.mean()))
        frames[name] = t
        stats["mask"] = packed(mask)
        if t is not None:
            disp = y[p] - t.apply(x[p])
            stats.update(t.record(), pocket_rmsd=rms(disp),
                         pocket_shift=disp.mean(0).tolist() if len(disp) else None,
                         pocket_max=float(np.linalg.norm(disp,axis=1).max()) if len(disp) else None)
            if name == "global":
                stats["chain_rmsd"] = {k:rms(t.apply(x[m&ok])-y[m&ok]) for k,m in regions.items()}
        metrics[name] = stats
    add_frame("global",ok)
    add_frame("core",core)
    add_frame("pocket",p)
    if len(regions)>1:
        weights = np.array([1/common_sides[c] for c in layout.chains[ok]])
        add_frame("chain_equal",ok,weights)
    row = dict(source=left.key,target=right.key, common=common_sides,
               ca_mask=packed(ok),pocket_n=int(p.sum()),expected_n=len(layout.pocket),
               fits=metrics, distances=pair_changes(x[p],y[p],layout.chains[p]))
    if reference is not None and frames["core"] is not None:
        shift = metrics["core"]["pocket_shift"]
        if shift is not None:
            row["shift_in_holo_axes"] = (reference.r.T @ shift).tolist()
    if len(regions)>1:
        row["chain_motion"] = body_changes(x,y,{k:m&ok for k,m in regions.items()})
    if domains:
        row["domain_motion"] = body_changes(x,y,{k:m&ok for k,m in domains.items()})
    row["local"] = changes(layout,left,right,{k:frames[k] for k in ("global","core","pocket")})
    row.update(summarize_residues(row["local"]))
    row["flags"] = []
    if row["pocket_n"] < row["expected_n"]:
        row["flags"].append("partial_stable_ca")
    if row["coverage"]["alternative_positions"]:
        row["flags"].append("conditional_alternatives")
    if row["coverage"]["complete_backbone"] < row["expected_n"]:
        row["flags"].append("backbone_incomplete")
    if row["coverage"]["sidechain_partial"]:
        row["flags"].append("sidechain_partial")
    if row["coverage"]["unsupported_chemistry"]:
        row["flags"].append("unsupported_chemistry")
    for name,stats in metrics.items():
        if stats["status"] != "fit" or stats.get("missing_chain_support"):
            row["flags"].append(name+"_limited")
    result = {k:(frame,metrics[k]) for k,frame in frames.items()}
    if fixed is not None:
        add_fixed(layout,left,right,fixed,row)
    return row,result


def project(probe, target, frames):
    observations = {}
    center = {}
    for name in ("global","core","pocket"):
        frame, stats = frames[name]
        if frame is None:
            observations[name] = dict(status="unavailable")
            continue
        pts = frame.apply(target["xyz"])
        center[name] = pts
        obs = probe.probe(pts, target["atoms"])
        limited = (stats["status"]!="fit" or stats.get("missing_chain_support") or target["has_alt"])
        observations[name] = dict(status="limited" if limited else "observed",**obs)
    delta = {key:rms(points-center["core"]) for key,points in center.items() if key!="core"} if "core" in center else {}
    return dict(by_frame=observations, rms_from_core=delta, scope="per_atom_possible_contacts")


def equivalent(a, b, tolerance=1e-6):
    """Discrete keys and identities must match; near a threshold prefer the direct path."""
    if isinstance(a,dict):
        return isinstance(b,dict) and a.keys()==b.keys() and all(equivalent(v,b[k],tolerance) for k,v in a.items())
    if isinstance(a,(tuple,list)):
        return type(a)==type(b) and len(a)==len(b) and all(equivalent(x,y,tolerance) for x,y in zip(a,b))
    if type(a) is not type(b):
        return False
    if isinstance(a,float):
        return abs(a-b) <= tolerance
    return a==b
