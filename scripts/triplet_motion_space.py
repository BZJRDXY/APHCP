"""Bounded spatial diagnostics. Neither a ligand-presence test nor a docking score."""
import numpy as np
from scipy.ndimage import label
from scipy.spatial import cKDTree

from triplet_motion_math import fit, rms

# Same heavy-atom clearance model on both sides. No inferred H or side chains.
# Explicit allowlist from Gemmi 0.7.4 Element.vdw_r rounded to 0.01 A.
# Do not accept the generic unknown-element fallback.
RADII = {"C":1.70, "N":1.55, "O":1.52, "S":1.80, "P":1.80, "SE":1.90,
         "F":1.47, "CL":1.75, "BR":1.85, "I":1.98, "B":1.92}
PROBE = 1.4
SPACING = 1.0
PADDING = 4.0


def support(left, right, mask, points):
    """Two disjoint non-pocket supports; do not alternate Holo and Apo fits."""
    ids = np.flatnonzero(mask)
    summary = []
    predictions = []
    for sub in (ids[::2], ids[1::2]):
        t, meta = fit(left.ca[sub],right.ca[sub])
        summary.append(meta)
        if t is not None:
            predictions.append(t.apply(points))
    result = dict(subsets=summary)
    if len(predictions)==2:
        a,b = predictions
        result.update(rms_A=rms(a-b),max_A=float(np.linalg.norm(a-b,axis=1).max()))
    return result


def local_support(layout, holo, apo, points, primary):
    ready = holo.valid & apo.valid & ~layout.mask
    d = cKDTree(points).query(holo.ca[ready])[0]
    shell = ready.copy()
    shell[ready] = (d>=7) & (d<=18)
    shell_fit, shell_info = fit(holo.ca[shell],apo.ca[shell])
    if shell_fit and primary:
        shell_info.update(shell_fit.record())
        shell_info["delta_from_nonpocket_A"] = rms(primary.apply(points)-shell_fit.apply(points))
    shell_info["indices"] = np.flatnonzero(shell).tolist()
    return dict(nonpocket=support(holo,apo,ready,points),shell=shell_info,
                shell_7_18_A=support(holo,apo,shell,points))


def receptor_clearance(probe, grid):
    """Hard sphere model for the necessary receptor instances, union of possible atoms."""
    ok = np.ones(len(grid),dtype=bool)
    species = {}
    alt = 0
    for k,(inst,i) in enumerate(probe.ids):
        if inst in probe.receptor and (inst,probe.model.atom_table[i][-1].serial) not in probe.exclude:
            atom = probe.model.atom_table[i][-1]
            species.setdefault(atom.element,[]).append(k)
            alt += int(bool(atom.alt))
    unknown = sorted(set(species)-RADII.keys())
    if unknown or not species:
        return None, dict(status="unmodeled_radii",unknown=unknown)
    for e,ix in species.items():
        distance = cKDTree(probe.tree.data[ix]).query(grid)[0]
        ok &= distance >= PROBE+RADII[e]
    return ok,dict(status="observed_envelope",alt_atoms=alt)


def boundary_reachable(grid, free):
    """Six-neighbor access to the outer edge of this local grid, not to solvent."""
    lo = grid.min(0)
    index = np.rint((grid-lo)/SPACING).astype(int)
    a = np.zeros(index.max(0)+1,bool)
    valid = tuple(index.T)
    a[valid] = free
    ids, _ = label(a)
    filled = np.zeros_like(a)
    filled[valid] = True
    # The stencil is the union of balls around target atoms. Pad before finding its edge.
    pad = np.pad(filled,1)
    rim = np.zeros_like(filled)
    for axis in range(3):
        for shift in (-1,1):
            rim |= ~np.roll(pad,shift,axis=axis)[1:-1,1:-1,1:-1]
    touches = set(ids[rim & a].tolist())
    return int(np.isin(ids[valid],list(touches)).sum())


class Window:
    """Compare both states on the same finite, Holo-defined grid, without revoxelizing."""
    def __init__(self, points, holo_probe):
        self.grid = None
        self.reason = "grid_budget"
        lo,hi = np.floor(points.min(0)-PADDING),np.ceil(points.max(0)+PADDING)
        if np.prod((hi-lo)/SPACING+1)>300000:
            return
        box = np.stack(np.meshgrid(*(np.arange(a,b+SPACING/2,SPACING)
                       for a,b in zip(lo,hi)),indexing="ij"),axis=-1).reshape(-1,3)
        self.grid = box[cKDTree(points).query(box)[0]<=PADDING]
        self.free,self.holo_info = receptor_clearance(holo_probe,self.grid)
        if self.free is not None:
            self.reached = boundary_reachable(self.grid,self.free)

    def measure(self, apo_probe, t):
        if self.grid is None or t is None:
            return dict(status=self.reason if self.grid is None else "no_core")
        active, info = receptor_clearance(apo_probe,t.apply(self.grid))
        if active is None or self.free is None:
            return dict(status="unknown",holo=self.holo_info,apo=info)
        union = int(np.sum(active|self.free))
        both = int(np.sum(active&self.free))
        return dict(status="local_receptor_envelope",n=len(active),holo=self.holo_info,apo=info,
                    free_overlap=both/union if union else None,
                    holo_A3=float(self.free.sum()*SPACING**3),apo_A3=float(active.sum()*SPACING**3),
                    holo_boundary_voxels=self.reached,apo_boundary_voxels=boundary_reachable(self.grid,active))
