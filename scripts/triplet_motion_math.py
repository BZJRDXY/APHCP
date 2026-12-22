"""Rigid frames, atom masks and circular measures for experimental conformers.

Coordinates are rows in memory. Serialized transforms use y = R x + t on columns.
No similarity cutoff, occupancy decision or sample selection is made here.
"""
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from triplet_sources import require


BACKBONE = ("N", "CA", "C", "O")
# Standard heavy-atom names only. Unknown chemistries are never guessed.
SIDE = {
    "GLY": "", "ALA": "CB", "SER": "CB OG", "THR": "CB OG1 CG2",
    "VAL": "CB CG1 CG2", "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2",
    "CYS": "CB SG", "MET": "CB CG SD CE", "PRO": "CB CG CD",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ", "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ASP": "CB CG OD1 OD2", "GLU": "CB CG CD OE1 OE2", "ASN": "CB CG OD1 ND2",
    "GLN": "CB CG CD OE1 NE2", "LYS": "CB CG CD CE NZ", "ARG": "CB CG CD NE CZ NH1 NH2",
}
SIDE = {key: tuple(value.split()) for key, value in SIDE.items()}
CHI = {
    "SER": "OG", "THR": "OG1", "VAL": "CG1", "ILE": "CG1 CD1", "LEU": "CG CD1",
    "CYS": "SG", "MET": "CG SD CE", "PRO": "CG CD", "PHE": "CG CD1", "TYR": "CG CD1",
    "TRP": "CG CD1", "HIS": "CG ND1", "ASP": "CG OD1", "ASN": "CG OD1",
    "GLU": "CG CD OE1", "GLN": "CG CD OE1", "LYS": "CG CD CE NZ", "ARG": "CG CD NE CZ",
}
# A single coupled ring permutation. Never rename atoms in source records.
RING = {"CD1": "CD2", "CD2": "CD1", "CE1": "CE2", "CE2": "CE1"}


def rms(delta):
    return float(np.sqrt(np.sum(delta * delta) / len(delta))) if len(delta) else None


def angle(rotation):
    skew = rotation - rotation.T
    return float(np.degrees(np.arctan2(np.linalg.norm(skew) / np.sqrt(2), np.trace(rotation) - 1)))


def circular(a, b):
    return None if a is None or b is None else float((b - a + 180) % 360 - 180)


def torsion(p, q, r, s):
    if any(v is None for v in (p, q, r, s)):
        return None
    u = r - q
    if np.linalg.norm(u) < 1e-9:
        return None
    u = u / np.linalg.norm(u)
    x, y = p - q, s - r
    x = x - (u @ x) * u
    y = y - (u @ y) * u
    if min(np.linalg.norm(x), np.linalg.norm(y)) < 1e-9:
        return None
    return float(np.degrees(np.arctan2(np.cross(u, x) @ y, x @ y)))


def chis(comp, atoms):
    end = CHI.get(comp, "").split()
    keys = ["N", "CA", "CB", *end]
    return [torsion(*(atoms.get(i) for i in keys[j:j+4])) for j in range(len(end))]


@dataclass
class Frame:
    r: np.ndarray
    t: np.ndarray

    def apply(self, points):
        return points @ self.r.T + self.t

    def inverse(self):
        return Frame(self.r.T, -self.r.T @ self.t)

    def after(self, prior):
        return Frame(self.r @ prior.r, self.r @ prior.t + self.t)

    def record(self):
        return dict(rotation=self.r.tolist(), translation=self.t.tolist())


def fit(x, y, weights=None):
    """Kabsch with proper rotation. Detect rank loss on either side AND in the cross moment."""
    require(x.shape == y.shape and x.ndim == 2 and x.shape[1] == 3, "Fit shape")
    info = dict(n=len(x))
    if len(x) < 3:
        return None, dict(info, status="few_anchors")
    require(np.isfinite(x).all() and np.isfinite(y).all(), "Invalid anchor")
    if weights is None:
        a, b = x.mean(0), y.mean(0)
        p, q = x - a, y - b
    else:
        w = np.asarray(weights, float)
        require(w.shape == (len(x),) and np.all(w > 0), "Invalid fit weights")
        w = w / w.sum()
        a, b = w @ x, w @ y
        p, q = (x - a) * np.sqrt(w[:, None]), (y - b) * np.sqrt(w[:, None])
    u, sigma, vt = np.linalg.svd(p.T @ q)
    spectra = [np.sqrt(np.maximum(np.linalg.eigvalsh(z.T @ z)[::-1], 0)) for z in (p, q)]
    ratios = [float(s[1]/s[0]) if s[0] else 0. for s in [*spectra, sigma]]
    info.update(rank=[int(np.sum(s > s[0]*1e-7)) for s in spectra], ratio=ratios,
                extent=[float(np.linalg.norm(z - ctr, axis=1).max()) for z, ctr in [(x, a), (y, b)]])
    if min(ratios) < 1e-6:
        return None, dict(info, status="unstable_axes")
    if np.linalg.det(vt.T @ u.T) < 0:
        if sigma[1] - sigma[2] <= sigma[0]*1e-10:
            return None, dict(info, status="nonunique_rotation")
        vt[-1] *= -1
    r = vt.T @ u.T
    frame = Frame(r, b - r @ a)
    require(abs(np.linalg.det(r)-1) <= 1e-8 and np.linalg.norm(r.T @ r-np.eye(3)) <= 1e-8,
            "Improper rotation")
    info.update(status="minimal_support" if len(x) == 3 else "fit",
                anchor_rmsd=rms(frame.apply(x) - y))
    return frame, info


def pair_changes(x, y, labels, contact=8.0):
    """Fixed C-alpha pairs. Contact changes are descriptive and reversible."""
    require(x.shape == y.shape and len(x) == len(labels), "Pair mask")
    i, j = np.triu_indices(len(x), 1)
    d, e = (np.linalg.norm(z[i]-z[j], axis=1) for z in (x, y))
    cross = np.array([labels[a] != labels[b] for a, b in zip(i, j)], dtype=bool)
    def stats(mask):
        delta = e[mask] - d[mask]
        return dict(n=len(delta), distance_rms=rms(delta),
                    max_abs=float(np.max(abs(delta))) if len(delta) else None,
                    gained=int(np.sum((d[mask] > contact) & (e[mask] <= contact))),
                    lost=int(np.sum((d[mask] <= contact) & (e[mask] > contact))))
    return dict(all=stats(slice(None)), interface=stats(cross),
                delta=(e-d).tolist(), source=d.tolist())


def body_changes(x, y, regions):
    """Relative motions in disjoint, specified regions. No automatic domain assignment."""
    frames, parts, between = {}, {}, []
    for tag, mask in regions.items():
        t, parts[tag] = fit(x[mask], y[mask])
        if t is not None:
            parts[tag].update(t.record())
            frames[tag] = t
    for i, j in combinations(regions, 2):
        if i not in frames or j not in frames:
            between.append(dict(pair=[i, j], status="insufficient_support"))
            continue
        relative = frames[i].inverse().after(frames[j])
        z = x[regions[j]].mean(0)
        u = x[regions[i]].mean(0)
        # Motion of j in i and i in j are generally different (different lever
        # arms). Both norms are invariant on reversing the observations because
        # each rigid fit maps its own centroid exactly to the target centroid.
        forward = relative.apply(z)-z
        backward = relative.inverse().apply(u)-u
        gap = [np.linalg.norm(a[regions[i]].mean(0)-a[regions[j]].mean(0)) for a in (x,y)]
        between.append(dict(pair=[i, j], status="measured", degrees=angle(relative.r),
                            centroid_shift_in_first=forward.tolist(),
                            centroid_shift_in_second=backward.tolist(),
                            max_centroid_shift=float(max(np.linalg.norm(forward),np.linalg.norm(backward))),
                            delta_separation=float(gap[1]-gap[0]), **relative.record()))
    return dict(bodies=parts, relative=between)


def side_measure(comp, left, right, frame, allow_ring):
    """Use complete heavy side chains for RMSD. Partial torsions can still be measured."""
    if comp not in SIDE:
        return dict(status="nonstandard")
    names = SIDE[comp]
    if not names:
        return dict(status="no_sidechain")
    present = [a for a in names if a in left and a in right]
    complete = len(present) == len(names)
    result = dict(status="complete" if complete else "partial", common=present, n_expected=len(names))
    a, b = chis(comp, left), chis(comp, right)
    result.update(source_chi=a, target_chi=b, raw_chi_change=list(map(circular, a, b)))
    if complete and frame is not None:
        x = frame.apply(np.array([left[k] for k in names]))
        raw = rms(x-np.array([right[k] for k in names]))
        result.update(raw_rmsd=raw, rmsd=raw, permutation="identity")
        if comp in ("PHE","TYR") and allow_ring:
            perm = {k:right[RING.get(k,k)] for k in names}
            swapped = rms(x-np.array([perm[k] for k in names]))
            if swapped + 1e-9 < raw:
                b = chis(comp, {**right, **perm})
                result.update(rmsd=swapped, permutation="coupled_ring")
    result["chi_change"] = list(map(circular, a, b))
    return result
