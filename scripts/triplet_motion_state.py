"""Materialize each eligible receptor on the same deposited Holo residue axis."""
from dataclasses import dataclass

import numpy as np

from triplet_motion_atoms import common_atoms, move_atoms, variants
from triplet_motion_math import BACKBONE, torsion
from triplet_sources import require


def site_keys(reg):
    mapping = {p["holo"]["instance"]:p["apo"]["instance"] for p in reg["pairs"]}
    pairs = {}
    for hi, h, _, hc, ai, a, _, ac in reg["mapped_site"]:
        if hi is None and ai is None and len(mapping) == 1:
            hi, ai = next(iter(mapping.items()))
        require(mapping[hi] == ai and (hi,h) not in pairs, "Site instance correspondence")
        pairs[hi,h] = (ai,a,hc,ac)
    require(set(k[0] for k in pairs) == set(mapping), "Unrepresented pocket side")
    return pairs


class Layout:
    """The fixed denominator, including deposited positions with missing coordinates."""
    def __init__(self, reg):
        self.sid = reg["sid"]
        self.names, self.keys, self.regions = [], [], {}
        for p in sorted(reg["pairs"],key=lambda p:p["holo"]["instance"]):
            h = p["holo"]
            start = len(self.keys)
            self.keys.extend((h["instance"],k+1) for k in range(len(h["deposited"])))
            self.names.extend(h["deposited"])
            self.regions[h["instance"]] = (start,len(self.keys))
        self.index = {k:i for i,k in enumerate(self.keys)}
        self.pocket = sorted(self.index[k] for k in site_keys(reg))
        self.mask = np.zeros(len(self.keys),bool)
        self.mask[self.pocket] = True
        self.chains = np.array([k[0] for k in self.keys])
        self.masks = {c:self.chains == c for c in self.regions}
        require(len(self.index) == len(self.keys), "Duplicate Holo axis")

    def record(self):
        return dict(regions=self.regions, names=self.names, pocket=self.pocket,
                    axis="zero-based concatenation, half-open intervals, label_seq starts at 1")


@dataclass
class Position:
    name: str
    states: dict
    raw: list
    ring_safe: bool
    angles: dict


def peptide_angles(residues, label, index, frame, states):
    """Use physically consecutive deposited positions, never span a chain break."""
    def neighbor(offset, name):
        row = residues.get((label,index+offset))
        if row:
            stable = common_atoms(variants(row[2]))
            if name in stable:
                return frame.apply(stable[name])
        return None
    prev, nxt = neighbor(-1, "C"), neighbor(1, "N")
    data = {}
    for k, atoms in states.items():
        n, ca, c = (atoms.get(key) for key in BACKBONE[:3])
        phi = psi = None
        if all(x is not None for x in (n,ca,c)):
            if prev is not None and 1.1 <= np.linalg.norm(n-prev) <= 1.8:
                phi = torsion(prev,n,ca,c)
            if nxt is not None and 1.1 <= np.linalg.norm(nxt-c) <= 1.8:
                psi = torsion(n,ca,c,nxt)
        data[k] = (phi,psi)
    return data


class State:
    def __init__(self, layout, model, reg, holo=False):
        require(reg["sid"] == layout.sid, "Different sites")
        self.key = "H" if holo else f'{reg["pid"]}.{reg["qualified_no"]}'
        self.pin = model.pin
        self.ca = np.full((len(layout.keys),3),np.nan)
        self.site, self.instances, self.lookup = {}, {}, {}
        self.chain_map = {}
        self.ca_alternates = 0
        frozen = site_keys(reg)
        require(sorted(layout.index[k] for k in frozen) == layout.pocket, "Changing pocket definition")
        for item in reg["pairs"]:
            left = item["holo"]
            chain = left if holo else item["apo"]
            hi = left["instance"]
            label, frame = model.receptor(chain)
            self.instances[hi] = chain["instance"]
            self.chain_map[hi] = dict(assembly=chain["assembly"],model=chain["model"],
                                      chain_id=chain["chain_id"],label=label,entity=chain["entity"],
                                      author=chain["author_chain"],
                                      operator=chain["operator"],instance=chain["instance"])
            ranges = [[1,1,len(left["deposited"])]] if holo else item["segments"]
            for x,y,length in ranges:
                for step in range(length):
                    k = (hi,x+step)
                    i, j = layout.index[k], y+step
                    require(i not in self.lookup, "Repeated register position")
                    self.lookup[i] = j
                    name = chain["deposited"][j-1]
                    row = model.residue.get((label,j))
                    if k in frozen:
                        ai,a,hc,ac = frozen[k]
                        require((holo or (ai,a) == (chain["instance"],j)) and
                                name == (hc if holo else ac), "Site disagrees with deposited sequence")
                    if row is None:
                        continue
                    observed, author, atoms = row
                    require([author,observed] == list(chain["observations"][j][:2]), "Position identity")
                    if observed != name or layout.names[i] != name or name in ("UNK","X","?"):
                        continue
                    cas = [a for a in atoms if a.name=="CA"]
                    if len(cas)==1 and cas[0].alt=="":
                        self.ca[i] = frame.apply(cas[0].xyz)
                    elif cas:
                        shared = common_atoms(variants(atoms))
                        if "CA" in shared:
                            self.ca[i] = frame.apply(shared["CA"])
                        else:
                            self.ca_alternates += 1
                    if k in frozen:
                        moved = move_atoms(atoms, frame)
                        states = variants(moved)
                        self.site[i] = Position(name,states,moved,
                                                (label,j) not in model.linked and
                                                not any(a.alt=="?" for a in moved),
                                                peptide_angles(model.residue,label,j,frame,states))
        require(set(self.instances) == set(layout.regions) and
                len(set(self.instances.values())) == len(self.instances), "Required chain mismatch")
        self.valid = np.isfinite(self.ca).all(axis=1)

    def record(self):
        return dict(key=self.key,source_sha=self.pin,chains=self.chain_map,
                    ca_ambiguous=self.ca_alternates,
                    # Coordinates and masks once per state. Never duplicate the whole receptor per edge.
                    ca_index=np.flatnonzero(self.valid).tolist(),ca=self.ca[self.valid].tolist(),
                    pocket={str(i):dict(comp=p.name, label_seq=self.lookup[i], ring_safe=p.ring_safe,
                                        states={k:sorted(v) for k,v in p.states.items()},
                                        phi_psi=p.angles,
                                        atoms=[[a.serial,a.name,a.element,a.alt,a.occupancy,a.xyz.tolist()]
                                               for a in p.raw]) for i,p in self.site.items()})


def check_image(layout, base, current, action, transform):
    """Check every contributing position, including all raw local alternate atoms."""
    require(base.pin == current.pin and base.lookup == current.lookup, "Source or deposited mapping changed")
    require({h:action["mapping"][a] for h,a in base.instances.items()} == current.instances,
            "Wrong assignment after symmetry")
    require(np.array_equal(base.valid,current.valid) and base.site.keys()==current.site.keys(), "Mask mismatch")
    a = base.ca[base.valid]
    b = current.ca[current.valid]
    error = float(np.linalg.norm(transform.apply(a)-b,axis=1).max())
    n = len(a)
    for i in layout.pocket:
        if i not in base.site:
            continue
        x, y = base.site[i], current.site[i]
        def ids(p):
            return [(a.serial,a.name,a.element,a.alt,a.occupancy) for a in p.raw]
        require(x.name==y.name and ids(x)==ids(y) and x.ring_safe==y.ring_safe, "Atom identity")
        for u,v in zip(x.raw,y.raw):
            error = max(error,float(np.linalg.norm(transform.apply(u.xyz)-v.xyz)))
            n += 1
    require(error + 1e-9 < 0.001, "Non-equivariant reconstruction")
    return dict(checked=n,max_A=error)
