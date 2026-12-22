"""Load a pinned mmCIF model. Keep physical instances, alternative states and atom identities."""
from collections import defaultdict
from dataclasses import dataclass
import gzip
import hashlib
import itertools
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from triplet_motion_math import BACKBONE, Frame
from triplet_sources import require
from triplet_symmetry import instances, affine


@dataclass(frozen=True)
class Atom:
    name: str
    element: str
    alt: str
    occupancy: float
    xyz: np.ndarray
    serial: int


def variants(atoms):
    """Return per-residue alternatives. Unknown labels and duplicates cannot supply a state."""
    labels = sorted({a.alt for a in atoms if a.occupancy>0 and a.alt not in ("","?")})
    result = {}
    for tag in labels or [""]:
        group = {}
        invalid = set()
        for a in atoms:
            if a.occupancy <= 0 or a.alt not in ("", tag, "?"):
                continue
            if a.alt == "?" or a.name in group:
                invalid.add(a.name)
            group[a.name] = a.xyz
        result[tag] = {k:x for k,x in group.items() if k not in invalid}
    return result


def common_atoms(options):
    """Invariant coordinates only. No maximum-occupancy mixture."""
    states = list(options.values())
    if not states:
        return {}
    return {a:t for a,t in states[0].items()
            if all(a in s and np.array_equal(s[a], t) for s in states[1:])}


def move_atoms(atoms, action):
    return [Atom(a.name, a.element, a.alt, a.occupancy, action.apply(a.xyz), a.serial)
            for a in atoms]


class Model:
    def __init__(self, path, pin, pdb, model):
        raw = Path(path).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == pin, "Original content changed")
        block = gemmi.cif.read_string(gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw).sole_block()
        self.st = gemmi.make_structure_from_block(block)
        require(self.st.name.upper() == pdb.upper(), "Original identity")
        self.pin, self.pdb, self.model = pin, pdb, model
        self.coords = defaultdict(dict)
        self.residue = {}
        self.atom_table = []
        self.indices = defaultdict(list)
        self.issues = defaultdict(int)
        self.linked = set()
        # A '?' must not become '.' as a side effect of parsing by Gemmi.
        uncertain = {int(i) for i,alt in block.find(["_atom_site.id","_atom_site.label_alt_id"]) if alt == "?"}
        for side in ("ptnr1", "ptnr2"):
            for ch, num in block.find(["_struct_conn."+side+"_label_asym_id",
                                       "_struct_conn."+side+"_label_seq_id"]):
                if num.isdigit():
                    self.linked.add((ch,int(num)))
        models = [m for m in self.st if m.num == model]
        require(len(models) == 1, "Missing or ambiguous model")
        for ch in models[0]:
            for res in ch:
                label, pos = res.subchain, res.label_seq
                author, name = str(res.seqid), res.name
                atoms = []
                for a in res:
                    if a.element.is_hydrogen:
                        continue
                    if not np.isfinite(a.occ) or a.occ <= 0:
                        self.issues["nonpositive_or_missing_occupancy"] += 1
                        continue
                    alt = "?" if a.serial in uncertain else a.altloc.strip(" \0")
                    if alt == "?":
                        self.issues["unknown_alt"] += 1
                    xyz = np.array(a.pos.tolist(), float)
                    require(np.isfinite(xyz).all(), "Bad coordinate")
                    atom = Atom(a.name, a.element.name.upper(), alt, float(a.occ), xyz, a.serial)
                    atoms.append(atom)
                    self.indices[label].append(len(self.atom_table))
                    self.atom_table.append((label, pos, author, name, res.entity_type.name, atom))
                # Do not collapse two observed variants of a polymer position.
                if pos is not None:
                    self.residue[label,pos] = ((name, author, atoms) if (label,pos) not in self.residue else None)
                key = (ch.name, author, name, res.entity_id)
                catalog = self.coords[label]
                catalog[key] = atoms if key not in catalog else None
        self.xyz = np.array([a[-1].xyz for a in self.atom_table])
        self.tree = cKDTree(self.xyz)
        self.ops = {}

    def assembly(self, assembly):
        if assembly not in self.ops:
            assemblies = [a for a in self.st.assemblies if a.name == assembly]
            require(len(assemblies) == 1, "Missing or ambiguous assembly")
            self.ops[assembly] = {k:(label,op,Frame(*tr)) for k,(label,op,tr) in
                                  instances(assemblies[0], set(self.coords)).items()}
        return self.ops[assembly]

    def receptor(self, src):
        require(src["model"] == self.model, "Wrong model")
        label, op, frame = self.assembly(src["assembly"])[src["instance"]]
        require((label,op) == (src["label"],src["operator"]), "Wrong assembly instance")
        return label, frame

    def target(self, identity, evidence):
        """The original target, including all members. Never infer missing atoms."""
        require(identity["model_scope"] == [self.model] and identity["source_sha256"] == self.pin,
                "Target/model mismatch")
        lookup = {(m["instance"],m["author_chain"],str(m["author_seq"]),m["component"]):m for m in evidence}
        require(len(lookup) == len(evidence) == len(identity["target_residue_instances"]), "Target cardinality")
        members, points, tags = [], [], []
        for item in identity["target_residue_instances"]:
            instance, label, _, entity, chain, seq, name = item
            lab, _, frame = self.assembly(identity["assembly"])[instance]
            require(lab == label, "Target label")
            atoms = self.coords[label][chain,str(seq),name,entity]
            require(bool(atoms), "Missing or ambiguous target residue")
            rec = lookup.pop((instance,chain,str(seq),name))
            observed = rec["observed_heavy_atoms"]
            want = {(x["name"],x["altloc"] or ""):x for x in observed}
            require(len(want) == len(observed) == len(atoms), "Target atoms")
            for a in move_atoms(atoms, frame):
                old = want.pop((a.name,a.alt))
                require(a.element == old["element"].upper() and
                        abs(a.occupancy-old["occupancy"]) < 1e-5 and
                        np.linalg.norm(a.xyz-np.array(old["xyz"])) < 0.001, "Target evidence disagreement")
                tags.append([len(members),a.name,a.alt,a.element,a.serial,a.occupancy])
                points.append(a.xyz)
            members.append(dict(identity=item, missing_in_dictionary_comparison=rec["missing_ccd_heavy_atom_names"]))
        require(len(points)>0 and not lookup,"Incomplete target")
        return dict(members=members,atoms=tags,xyz=np.array(points),
                    has_alt=any(t[2] for t in tags))


class Neighborhood:
    """Exact radius queries in the assembly plus crystal images outside that assembly."""
    def __init__(self, model, assembly, receptor, exclude=()):
        self.model = model
        self.assembly = assembly
        self.receptor = set(receptor)
        self.exclude = set(exclude)
        xyz, self.ids, self.copies = [], [], defaultdict(list)
        for inst,(lab,op,f) in model.assembly(assembly).items():
            self.copies[lab].append(f)
            ix = model.indices[lab]
            if ix:
                xyz.append(f.apply(model.xyz[ix]))
                self.ids.extend((inst,i) for i in ix)
        self.tree = cKDTree(np.concatenate(xyz))
        st = model.st
        self.crystal = bool(st.cell.is_crystal() and st.find_spacegroup())
        self.images = []
        if self.crystal:
            self.basis = np.array(st.cell.orth.mat.tolist())
            self.frac = np.linalg.inv(self.basis)
            for sym in st.find_spacegroup().operations():
                f = Frame(*affine(st.cell.op_as_transform(sym)))
                # Only translations for which the boxes can approach within the query radius.
                box = f.apply(model.xyz) @ self.frac.T
                self.images.append((sym.triplet(),f,box.min(0),box.max(0)))

    def lattice(self, points, radius):
        if not self.crystal:
            return
        frac = points @ self.frac.T
        pad = radius*np.linalg.norm(self.frac,axis=1) + 1e-8
        lower, upper = frac.min(0)-pad, frac.max(0)+pad
        for sym, f, minimum, maximum in self.images:
            lo,hi = np.ceil(lower-maximum).astype(int), np.floor(upper-minimum).astype(int)
            for n in itertools.product(*(range(int(a),int(b)+1) for a,b in zip(lo,hi))):
                tr = Frame(f.r,f.t+self.basis @ n)
                q = tr.inverse().apply(points)
                for j, ids in enumerate(self.model.tree.query_ball_point(q,radius)):
                    for i in ids:
                        lab = self.model.atom_table[i][0]
                        x = self.model.xyz[i]
                        y = tr.apply(x)
                        if any(np.linalg.norm(op.apply(x)-y) < 0.001 for op in self.copies[lab]):
                            continue
                        yield j, f"{sym}:{n}:{lab}", i, float(np.linalg.norm(y-points[j]))

    def neighbors(self, points, radius):
        for j, ids in enumerate(self.tree.query_ball_point(points,radius)):
            for k in ids:
                inst,i = self.ids[k]
                if (inst,self.model.atom_table[i][-1].serial) not in self.exclude:
                    yield j,inst,i,float(np.linalg.norm(self.tree.data[k]-points[j])),False
        for j,inst,i,d in self.lattice(points,radius):
            yield j,inst,i,d,True

    def probe(self, points, tags, radius=5.0, contact=2.5):
        """Contacts are potential per-atom observations, not simultaneous occupancy."""
        stats, evidence, near = {}, {}, defaultdict(set)
        close = defaultdict(list)
        for j,inst,i,d,image in self.neighbors(points,radius):
            lab,pos,seq,name,entity,a = self.model.atom_table[i]
            if inst in self.receptor:
                kind = "backbone" if a.name in BACKBONE or a.name == "OXT" else "sidechain"
            elif entity == "Water":
                kind = "water"
            elif entity == "Polymer":
                kind = "other_polymer"
            elif gemmi.Element(a.element).is_metal:
                kind = "metal"
            else:
                kind = "other_component"
            if image:
                kind = "crystal_" + kind
            key = str(tags[j][0]) + "/" + kind
            record = [inst,lab,pos,seq,name,a.name,a.alt,a.occupancy,a.serial,a.element]
            if key not in stats or (d,j,inst,i) < stats[key]:
                stats[key] = (d,j,inst,i)
                evidence[key] = dict(min_A=d,target_atom=j,neighbor=record)
            if d <= contact:
                near[key].add(j)
                close[key].append([j,d,record])
        for k,item in evidence.items():
            item["contact_indices"] = sorted(near[k])
            item["contact_atoms"] = sorted(close[k],key=lambda x:(x[0],x[2][0],x[2][8]))
        return dict(radius_A=radius,contact_A=contact,crystal_checked=self.crystal,
                    observations=evidence)
