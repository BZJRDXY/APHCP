"""Direct, common-axis comparison of two frozen observations at one target."""
from types import SimpleNamespace
import json
import zlib
import numpy as np

from triplet_motion import compare, assess, encode
from triplet_motion_atoms import Atom, variants
from triplet_motion_state import Position, Layout
from triplet_science import identity
from triplet_sources import require
from triplet_witness import adjudicate, comparable_atom, witness_keys
from verify_triplet_motion import verify_decision


def _state(raw, layout):
    ca = np.full((len(layout.keys),3),np.nan)
    ca[raw["ca_index"]] = np.asarray(raw["ca"]).reshape(-1,3)
    pocket = {}
    for i,record in raw["pocket"].items():
        atoms = [Atom(name,element,alt,occ,np.array(xyz),serial)
                 for serial,name,element,alt,occ,xyz in record["atoms"]]
        opts = variants(atoms)
        require({k:sorted(v) for k,v in opts.items()}==record["states"],"Alternate mismatch")
        pocket[int(i)] = Position(record["comp"],opts,atoms,record["ring_safe"],record["phi_psi"])
    return SimpleNamespace(key=raw["key"],ca=ca,valid=np.isfinite(ca[:,0]),site=pocket)


def direct(lead, added, before_label, after_label):
    """Evidence is relative to a frozen lead, never to the last row inserted."""
    for rec,a in ((lead,before_label),(added,after_label)):
        require(rec["motion"]=="measured" and not rec["flags"]&255,"Restricted comparison")
        require(identity(rec)==a["assignment"] and a["assets"]==rec["assets"]
                and a["flags"]==rec["flags"] and a["scope"]==rec["scope"]
                and a["key"]==[rec[k] for k in ("trial","sid","pid","qualified_no")],
                "Wrong observation for annotation")
    le,re = lead["evidence"],added["evidence"]
    require(lead["sid"]==added["sid"] and le["layout"]==re["layout"] and
            le["source"]["holo_identity"]==re["source"]["holo_identity"] and
            le["target"]==re["target"] and le["holo_state"]==re["holo_state"] and
            all(lead["assets"][k]==added["assets"][k] for k in ("holo","ligand")),
            "Different Holo, pocket or target")
    layout = Layout(le["register"])
    a,b = [_state(e["apo_state"],layout) for e in (le,re)]
    hv = np.zeros(len(layout.keys),bool)
    hv[le["holo_state"]["ca_index"]] = True
    fits, _ = compare(layout,a,b,hv & a.valid & b.valid)
    poses = []
    for e in (le,re):
        pose = dict(e["placement"])
        if "projected" in pose:
            pose["projected"] = np.asarray(pose["projected"])
        poses.append(pose)
    guard = assess(layout,a,b,fits,*poses,SimpleNamespace(valid=hv))
    verify_decision(guard,fits)
    regs = [v["registration"]["issues"] for v in (before_label,after_label)]
    frame = not any(regs) and all("projected" in p for p in poses)
    risks = [v["context"]["risks"] for v in (before_label,after_label)]
    witnesses = []
    for key in sorted(witness_keys(re["guard_HA"])):
        i,name,_ = key
        check = adjudicate(key,le["guard_HA"],guard,comparable_atom(a.site.get(i),name),
                           comparable_atom(b.site.get(i),name),frame)
        check.update(holo=layout.keys[i],prior_key=key in witness_keys(le["guard_HA"]))
        require(not (check["supported"] and check["prior_key"]),"Repeated witness")
        witnesses.append(check)
    result = dict(sid=lead["sid"],left=a.key,right=b.key,reg=regs,risks=risks,
                  same_experiment=le["source"]["apo_sha"]==re["source"]["apo_sha"],
                  decision=guard["decision"],keep=guard["keep"],uncertain=guard["uncertain"],
                  strict=sorted(witness_keys(guard)),witness=witnesses,
                  global_A=fits["fits"]["global"].get("anchor_rmsd"),
                  pocket_A=fits["fits"]["pocket"].get("anchor_rmsd"),
                  fixed_A=fits["fixed"].get("pocket_max"),mask=fits["fixed"]["mask"],
                  common=fits["common"],direct_site=guard["side_evidence"],
                  chain_motion=fits.get("chain_motion"),
                  internal_A=fits["distances"]["all"]["max_abs"])
    return json.loads(zlib.decompress(encode(result)))
