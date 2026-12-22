"""Read an immutable observation increment alone or over its pinned coverage snapshot."""
from collections import OrderedDict
from contextlib import ExitStack, closing
import json
from pathlib import Path
import re
import zlib

from aphcp_coverage import Coverage, connect, local
from run_triplet_science import open_sidecar, read_annotation, read_adjacency
from triplet_project import fingerprint
from triplet_science import identity
from triplet_sources import checked, require
from triplet_volumes import Reader, file_key

FORMAT = "aphcp-observations-1"


def signature(obs, label, links):
    """Bind the exact role, source record, structural evidence and scientific labels."""
    ev = obs["evidence"]
    src = ev["source"]
    key = (obs["sid"], obs["pid"], obs["qualified_no"])
    require(label["key"] == [obs["trial"], *key] and label["assignment"] == identity(obs)
            and label["record_no"] == src["record_no"] and label["flags"] == obs["flags"]
            and label["scope"] == obs["scope"] and label["motion"] == obs["motion"]
            and label["assets"] == obs["assets"] and
            (links is not None) == (src["layer"] == "complex_peptide"), "Annotation identity")
    if obs["flags"] & 255:
        require("restriction" in label and not set(label).intersection(
            {"context", "registration", "pocket", "ca", "chain_pairs"}), "Restricted measurement")
    else:
        require("context" in label and "registration" in label and "restriction" not in label,
                "Incomplete annotation")
    return fingerprint([obs, label, links])


class Native:
    def __init__(self, root, meta):
        name = meta["manifest"]
        require(re.fullmatch("[a-f0-9]{64}[.]json", name), "Invalid manifest name")
        vol = local(root, "volumes")
        local(vol, "objects")
        side = local(root, "science")
        self.path = local(side, "science.sqlite")
        self.mark = file_key(self.path)
        with ExitStack() as stack:
            self.reader = stack.enter_context(closing(Reader(vol, local(vol, name), meta["native"])))
            self.labels = stack.enter_context(closing(open_sidecar(side, meta["science"],
                                                                  self.reader.meta["index"])))
            cfg = json.loads(local(side, "summary.json").read_bytes())["config"]
            require(cfg["seal_sha"] == meta["native"] and cfg["context"] and
                    self.reader.meta["parameters"]["panel"] == meta["panel"] and
                    self.reader.meta["parameters"]["parent"] is None, "Incorrect version")
            self.stack = stack.pop_all()

    def close(self):
        self.stack.close()

    def get(self, key):
        require(file_key(self.path) == self.mark, "Annotation replaced")
        obs, parts = self.reader.get(*key)
        return obs, parts, read_annotation(self.labels, *key), read_adjacency(self.labels, *key)


class Observations:
    """The search index covers the study sites. Other leads use exact baseline lookup."""
    def __init__(self, root, pin, baseline=None, cache=18):
        self.root = Path(root).resolve(strict=True)
        path = local(self.root, "increment.json")
        checked(path, pin)
        m = json.loads(path.read_bytes())
        require(m["format"] == FORMAT and 1 <= cache <= 32 and
                m["base"] != m["version"] and m["version"] == fingerprint(m["inputs"]),
                "Invalid observation version")
        self.base, self.version = m["base"], m["version"]
        self.cap = cache
        self.active = OrderedDict()
        self.path = local(self.root, "observations.sqlite")
        self.mark = file_key(self.path)
        with ExitStack() as stack:
            self.db = stack.enter_context(closing(connect(self.path, m["index"])))
            require(self.db.execute("select base,version from snapshot").fetchall() ==
                    [(self.base, self.version)], "Unexpected index lineage")
            self.delta = stack.enter_context(closing(Native(self.root, m["inputs"])))
            self.main = None
            if baseline is not None:
                self.main = stack.enter_context(closing(Coverage(baseline, self.base)))
            self.stack = stack.pop_all()

    def close(self):
        while self.active:
            self.active.popitem()[1].close()
        self.stack.close()

    def _guard(self):
        require(file_key(self.path) == self.mark, "Index replaced")

    def _lead(self, sid):
        if self.main is None:
            return None
        require(file_key(self.main.path) == self.main.mark, "Coverage replaced")
        return self.main.db.execute("select pid,qualified_no,batch from lead where sid=?", (sid,)).fetchone()

    def keys(self, sid):
        self._guard()
        lead = self._lead(sid)
        found = [(self.base, sid, *lead[:2])] if lead else []
        found.extend((self.version, sid, p, q) for p, q in self.db.execute(
            "select pid,q from observation where sid=? and ord>0 order by ord", (sid,)))
        return found

    def search(self, *, side="apo", pdb=None, revision=None, sha=None, assembly=None,
               model=None, copy=None, residue=None, decision=None, issue=None, sid=None):
        """All supplied receptor filters must occur on the same side, copy and residue."""
        self._guard()
        require(side in ("holo", "apo"), "Invalid side")
        cols = {"p.side":side, "p.pdb":pdb, "p.revision":revision, "p.sha":sha,
                "p.assembly":assembly, "p.model":model, "p.copy":copy, "p.label_seq":residue,
                "o.decision":decision, "o.issue":issue, "o.sid":sid}
        params = [(k, v) for k, v in cols.items() if v is not None]
        where = " and ".join(k+"=?" for k, _ in params)
        if self.main is None:
            where += " and o.ord>0"
        return self.db.execute("""select distinct o.version,o.sid,o.pid,o.q from observation o
            join pocket p using(oid) where """+where+" order by o.sid,o.ord",
            [v for _,v in params]).fetchall()

    def _batch(self, name):
        if name in self.active:
            self.active.move_to_end(name)
            return self.active[name]
        if len(self.active) >= self.cap:
            self.active.popitem(last=False)[1].close()
        reader = Coverage(self.main.root, self.base)
        self.active[name] = reader
        return reader

    def get(self, version, sid, pid, q):
        self._guard()
        key = (sid,pid,q)
        require(type(pid) is int and type(q) is int and q>=0, "Invalid numeric key")
        row = self.db.execute("select sig from observation where version=? and sid=? and pid=? and q=?",
                              (version,*key)).fetchone()
        if version == self.base:
            lead = self._lead(sid)
            require(lead is not None and lead[:2] == key[1:], "Base unavailable or wrong lead")
            result = self._batch(lead[2]).get(sid,expected=key)
        else:
            require(version == self.version and row is not None, "Unknown observation")
            result = self.delta.get(key)
        if row:
            obs, _, a, z = result
            require(signature(obs, a, z)==row[0], "Observation digest mismatch")
        return result

    def batch(self, keys):
        """Read a bounded group in physical order, returning caller order including duplicates."""
        self._guard()
        keys = list(keys)
        def sort_key(i):
            v,s,p,q = keys[i]
            if v == self.base:
                lead = self._lead(s)
                require(lead is not None and lead[:2] == (p,q), "Unknown lead")
                return (0,lead[2])
            return (1,"")
        out = [None]*len(keys)
        for i in sorted(range(len(keys)),key=sort_key):
            out[i] = self.get(*keys[i])
        return out

    def comparison(self, sid):
        """Historical comparison is retained even when the base payload isn't mounted."""
        self._guard()
        row = self.db.execute("select payload from comparison where sid=?", (sid,)).fetchone()
        require(row is not None, "Site not compared")
        result = json.loads(zlib.decompress(row[0]))
        require(result["sid"]==sid, "Wrong comparison")
        return dict(baseline_mounted=self.main is not None,base=self.base,version=self.version,
                    comparison=result)
