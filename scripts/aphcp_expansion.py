"""Read an immutable fourth increment over the original three-edition collection."""
from contextlib import ExitStack, closing
import json
from pathlib import Path
import zlib

from aphcp_catalog import Catalog
from aphcp_collection import Collection, _exact
from aphcp_coverage import connect, local
from triplet_sources import require
from triplet_volumes import file_key


class Expansion:
    """Keep versioned keys valid. No fallbacks to working or holdout directories."""
    def __init__(self, root, pin, *, first, second, third, cache=4):
        root = Path(root).resolve(strict=True)
        with ExitStack() as stack:
            self.extra = stack.enter_context(closing(Catalog(root, pin, cache=cache)))
            cfg = self.extra.meta
            require(cfg.get("collection") == "aphcp-expansion-1", "Wrong format")
            self.prior = stack.enter_context(closing(Collection(
                third, cfg["previous"], first=first, second=second, cache=cache)))
            self.versions = (*self.prior.versions, self.extra.version)
            require(len(set(self.versions)) == 4 and self.extra.base == self.versions[0],
                    "Wrong parent")
            self.path = local(root, "pairs.sqlite")
            self.mark = file_key(self.path)
            self.edges = stack.enter_context(closing(connect(self.path, cfg["edges"])))
            self._stack = stack.pop_all()

    def close(self):
        self._stack.close()

    def search(self, **filters):
        return self.prior.search(**filters) + self.extra.search(**filters)

    def keys(self, sid):
        require(isinstance(sid, str) and sid, "Missing site")
        return self.search(sid=sid)

    def _owner(self, version, sid, pid, q):
        _exact(sid, pid, q)
        if version == self.extra.version:
            x = self.extra._locate(version, sid, pid, q)
            require(not (x["flags"] & 255), "Restricted increment")
            return self.extra, x["batch"]
        return self.prior._owner(version, sid, pid, q)

    def get(self, version, sid, pid, q):
        owner, _ = self._owner(version, sid, pid, q)
        return owner.get(version, sid, pid, q)

    def batch(self, keys):
        order = []
        for i, key in enumerate(keys):
            owner, batch = self._owner(*key)
            order.append((batch, i, owner, key))
        out = [None] * len(order)
        for _, i, owner, key in sorted(order):
            out[i] = owner.get(*key)
        return out

    def comparison(self, version, sid, pid, q):
        owner, _ = self._owner(version, sid, pid, q)
        return owner.comparison(version, sid, pid, q)

    def _overlay(self, row):
        self.extra._check()
        key = (row["pid"], row["qualified_no"])
        new = self.extra.db.execute(
            "select sid,batch,trial,record_no,flags from observation "
            "where pid=? and q=? and batch not like 'b%'", key).fetchone()
        if new:
            require(row["edition"] is None and new[0] == row["sid"]
                    and new[3] == row["record_no"] and new[4] == row["flags"],
                    "Increment collision")
            row.update(edition=4, batch=new[1], trial=new[2])
        return row

    def candidates(self, sid, pid=None):
        return [self._overlay(r) for r in self.prior.directory.candidates(sid, pid)]

    def resolve(self, sid, pid, q):
        return self._overlay(self.prior.directory.resolve(sid, pid, q))

    def request(self, keys, out):
        keys = list(keys)
        for k in keys:
            require(self.resolve(*k)["edition"] is None, "Already produced")
        return self.prior.directory.request(keys, out)

    def contrasts(self, cid):
        """Holo comparisons at one Apo chain. Excludes independent audit examples."""
        require(type(cid) is int and cid > 0 and file_key(self.path) == self.mark,
                "Invalid group or changed comparison file")
        for p, q, j, k, raw in self.edges.execute(
                "select pid,q,j,k,evidence from comparison where cid=? order by id", (cid,)):
            e = json.loads(zlib.decompress(raw))
            require(e["keys"] == [[p,q],[j,k]] and e["group"] == cid
                    and len(e["sid"]) == 2 and e["sid"][0] != e["sid"][1],
                    "Comparison endpoint mismatch")
            handles = []
            for sid, pair in zip(e["sid"], e["keys"]):
                r = self.resolve(sid, *pair)
                require(r["edition"] in (1,2,3,4) and r["cid"] == cid and
                        not (r["flags"] & 255) and r["sha"] == e["source"][0],
                        "Invalid comparison source")
                handle = (self.versions[r["edition"]-1], sid, *pair)
                self._owner(*handle)
                handles.append(handle)
            yield handles[0], handles[1], e
