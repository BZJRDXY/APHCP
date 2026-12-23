"""Pinned relationship directory and read-only access to three native editions."""
from contextlib import ExitStack, closing
import json
from pathlib import Path
import sqlite3
import zlib

from aphcp_catalog import Catalog, check_edge
from aphcp_coverage import connect, local
from triplet_project import compact
from triplet_sources import digest, require
from triplet_volumes import file_key


def _exact(sid, pid, q):
    require(isinstance(sid, str) and sid and type(pid) is int and pid > 0
            and type(q) is int and q >= 0, "Expected a site, pair and exact copy")


class Directory:
    """Lookup never implies availability, scientific agreement or direct unbound status."""
    def __init__(self, path, pin):
        self.path = Path(path).resolve(strict=True)
        self.mark = file_key(self.path)
        self.pin = pin
        self.db = connect(self.path, pin)
        self.db.row_factory = sqlite3.Row

    def close(self):
        self.db.close()

    def _check(self):
        require(file_key(self.path) == self.mark, "Directory changed")

    def candidates(self, sid, pid=None):
        """Return all source relations at one site, including non-materialized images."""
        self._check()
        require(isinstance(sid, str) and sid and (pid is None or type(pid) is int and pid > 0),
                "Invalid candidate filter")
        sql = """select t.*, e.pdb apo, e.revision rev, lower(hex(e.sha)) sha,
                 a.pdb pdb, a.revision holo_revision, lower(hex(a.sha)) holo_sha,
                 lower(hex(h.member_sha)) member_sha, lower(hex(p.receipt)) receipt_sha,
                 i.edition, i.batch, i.trial
                 from tasks t
                 join pair p on p.pid=t.pid and p.hid=t.hid
                 join experiment e on e.eid=p.eid
                 join target h on h.hid=p.hid join experiment a on a.eid=h.eid
                 left join issued i on i.pid=t.pid and i.q=t.qualified_no
                 where t.sid=?"""
        params = [sid]
        if pid is not None:
            sql += " and t.pid=?"
            params.append(pid)
        return [dict(x) for x in self.db.execute(sql + " order by t.pid,t.qualified_no", params)]

    def resolve(self, sid, pid, q):
        _exact(sid, pid, q)
        self._check()
        row = self.db.execute("""select t.*,e.pdb apo,e.revision rev,lower(hex(e.sha)) sha,
                   a.pdb pdb,a.revision holo_revision,lower(hex(a.sha)) holo_sha,
                   lower(hex(h.member_sha)) member_sha,lower(hex(p.receipt)) receipt_sha,
                   i.edition,i.batch,i.trial,c.assembly,c.model,c.chains,m.correspondence,r.residues
                  from tasks t join pair p on p.pid=t.pid and t.hid=p.hid
                  join experiment e on e.eid=p.eid join target h on h.hid=p.hid
                  join experiment a on a.eid=h.eid join copies c on c.cid=t.cid
                  join mapping m on m.aid=t.aid join pocket r on r.mid=t.mid
                  left join issued i on i.pid=t.pid and i.q=t.qualified_no
                  where t.sid=? and t.pid=? and t.qualified_no=?""", (sid, pid, q)).fetchone()
        require(row is not None, "Unknown candidate")
        result = dict(row)
        result["mapped_site"] = json.loads(zlib.decompress(result.pop("residues")))
        result["correspondence"] = json.loads(result["correspondence"])
        return result

    def request(self, keys, out):
        """Export an exact local panel. The native writer still authenticates its inputs."""
        rows = []
        seen = set()
        for sid, pid, q in keys:
            row = self.resolve(sid, pid, q)
            require((pid, q) not in seen, "Duplicate candidate")
            require(row["edition"] is None, "Use the existing observation")
            seen.add((pid, q))
            rows.append({**row, "trial": len(rows) + 1, "arm": "on_demand",
                         "directory": self.pin})
        require(rows, "Empty selection")
        with Path(out).open("xb") as f:
            for row in rows:
                f.write((compact(row) + "\n").encode())
        return digest(out)[0]


class Collection:
    """Resolve keys without remapping previous versions or replacing the original lead."""
    def __init__(self, root, pin, *, first, second, cache=4):
        root = Path(root).resolve(strict=True)
        with ExitStack() as stack:
            def own(resource):
                return stack.enter_context(closing(resource))
            self.new = own(Catalog(root, pin, cache=cache))
            meta = self.new.meta
            require(meta.get("collection") == "aphcp-three-editions-1", "Wrong collection")
            self.old = own(Catalog(second, meta["previous"], parent=first, cache=cache))
            self.versions = (self.old.base, self.old.version, self.new.version)
            require(self.new.base == self.old.base and len(set(self.versions)) == 3,
                    "Ambiguous editions")
            self.directory = own(Directory(local(root, "lookup.sqlite"), meta["lookup"]))
            self.path = local(root, "contrasts.sqlite")
            self.mark = file_key(self.path)
            self.edges = own(connect(self.path, meta["contrasts"]))
            self.topics_path = local(root, "topics.sqlite")
            self.topics_mark = file_key(self.topics_path)
            self.topics = own(connect(self.topics_path, meta["topics"]))
            self.topics.row_factory = sqlite3.Row
            self._stack = stack.pop_all()

    def close(self):
        self._stack.close()

    def search(self, **filters):
        return self.old.search(**filters) + self.new.search(**filters)

    def keys(self, sid):
        require(isinstance(sid, str) and sid, "Missing site")
        return self.search(sid=sid)

    def _owner(self, version, sid, pid, q):
        _exact(sid, pid, q)
        self.directory._check()
        hit = self.directory.db.execute(
            """select i.edition,i.batch,i.trial,w.flags,w.record_no
               from issued i join work w using(pid,q) join site s on s.hid=w.hid
               where i.pid=? and i.q=? and s.sid=?""", (pid, q, sid)).fetchone()
        require(hit and hit[0] in (1, 2, 3) and self.versions[hit[0]-1] == version,
                "Wrong version or unavailable observation")
        owner = self.new if hit[0] == 3 else self.old
        row = owner._locate(version, sid, pid, q)
        require(tuple(row[k] for k in ("batch","trial","flags","record_no")) == tuple(hit[1:]),
                "Catalog and directory disagree")
        return owner, row["batch"]

    def get(self, version, sid, pid, q):
        owner, _ = self._owner(version, sid, pid, q)
        return owner.get(version, sid, pid, q)

    def batch(self, keys):
        """Group IO by batch, restore request order and preserve requested multiplicity."""
        order = []
        for i, key in enumerate(keys):
            owner, name = self._owner(*key)
            order.append((name, i, owner, key))
        out = [None] * len(order)
        for _, i, owner, key in sorted(order):
            out[i] = owner.get(*key)
        return out

    def comparison(self, version, sid, pid, q):
        owner, _ = self._owner(version, sid, pid, q)
        return owner.comparison(version, sid, pid, q)

    def contrasts(self, sid):
        """Yield each measured pair once, with both directions. Missing means untested."""
        require(isinstance(sid, str) and sid and file_key(self.path) == self.mark,
                "Invalid site or changed contrasts")
        for p, q, j, k, ab, ba in self.edges.execute(
                "select p,q,j,k,ab,ba from contrast where sid=? order by p,q,j,k", (sid,)):
            left = (self.old.version, sid, p, q)
            right = (self.old.version, sid, j, k)
            for key in (left, right):
                self._owner(*key)
            a, b = json.loads(zlib.decompress(ab)), json.loads(zlib.decompress(ba))
            for x, y, e in ((left, right, a), (right, left, b)):
                check_edge(sid, x[2:], y[2:], e)
                require(not e["same_experiment"] and not any(e["reg"]), "Invalid contrast")
            yield left, right, a, b

    def _check_topics(self):
        require(file_key(self.topics_path) == self.topics_mark, "Feature index changed")

    def features(self, version, sid, pid, q):
        """Holo-to-Apo evidence only. A limited observation returns None."""
        self._check_topics()
        owner, _ = self._owner(version, sid, pid, q)
        rec = owner._locate(version, sid, pid, q)
        row = self.topics.execute("select * from signal where pid=? and q=?", (pid,q)).fetchone()
        if rec["flags"] & 255:
            require(row is None, "Restricted signal")
            return None
        require(row and row["edition"] == self.versions.index(version) + 1,
                "Missing or wrong edition of signal")
        result = dict(row)
        for name in ("keep", "unresolved", "registration", "context"):
            result[name] = json.loads(result[name])
        return result

    def siblings(self, sid):
        """Both directions of within-experiment copy comparisons in this increment."""
        require(isinstance(sid, str) and sid, "Missing site")
        self._check_topics()
        for p, q, k, ab, ba in self.topics.execute(
                "select pid,q,k,ab,ba from siblings where sid=? order by pid,q,k", (sid,)):
            left = (self.new.version, sid, p, q)
            right = (self.new.version, sid, p, k)
            for key in (left, right):
                self._owner(*key)
            a, b = json.loads(zlib.decompress(ab)), json.loads(zlib.decompress(ba))
            for x, y, e in ((left, right, a), (right, left, b)):
                check_edge(sid, x[2:], y[2:], e)
                require(e["same_experiment"], "Wrong source for copies")
            yield left, right, a, b
