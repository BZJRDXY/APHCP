"""Durable candidate discovery and revision registration for complete-site online Runs."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, nullcontext
from apo_c_standard_discovery import PROPOSAL_HEAD, bounded_title_order, readonly
from pathlib import Path
import hashlib
import json
import os

import gemmi
import requests

from apo_c_complete_site import discover_complete
from apo_c_pilot import cache_get, now, open_catalog, read_json, sha
from apo_c_site_run import digest, site_name
from apo_c_site_sources import from_history, sealed_source_receipts, verified_fixed_source_receipts
from holo_archive_runtime import durable_json, sync_path


INPUT_FILES = ("run.json","complete_holo_inputs.json","holo_role_review.json","use_decisions.json",
               "reviewed_holo_complete_scope.json")
SNAPSHOT_FILES = ("complete_inputs.json","complete_discovery.json","complete_pairs.json","sources.json",
                  "metadata.json","discovery_outcomes.json")
ATTEMPT_LIMIT = 4
ATTEMPTS_PER_INVOCATION = 2


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    durable_json(path,value)


def start_attempt(directory):
    number=len(list(directory.glob("*.json")))+1
    path=directory/f"{number:03d}.json"
    write(path,{"state":"STARTED","utc":now()})
    return path


def retry_left(directory):
    return len(list(directory.glob("*.json")))<ATTEMPT_LIMIT


def verify_holo_roster(root, cfg):
    roster=read_json(root/"complete_holo_inputs.json")
    if not roster:
        raise ValueError("empty complete Holo roster")
    with open_catalog(Path(cfg["catalog"])) as db:
        for sid,case in roster.items():
            row=db.execute("SELECT pdb_id,error_message,output_uri FROM run_item WHERE object_id=? "
                "AND stage='STRUCTURE_OBSERVATION' AND output_uri IS NOT NULL "
                "ORDER BY updated_at DESC,run_id DESC LIMIT 1",(sid,)).fetchone()
            if row is None or case["id"]!=sid or row[0]!=case["pdb"] or row[2]!=case["system_uri"]:
                raise ValueError("submitted Holo is outside the frozen registry")
            fixed=json.loads(row[1])
            source=fixed["files"]["source_mmcif"]
            if case["identity"]!=fixed["identity"] or (case["source_uri"],case["identity"]["source_sha256"])!=(
                    source["path"],source["sha256"]):
                raise ValueError("submitted Holo source differs from its sealed observation")
    return roster


def discover_site(root, phase, sid, stop):
    work=root/"complete_search"/phase/site_name(sid)
    target=work/"route.json"
    if target.is_file():
        return sid,read_json(target)
    for _ in range(ATTEMPTS_PER_INVOCATION):
        if stop() or not retry_left(work/"attempts"):
            break
        attempt=start_attempt(work/"attempts")
        try:
            if phase=="initial":
                row=discover_complete(root,sid)
            else:
                row=discover_complete(root,sid,sequence_only=True)
            if row["status"]=="TECHNICAL_QUERY_FAILURE":
                raise requests.RequestException(row.get("reason","query incomplete"))
        except (OSError,RuntimeError,ValueError,requests.RequestException) as error:
            # An immutable sequence cannot be disambiguated by resending the
            # same request. Keep this site visible to chain-identity review.
            if type(error) is ValueError and str(error) == "exact search requires an unambiguous deposited protein sequence":
                row = dict(status="REQUIRED_CHAIN_MAPPING_UNRESOLVED", entities={},
                           reason=str(error), sequence_scope_unresolved=True)
                write(target, row)
                write(attempt, dict(state=row["status"], utc=now(), reason=str(error), route_sha256=sha(target)))
                return sid, row
            write(attempt,{"state":"TECHNICAL_QUERY_FAILURE","utc":now(),"reason":str(error)})
        else:
            write(target,row)
            write(attempt,{"state":"ROUTE_REGISTERED","utc":now(),"route_sha256":sha(target)})
            return sid,row
    state="QUERY_RETRY_PENDING" if retry_left(work/"attempts") else "QUERY_RETRY_BUDGET_EXHAUSTED"
    return sid,{"status":state,"entities":{},"attempts":len(list((work/"attempts").glob("*.json")))}


def entry_metadata(root, entries, token):
    query=("{entries(entry_ids:"+json.dumps(entries)+"){rcsb_id rcsb_accession_info"
           "{major_revision minor_revision initial_release_date} exptl{method} rcsb_entry_info"
           "{resolution_combined structure_determination_methodology experimental_method}}}")
    name="core_entries/"+hashlib.sha256((query+token).encode()).hexdigest()

    def validate(body,status):
        rows=json.loads(body)["data"]["entries"]
        if not isinstance(rows,list):
            raise ValueError("missing RCSB revision response")
        ids=[row["rcsb_id"] for row in rows if row is not None]
        if len(ids)!=len(set(ids)) or not set(ids)<=set(entries):
            raise ValueError("revision response has foreign or duplicate entries")

    body,trace=cache_get(root,name,"https://data.rcsb.org/graphql",params={"query":query},validate=validate)
    records={}
    for row in json.loads(body)["data"]["entries"]:
        info=(row or {}).get("rcsb_accession_info") or {}
        if all(type(info.get(k)) is int and info[k]>=0 for k in ("major_revision","minor_revision")):
            records[row["rcsb_id"]]=row
    return records,trace


def revision_records(root, wanted, stop, pool):
    work=root/"complete_search"/"revision"
    def target(entry):
        return work/entry/"registered.json"
    records={p:read_json(target(p)) for p in wanted if target(p).is_file()}

    def fetch(entries):
        if stop():
            return {}
        attempts={p:start_attempt(work/p/"attempts") for p in entries}
        token=digest({p:str(paths.relative_to(work)) for p,paths in attempts.items()})
        try:
            results,trace=entry_metadata(root,entries,token)
        except (OSError,RuntimeError,ValueError,KeyError,requests.RequestException) as error:
            results,trace={},{"state":"TECHNICAL_METADATA_FAILURE","reason":str(error)}
        registered={}
        for p,path in attempts.items():
            if p in results:
                registered[p]={"metadata":results[p],"response":trace,"attempt":str(path.relative_to(root))}
                write(target(p),registered[p])
                state="REVISION_REGISTERED"
            else:
                state="REVISION_MISSING_OR_UNVERSIONED" if "state" not in trace else trace["state"]
            write(path,{"state":state,"response":trace,"utc":now()})
        return registered

    for _ in range(ATTEMPTS_PER_INVOCATION):
        todo=[p for p in sorted(wanted-records.keys()) if retry_left(work/p/"attempts")]
        if stop() or not todo:
            break
        chunks=[todo[i:i+60] for i in range(0,len(todo),60)]
        for restored in pool.map(fetch,chunks):
            records.update(restored)
    unresolved={p:("REVISION_RETRY_PENDING" if retry_left(work/p/"attempts") else "REVISION_RETRY_BUDGET_EXHAUSTED")
                for p in wanted-records.keys()}
    return records,unresolved


def fixed_archive_revisions(catalog, wanted, before):
    """Pin archive-only proposals to verified raw source receipts in the frozen catalog."""
    catalog = Path(catalog).resolve()
    versions = {}
    with closing(readonly(catalog)) as db:
        for pdb in sorted(wanted):
            for key, in db.execute(
                "SELECT object_id FROM run_item WHERE pdb_id=? AND stage='FIXED_SOURCE' "
                "AND status='PASS' ORDER BY updated_at DESC, object_id DESC", (pdb,),
            ):
                prefix = f"wwpdb:{pdb}:"
                revision = key[len(prefix):] if key.startswith(prefix) else ""
                fields = revision.split(".")
                if len(fields) == 2 and all(f.isascii() and f.isdecimal() for f in fields):
                    versions[pdb] = revision
                    break
    paths = sealed_source_receipts(catalog, versions, before)
    records = {}
    for pdb, revision in versions.items():
        proofs, _ = verified_fixed_source_receipts(paths.get(pdb, ()), catalog.parents[3])
        pin, _ = from_history({"pdb": pdb, "revision": revision}, proofs)
        if pin is None:
            continue
        try:
            source = gemmi.cif.read(pin["source"][0]).sole_block()
            methods = [gemmi.cif.as_string(v) for v in source.find_values("_exptl.method")]
        except (OSError, RuntimeError, ValueError):
            continue
        if methods != ["X-RAY DIFFRACTION"]:
            continue
        major, minor = map(int, revision.split("."))
        records[pdb] = {
            "metadata": {
                "rcsb_id": pdb, "rcsb_accession_info": {"major_revision": major, "minor_revision": minor},
                "exptl": [{"method": methods[0]}],
            },
            "archived_pin": pin,
            "response": {"origin": "fixed_holo_catalog", "receipt_sha256": pin["receipt_sha256"]},
        }
    return records


def ordered_candidates(route):
    order=route.get("candidate_order",sorted(route["entities"]))
    if len(order)!=len(route["entities"]) or set(order)!=set(route["entities"]):
        raise ValueError("frozen complete-site ranking is not a permutation of candidate entities")
    return order


def publish_snapshot(root,cfg,files):
    """Publish the whole candidate view in one rename, leaving every prior snapshot readable."""
    registration=sha(root/"online_policy.json")
    identity=digest({"registration":registration,"files":files})
    folder=root/"complete_freezes"/identity
    folder.mkdir(parents=True,exist_ok=True)
    for name,value in files.items():
        out=folder/name
        if out.is_file():
            if read_json(out)!=value:
                raise ValueError("candidate snapshot content differs")
        else:
            durable_json(out,value)
    expected={n:sha(folder/n) for n in files}
    expected.update(cfg["holo_input_sha256"])
    manifest=dict(max_assignments=cfg["max_assignments"],max_assemblies=cfg["max_assemblies"],
        catalog=cfg["catalog"],artifacts=expected,code=cfg["code"],online_mode="incremental_query",
        online_policy_sha256=registration,candidate_snapshot=identity)
    m=folder/"complete_inputs.json"
    if m.is_file():
        if read_json(m)!=manifest:
            raise ValueError("candidate snapshot binding differs")
    else:
        durable_json(m,manifest)
    for name in SNAPSHOT_FILES:
        target=root/name
        alias=Path(".complete-active")/name
        if target.is_symlink() and Path(os.readlink(target))==alias:
            continue
        if os.path.lexists(target):
            raise ValueError("online candidate view was replaced by an unregistered file")
        target.symlink_to(alias)
    current=root/".complete-active"
    if not current.is_symlink() or current.resolve()!=folder:
        swap=root/".complete-active.pending"
        swap.unlink(missing_ok=True)
        swap.symlink_to(folder.relative_to(root),target_is_directory=True)
        swap.replace(current)
        sync_path(root)
    return identity


def freeze_complete_online(root,cfg,stop,roster,supplement_sites=()):
    with ThreadPoolExecutor(max_workers=4) as pool:
        routes=dict(pool.map(lambda sid:discover_site(root,"initial",sid,stop),roster))
        secondary=dict(pool.map(lambda sid:discover_site(root,"supplement",sid,stop),supplement_sites))
        initial = {}
        reserve = read_json(root/"run.json").get("apo_title_reserve", 0)
        with closing(readonly(Path(cfg["catalog"]))) if reserve else nullcontext(None) as titles:
            for sid, row in routes.items():
                order = ordered_candidates(row)
                limit = cfg["candidate_limit"]
                if row.get("archived_chain_proposals"):
                    limit = min(limit, PROPOSAL_HEAD)
                elif reserve:
                    order = bounded_title_order(titles, order, limit, reserve)
                initial[sid] = order[:limit]
        proposals={sid:[p for p in ordered_candidates(row) if p not in initial[sid]] for sid,row in secondary.items()}
        added={sid:todo[:min(cfg.get("supplement_candidate_limit",0), cfg["candidate_limit"]-len(initial[sid]))]
               for sid,todo in proposals.items()}
        archived = {p for sid, rows in initial.items() if routes[sid].get("archived_chain_proposals") for p in rows}
        online = {p for sid, rows in initial.items() if not routes[sid].get("archived_chain_proposals") for p in rows}
        online.update(p for rows in added.values() for p in rows)
        # Keep the live pin when the same entry belongs to an established route.
        archive_only = archived - online
        fixed = fixed_archive_revisions(cfg["catalog"], archive_only, cfg.get("cache_before")) if archive_only else {}
        revision, unresolved = revision_records(root, (archived | online) - fixed.keys(), stop, pool)
        revision.update(fixed)
    entries={p:row["metadata"] for p,row in revision.items()}
    pins={}
    for p,row in entries.items():
        info=row["rcsb_accession_info"]
        version=f'{info["major_revision"]}.{info["minor_revision"]}'
        pins[p] = revision[p].get("archived_pin") or {
            "pdb": p, "revision": version, "source": None, "receipt": None, "origin": "frozen_revision",
        }
    pairs={sid:[p for p in choices+added.get(sid,[]) if p in pins] for sid,choices in initial.items()}
    outcomes={}
    effective={}
    for sid,row in routes.items():
        choices=initial[sid]
        extra=added.get(sid,[])
        outcomes[sid]={"status":row["status"],"found":len(row["entities"]),"budget_selected":len(choices),
            "budget_omitted":len(row["entities"])-len(choices),
            "pinned_candidates":sum(p in pins for p in choices),
            "revision_gaps":{p:unresolved[p] for p in choices if p in unresolved}}
        if row.get("archived_chain_proposals"):
            outcomes[sid]["archived_chain_proposals"] = True
        if row.get("sequence_scope_unresolved"):
            outcomes[sid]["sequence_scope_unresolved"] = row["reason"]
        if row.get("sparse_homomer_sequence_proposal"):
            outcomes[sid]["sparse_homomer_sequence_proposal"] = True
        if row.get("sequence_query_errors"):
            outcomes[sid]["sequence_query_errors"] = row["sequence_query_errors"]
        if row.get("accession_query_errors"):
            outcomes[sid]["accession_query_errors"] = row["accession_query_errors"]
        if row.get("sparse_homomer_supplement_deferred"):
            outcomes[sid]["sparse_homomer_supplement_deferred"] = True
        effective[sid]={"entities":{p:row["entities"][p] for p in choices}}
        if sid in secondary:
            other=secondary[sid]
            outcomes[sid]["supplement"]={"status":other["status"],"novel_proposals":len(proposals[sid]),
                "budget_selected":len(extra),"budget_omitted":len(proposals[sid])-len(extra),
                "pinned_candidates":sum(p in pins for p in extra),
                "revision_gaps":{p:unresolved[p] for p in extra if p in unresolved}}
            effective[sid]["entities"].update({p:other["entities"][p] for p in extra})
    discovery=dict(routes=routes,supplement_routes=secondary,screen_routes=effective,
                   entry_revision_evidence=revision,pinned_unique=len(pins),revision_states=unresolved)
    files={"complete_discovery.json":discovery,"complete_pairs.json":pairs,"sources.json":pins,
           "metadata.json":entries,"discovery_outcomes.json":outcomes}
    publish_snapshot(root,cfg,files)
    return pairs,entries,pins,effective,outcomes
