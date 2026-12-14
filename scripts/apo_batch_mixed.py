"""Route a frozen Holo-only cohort and publish one independently qualified site index."""
import argparse
from contextlib import closing
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import time
import re
import subprocess
import sys

from apo_batch_release import bundled_ordinary_scorer, publish_ordinary_availability, require, release, sealed
from apo_c_natural_roster import QC
from apo_c_observed_admission import load_reviews, observed_blockers
from apo_c_pilot import open_catalog, read_json, sha
from apo_screen_holds import classify_issue
from apo_c_site_run import CompleteCandidateTimeout, complete_stop_epoch, site_path, writer_lock
from apo_c_standard_discovery import checked_index
from apo_c_use_decisions import current_decisions, current_index
from holo_archive_runtime import durable_json


CODE = Path(__file__).resolve().parent
BRANCHES = ('ordinary', 'complex')


def fixed(path, value):
    if path.exists():
        # Compare the persisted JSON representation, including tuple-based
        # source locators that are stored as arrays.
        require(read_json(path) == json.loads(json.dumps(value)), f'frozen input changed: {path}')
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        durable_json(path, value)


def partition(total, counts):
    active = sum(counts.values())
    if not active:
        return dict.fromkeys(BRANCHES, 0)
    ordinary = total * counts['ordinary'] // active
    return {'ordinary': ordinary, 'complex': total - ordinary}


def evidence(name):
    value, expected = os.getenv(name), os.getenv(name + '_SHA256')
    if not value and not expected:
        return {}, None
    require(value and expected and sha(Path(value)) == expected, f'{name} fingerprint differs')
    rows = read_json(Path(value))
    require(isinstance(rows, dict), f'invalid {name} manifest')
    return rows, expected


def route(case, db, roles, scopes, observed=None, *, scope_evidence=None, target_ccd=None):
    sid, identity = case['id'], case['identity']
    require(re.fullmatch(r'holo:[A-Za-z0-9]{4}:[A-Za-z0-9]+',sid) and sid.split(':')[1] == case['pdb'], 'invalid System ID')
    row = db.execute("SELECT pdb_id,status,output_uri,error_message FROM run_item WHERE object_id=? "
                     "AND stage='STRUCTURE_OBSERVATION' ORDER BY updated_at DESC,run_id DESC LIMIT 1", (sid,)).fetchone()
    if not row or not row[2]:
        return 'deferred', ['current_catalog_observation_unavailable'], None
    record = json.loads(row[3])
    src = record['files']['source_mmcif']
    if row[1]=='OBSERVED' and (record.get('system_id')!=sid or case['pdb']!=row[0] or case['system_uri']!=row[2]
            or identity!=record['identity'] or case['source_uri']!=src['path'] or identity['source_sha256']!=src['sha256']
            or case['qc']!=record['qc']):
        return 'deferred',['observed_review_identity_mismatch'],record.get('role')
    require((case['pdb'], case['system_uri'], identity, case['source_uri'], identity['source_sha256'], case['qc']) ==
            (row[0], row[2], record['identity'], src['path'], src['sha256'], record['qc']),
            f'roster differs from frozen catalog: {sid}')
    for manifest, assertion in ((roles, 'OBSERVED_BOUND_TARGET'), (scopes, 'OBSERVED_COMPLETE_TARGET_SCOPE')):
        if sid in manifest:
            r = manifest[sid]
            require(r.get('identity') == identity and r.get('system_id') == sid and r.get('assertion') == assertion
                    and r.get('basis'), f'unbound Holo evidence: {sid}')
    kind = record.get('type') or {}
    reasons = ['qc_' + k for k in QC if record['qc'].get(k) != 'PASS']
    if row[1]=='OBSERVED':
        reasons.extend(observed_blockers(record, observed))
    if row[1] not in ('REGISTERED', 'REVIEW', 'OBSERVED') or record.get('role') not in ('PASS','REVIEW'):
        reasons.append('catalog_status_or_role')
    if len(identity['model_scope']) != 1:
        reasons.append('model_scope')
    if kind.get('whole_partner_unresolved') or kind.get('partial_observation'):
        reasons.append('incomplete_partner_metadata')
    receptors, members = len(identity['binding_instances']), len(identity['target_residue_instances'])
    target = kind.get('primary_class')
    if not receptors or not members:
        reasons.append('missing_receptor_or_target_instances')
    if target == 'SMALL_MOLECULE' and members == 1:
        branch = 'ordinary' if receptors == 1 else 'complex'
    elif target in ('PEPTIDE', 'CARBOHYDRATE'):
        branch = 'complex'
    else:
        branch = 'deferred'
        reasons.append('target_type_or_members_outside_validated_scope')
    if sid in roles:
        require(re.fullmatch('[a-f0-9]{64}',roles[sid].get('review_source_sha256','')), 'missing role evidence fingerprint')
    if branch == 'complex' and not reasons:
        from apo_c_complex_pilot import holo_view, open_original
        import gemmi
        try:
            block, structure, _ = open_original(src['path'],row[0],identity['revision'],src['sha256'])
            if len(structure) != 1 or identity['model_scope'] != [structure[0].num]:
                reasons.append('model_scope')
            if [gemmi.cif.as_string(x) for x in block.find_values('_exptl.method')] != ['X-RAY DIFFRACTION']:
                reasons.append('experiment_method')
            if not reasons:
                view = holo_view(block,structure,structure[0],identity,allow_aligned_register=True,
                                 target_ccd=target_ccd)
                flags = view[6] if row[1] == 'OBSERVED' else [
                    reason for reason in view[6] if reason != 'HOLO_TARGET_OR_SITE_ALTERNATIVES']
                reasons.extend(flags)
                if not view[7]['complete'] and not flags:
                    reasons.append('incomplete_target_scope')
                if reasons and scope_evidence is not None:
                    scope_evidence.update(source_sha256=src['sha256'], issues=view[7]['issues'],
                                          terminal_chemistry=view[7].get('terminal_chemistry', []),
                                          required_receptor_copies=[item[0] for item in identity['binding_instances']])
                if scope_evidence is not None and "component_dictionary" in view[7]:
                    scope_evidence["component_dictionary"] = view[7]["component_dictionary"]
        except (ValueError, OSError, RuntimeError) as error:
            return 'deferred', ['technical_fixed_holo_evidence_unreadable',str(error)], record.get('role')
    return ('deferred' if reasons else branch), reasons, record.get('role')


def invoke(python, script, *args):
    subprocess.run([str(python), '-B', str(CODE / script), *map(str, args)], check=True)


def screen_complex(root, cases, opts, budget, seconds, roles, scopes, binding):
    fixed(root / 'samples.json', cases)
    fixed(root / 'complete_holo_inputs.json', {c['id']: c for c in cases})
    fixed(root / 'run.json', dict(catalog=opts['catalog'], use_decisions=binding,
                                  complete_aligned_register=True, complete_construct_footprint=True,
                                  complete_allow_exact_local_fit=True,
                                  complete_defer_sparse_homomer=True,
                                  **({"target_ccd": opts["target_ccd"]} if opts.get("target_ccd") else {}),
                                  **opts.get("complete_scale_settings", {}),
                                  complete_local_alignment='isolated_anchor_stable_projection_v5_local_shell'))
    fixed(root / 'use_decisions.json', read_json(Path(opts['policy'])))
    for filename, data in [('holo_role_review.json', roles), ('reviewed_holo_complete_scope.json', scopes)]:
        fixed(root / filename, {c['id']:data[c['id']] for c in cases if c['id'] in data})
    if (root / 'dispatch_closeout.json').is_file():
        sealed(root)
        return
    args = ['--complete-sites', '--fetch-missing', '--workers', opts['workers'], '--fetch-workers', '4',
            '--complete-candidate-seconds', opts['candidate_seconds'],
            '--max-fetch-attempts', '2', '--fetch-deadline', '90', '--complete-network-revisions', budget,
            '--complete-candidate-limit', opts['limit'], '--complete-wall-seconds', seconds,
            '--complete-supplement-candidates', '8',
            '--apo-cache-runs', opts['cache'], '--apo-cache-before', opts['cutoff']]
    if (root / 'online_policy.json').is_file():
        args.append('--resume')
    elif opts.get('share_complete_pool'):
        args.extend(['--shared-fetch-root', opts['pool']])
    if opts.get('pipelined_complex'):
        args.append('--async-delivery')
    if opts.get('yield_download_retry'):
        args.append('--release-retry-slot')
    invoke(sys.executable, 'apo_c_coordinate_screen.py', root, *args)
    screen = read_json(root / 'online_status.json')
    require(screen['state'] in ('screened', 'screened_with_source_gaps', 'screened_with_discovery_gaps',
                                'screened_with_supplement_continuation'),
            f"complex dispatch incomplete: {screen['state']}")
    initial = root / 'complete_initial_closeout.json'
    if (initial.is_file() and screen.get('phase') == 'initial'
            and time() < complete_stop_epoch(root, read_json(root / 'online_policy.json'))):
        from apo_c_complete_online import supplement_plan
        plan = supplement_plan(root, read_json(initial),
                               {"supplement_candidate_limit": 8, "defer_sparse_homomer": True})
        if any(site["maximum_new_candidates"] for site in plan["sites"].values()):
            # The second pass uses the registered snapshot and remaining wall/candidate budgets.
            invoke(sys.executable, 'apo_c_coordinate_screen.py', root, '--complete-sites', '--resume')
            screen = read_json(root / 'online_status.json')
            require(screen['state'] in ('screened', 'screened_with_source_gaps', 'screened_with_discovery_gaps',
                                        'screened_with_supplement_continuation'),
                    f"complex supplement incomplete: {screen['state']}")
    native = read_json(root / 'controlled_use_index.json')
    require(native == current_index(root, current_decisions(root, required=True)), 'complex index changed')
    fixed(root / 'dispatch_consumer_index.json', native)
    fixed(root / 'holo_admission.json', {'sites': {c['id']:dict(status='READY_FOR_DISCOVERY', reasons=[]) for c in cases}})
    outcomes = read_json(root / 'discovery_outcomes.json')
    by_site = {}
    for case in cases:
        sid = case['id']
        entry = outcomes[sid]
        issues = dict(entry.get('revision_gaps', {}))
        measurements, blockers, limited, incomplete = {}, set(), {}, []
        slow = []
        local = site_path(root, sid)
        for pdb in read_json(root / 'complete_pairs.json')[sid]:
            path = local / 'screen' / pdb / 'screen.json'
            if not path.is_file():
                issues[pdb] = 'SCREEN_NOT_COMMITTED'
                continue
            row = read_json(path)
            measurements[pdb] = row['status']
            blockers.update(row.get('holo_scope_reasons', []))
            if any(assembly.get("mapping_status") in (
                "JOINT_MEASUREMENT_BOUNDED_PREFIX", "ASSIGNMENT_BUDGET_EXHAUSTED",
            ) for assembly in row.get("assemblies", ())):
                incomplete.append(pdb)
            evidence_types = [k for k in ('observed_target_evidence','construct_footprint_evidence') if row.get(k)]
            if evidence_types:
                limited[pdb] = dict(screen_sha256=sha(path), evidence_fields=evidence_types)
            receipt = local/'deliveries'/(pdb+'.technical.json')
            if row['status'] == 'TECHNICAL' or receipt.is_file():
                reason = read_json(receipt).get('reason') if receipt.is_file() else row.get('reason')
                issues[pdb] = reason or 'DELIVERY_TECHNICAL'
                if reason == CompleteCandidateTimeout.reason:
                    slow.append(pdb)
        classes = {pdb: [classify_issue(reason)] for pdb, reason in issues.items()
                   if pdb not in slow and pdb not in entry.get("revision_gaps", {})}
        by_site[sid] = dict(technical=issues, measurements=measurements,
                            **({"technical_classes": classes} if classes else {}),
                            holo_blockers=sorted(blockers), limited_evidence=limited,
                            assignment_budget_candidates=incomplete)
        if slow:
            by_site[sid]['candidate_time_budget'] = sorted(slow)
    inputs = {p:sha(root / p) for p in ('samples.json','run.json','complete_holo_inputs.json','use_decisions.json',
                                         'holo_role_review.json','reviewed_holo_complete_scope.json')}
    fixed(root / 'dispatch_registration.json', dict(inputs=inputs))
    files = {n:sha(root / n) for n in ('dispatch_registration.json','holo_admission.json','dispatch_consumer_index.json',
                                        'complete_inputs.json','complete_pairs.json','complete_discovery.json','discovery_outcomes.json',
                                        'online_policy.json','online_status.json','controlled_use_index.json','source_delivery_cost.json')}
    fixed(root / 'dispatch_closeout.json', dict(screen={'state':'screened','native':screen}, discovery=outcomes,
                                               by_site=by_site, files=files))


def assembly_directory(root, pool, shared):
    """Share only exports, in a namespace separate from per-site science."""
    require(shared in ("0", "1"), "APO_SHARED_ASSEMBLIES must be 0 or 1")
    if shared == "0":
        return root.parent / "assembly_assets"
    parent = Path(pool).resolve(strict=True)
    target = parent / "assembly_assets"
    require(parent.is_dir() and target.resolve() == target and not parent.is_relative_to(root.resolve()),
            "invalid shared assembly pool")
    return target


def batch(root, freeze, name):
    manifest = read_json(freeze)
    roster = freeze.parent / (name + '.json')
    catalog = Path(manifest['catalog'])
    cases = read_json(roster)
    require(re.fullmatch(r'smoke|natural_(?:0[1-9]|10)|part_[0-9]{6}',name)
            and sha(roster) == manifest['files'][roster.name] and 1 <= len(cases) <= 100
            and len({c['id'] for c in cases}) == len(cases), 'invalid mixed roster')
    stat = catalog.stat()
    require((stat.st_size,stat.st_mtime_ns) == (manifest['catalog_size_bytes'],manifest['catalog_mtime_ns']), 'catalog changed')
    roles, role_sha = evidence('APO_HOLO_ROLES')
    scopes, scope_sha = evidence('APO_HOLO_SCOPES')
    observed, observed_sha = load_reviews()
    opts = dict(catalog=str(catalog), policy=os.environ['APO_POLICY'], cache=os.environ['APO_CACHE'],
                pool=os.environ['APO_POOL'], cutoff=os.environ['APO_CACHE_BEFORE'], scorer=os.environ['APO_SCORER'],
                scorer_sha=os.environ['APO_SCORER_SHA256'], review_python=os.environ['APO_REVIEW_PYTHON'],
                limit=int(os.getenv('APO_CANDIDATE_LIMIT', '256')), cold=int(os.getenv('APO_COLD_LIMIT', '128')),
                wall=int(os.getenv('APO_DISPATCH_SECONDS', '14400')),
                workers=int(os.getenv('APO_SCREEN_WORKERS', '8')),
                candidate_seconds=int(os.getenv('APO_COMPLETE_CANDIDATE_SECONDS', '180')))
    share_complete_pool = os.getenv('APO_SHARE_COMPLETE_POOL', '0')
    require(share_complete_pool in ('0', '1'), 'APO_SHARE_COMPLETE_POOL must be 0 or 1')
    if share_complete_pool == '1':
        opts['share_complete_pool'] = True
    for env, key in (('APO_PIPELINED_COMPLEX', 'pipelined_complex'),
                     ('APO_YIELD_DOWNLOAD_RETRY', 'yield_download_retry'),
                     ('APO_COMPRESS_SCREEN_EVIDENCE', 'compress_screen_evidence'),
                     ('APO_REVIEW_THREE_ANCHOR_NEIGHBOR', 'review_three_anchor_neighbor')):
        value=os.getenv(env, '0')
        require(value in ('0','1'), f'{env} must be 0 or 1')
        if value == '1':
            opts[key] = True
    gzip = os.getenv("APO_GZIP_ASSEMBLIES", "0")
    require(gzip in ("0", "1"), "APO_GZIP_ASSEMBLIES must be 0 or 1")
    if gzip == "1":
        opts["gzip_assemblies"] = True
    ccd, ccd_sha = os.getenv("APO_TARGET_CCD"), os.getenv("APO_TARGET_CCD_SHA256")
    if ccd or ccd_sha:
        from apo_c_target_scope import load_target_ccd
        require(bool(ccd and re.fullmatch("[a-f0-9]{64}", ccd_sha or "")),
                "target CCD requires a fixed SHA-256")
        path = str(Path(ccd).resolve(strict=True))
        load_target_ccd(path, ccd_sha)
        opts["target_ccd"] = {"path": path, "sha256": ccd_sha}
    scale = os.getenv("APO_SCALE_CONTRACT", "0")
    require(scale in ("0", "1"), "APO_SCALE_CONTRACT must be 0 or 1")
    shared = os.getenv("APO_SHARED_ASSEMBLIES", "0")
    require(shared == "0" or (scale == "1" and share_complete_pool == "1" and gzip == "1"),
            "shared assemblies require the registered shared pool and gzip scale contract")
    archive, archive_sha = os.getenv("APO_ARCHIVED_CHAIN_INDEX"), os.getenv("APO_ARCHIVED_CHAIN_INDEX_SHA256")
    if archive or archive_sha:
        require(scale == "1" and archive and re.fullmatch("[a-f0-9]{64}", archive_sha or ""),
                "archive index requires the scale contract and a fixed SHA-256")
    if scale == "1":
        settings = {
            "complete_measure_bounded_prefix": True,
            "apo_title_reserve": 4,
            "complete_assembly_cache": str(assembly_directory(root, opts["pool"], shared)),
        }
        opts["ordinary_assembly_cache"] = settings["complete_assembly_cache"]
        opts["sifts_candidate_cache"] = str(root.parent / "sifts_candidate_cache" / sha(freeze))
        settings["sifts_candidate_cache"] = opts["sifts_candidate_cache"]
        if opts.get("gzip_assemblies"):
            settings["gzip_assemblies"] = True
        if archive:
            bound = {"path": archive, "sha256": archive_sha}
            settings["archived_chain_index"] = {"path": str(checked_index(bound)), "sha256": archive_sha}
        opts["complete_scale_settings"] = settings
    from apo_c_worker_budget import binding as cpu_binding, metadata_binding

    readback = int(os.getenv("APO_ORDINARY_READBACK_WORKERS", "0"))
    review_workers = int(os.getenv("APO_ORDINARY_REVIEW_WORKERS", "1"))
    overlap = os.getenv("APO_OVERLAP_BRANCHES", "0")
    require(0 <= readback <= 8 and 1 <= review_workers <= 16 and overlap in ("0", "1"),
            "invalid ordinary pipeline budget")
    register_review = os.getenv("APO_REVIEW_DEPOSITED_REGISTER", "0")
    require(register_review in ("0", "1"), "invalid deposited residue review mode")
    if register_review == "1":
        opts["review_deposited_register"] = True
    spatial_index = os.getenv("APO_REVIEW_SPATIAL_INDEX", "0")
    require(spatial_index in ("0", "1"), "invalid spatial review mode")
    if spatial_index == "1":
        opts["review_spatial_index"] = True
    retry = int(os.getenv("APO_ASSEMBLY_RETRY_SECONDS", "0"))
    require(0 <= retry <= 600, "assembly retry must be between 0 and 600 seconds")
    if retry:
        opts["assembly_retry_seconds"] = retry
    prefetch = os.getenv("APO_ORDINARY_PREFETCH", "0")
    require(prefetch in ("0", "1"), "invalid ordinary prefetch mode")
    if prefetch == "1":
        opts["ordinary_prefetch"] = True
    if readback:
        opts["ordinary_readback_workers"] = readback
    if review_workers != 1:
        opts["ordinary_review_workers"] = review_workers
    budget = cpu_binding()
    if budget is not None:
        opts["cpu_budget"] = budget
    if metadata := metadata_binding():
        opts["metadata_budget"] = metadata
    if overlap == "1":
        require(budget is not None, "overlapping branches require a shared CPU budget")
        opts["overlap_branches"] = True
    if 'APO_COMPLEX_REVIEW_WORKERS' in os.environ:
        opts['complex_review_workers'] = int(os.environ['APO_COMPLEX_REVIEW_WORKERS'])
        require(1 <= opts['complex_review_workers'] <= 32, 'invalid complex review workers')
    require(opts['cold'] >= 0 and opts['limit'] >= 1 and opts['wall'] >= 200
            and 1 <= opts['workers'] <= 32 and 1 <= opts['candidate_seconds'] <= opts['wall'],
            'invalid resource budget')
    require(sha(Path(opts['scorer'])) == opts['scorer_sha'], 'scorer fingerprint differs')
    if bundle := os.getenv("APO_REVIEW_BUNDLE_SHA256"):
        bundled_ordinary_scorer(Path(opts["scorer"]))
        opts["review_bundle_sha256"] = bundle
    policy = read_json(Path(opts['policy']))
    fixed(root / 'use_decisions.json', policy)
    binding = {'version':policy['version'],'sha256':sha(root / 'use_decisions.json')}
    fixed(root / 'run.json', dict(catalog=str(catalog), use_decisions=binding,
                               **({"target_ccd": opts["target_ccd"]} if opts.get("target_ccd") else {})))
    fixed(root / 'samples.json', cases)
    routes = {}
    with closing(open_catalog(catalog)) as db:
        for case in cases:
            scope = {}
            branch, reasons, role = route(case, db, roles, scopes, observed, scope_evidence=scope,
                                         target_ccd=opts.get("target_ccd"))
            routes[case['id']] = dict(branch=branch, reasons=reasons, holo_ligand_role=role)
            if scope:
                routes[case['id']]['target_scope_evidence'] = scope
    fixed(root / 'mixed_routes.json', routes)
    groups = {key:[c for c in cases if routes[c['id']]['branch'] == key] for key in BRANCHES}
    counts = {k:len(v) for k,v in groups.items()}
    budgets, seconds = partition(opts['cold'], counts), partition(opts['wall'], counts)
    inputs = {n:sha(root / n) for n in ('samples.json','use_decisions.json','mixed_routes.json','run.json')}
    fixed(root / 'dispatch_registration.json', dict(inputs=inputs, options=opts, freeze_sha256=sha(freeze),
          roster_sha256=sha(roster), role_sha256=role_sha, scope_sha256=scope_sha, observed_review_sha256=observed_sha, cold_by_branch=budgets,
          seconds_by_branch=seconds, policy_source_sha256=sha(Path(opts['policy'])),
          code={p.name:sha(p) for p in sorted(CODE.glob('*.py'))}, launcher_sha256=sha(CODE/'apo_batch.sh')))
    def run_branch(key, cohort):
        if not cohort:
            return
        child = root / key
        if key == 'ordinary':
            directory = root / 'ordinary_freeze'
            file = directory / (name + '.json')
            fixed(file, cohort)
            fixed(directory/'freeze.json', dict(manifest, files={file.name:sha(file)}))
            opts_role = []
            if roles:
                role_file = directory/'roles.json'
                fixed(role_file, {c['id']:roles[c['id']] for c in cohort if c['id'] in roles})
                opts_role = ['--role-review',role_file]
            prefetched = None
            if opts.get("ordinary_prefetch") and not (child / "dispatch_closeout.json").is_file():
                child.mkdir(parents=True, exist_ok=True)
                with (child / "prefetch_review.log").open("ab", buffering=0) as log:
                    prefetched = subprocess.Popen(
                        [opts["review_python"], "-B", str(CODE / "apo_batch_prefetch.py"),
                         str(child), opts["scorer"], opts["scorer_sha"], str(min(review_workers, 4))],
                        stdin=subprocess.DEVNULL, stdout=log, stderr=log)
            try:
                invoke(sys.executable, 'apo_c_ordinary_dispatch.py', child, '--freeze',directory/'freeze.json',
                       '--batch',name,'--policy',root/'use_decisions.json','--shared-pool',opts['pool'],
                       '--cache-runs',opts['cache'],'--cache-before',opts['cutoff'],'--coordinate-revisions',budgets[key],
                       '--candidate-limit',opts['limit'],'--workers',opts['workers'],
                       *(['--readback-workers', opts['ordinary_readback_workers']] if opts.get('ordinary_readback_workers') else []),
                       '--discovery-seconds',min(1800,seconds[key]//2),
                       '--dispatch-seconds',seconds[key],*opts_role,
                       *(['--release-retry-slot'] if opts.get('yield_download_retry') else []),
                       *(['--compress-screen-evidence'] if opts.get('compress_screen_evidence') else []),
                       *(['--ordinary-assembly-cache', opts['ordinary_assembly_cache'],
                          '--sifts-candidate-cache', opts['sifts_candidate_cache']]
                         if opts.get('ordinary_assembly_cache') else []),
                       *(['--gzip-assemblies'] if opts.get('gzip_assemblies') else []),
                       *(['--review-three-anchor-neighbor'] if opts.get('review_three_anchor_neighbor') else []))
            finally:
                if prefetched is not None:
                    try:
                        prefetched.wait(timeout=20)
                    except subprocess.TimeoutExpired:
                        prefetched.terminate()
                        prefetched.wait(timeout=10)
            invoke(opts['review_python'],'apo_batch_release.py','review',child,opts['scorer'],opts['scorer_sha'],child/'independent.json')
            if not (root / 'current_consumption.json').exists():
                publish_ordinary_availability(root, child / 'independent.json')
        else:
            screen_complex(child, cohort, opts, budgets[key], seconds[key], roles, scopes, binding)
            invoke(sys.executable,'apo_mixed_review.py',child,opts['scorer'],opts['scorer_sha'],child/'independent.json')
    if opts.get("overlap_branches") and all(groups.values()):
        with ThreadPoolExecutor(2) as pool:
            tasks = [pool.submit(run_branch, key, cohort) for key, cohort in groups.items()]
            for task in tasks:
                task.result()
    else:
        for key, cohort in groups.items():
            run_branch(key, cohort)
    if opts.get("review_bundle_sha256") and groups.get("ordinary"):
        require(read_json(root / "ordinary/independent.json").get("review_bundle_sha256")
                == opts["review_bundle_sha256"], "independent review used a different bundle")
    return combine(root, routes, opts['scorer_sha'])


def combine(root, routes, scorer_sha):
    (root/'by_site').mkdir(exist_ok=True)
    admissions, outcomes, by_site, records = {}, {}, {}, []
    files = {'dispatch_registration.json':sha(root/'dispatch_registration.json')}
    for key in BRANCHES:
        ids = {sid for sid,v in routes.items() if v['branch'] == key}
        if not ids:
            continue
        child = root / key
        samples, _ = sealed(child)
        close = read_json(child/'dispatch_closeout.json')
        feedback = read_json(child/'independent.json')
        require(ids == set(samples) and feedback['dispatch_sha256'] == sha(child/'dispatch_closeout.json')
                and feedback['scorer_sha256'] == scorer_sha and feedback['schema'] == 1, 'child review mismatch')
        records.extend(feedback['records'])
        for sid in ids:
            dest, source = site_path(root,sid), site_path(child,sid)
            if source.is_dir():
                dest.parent.mkdir(exist_ok=True)
                if not dest.is_symlink():
                    dest.symlink_to(source,target_is_directory=True)
                require(dest.resolve(strict=True)==source.resolve(strict=True), 'foreign mixed site directory')
        admissions.update(read_json(child/'holo_admission.json')['sites'])
        by_site.update(close['by_site'])
        outcomes.update(close['discovery'])
        for name in ('dispatch_closeout.json', 'independent.json'):
            files[f'{key}/{name}'] = sha(child/name)
    for sid,row in routes.items():
        if row['branch'] == 'deferred':
            status = ('TECHNICAL_HOLO_ADMISSION' if 'technical_fixed_holo_evidence_unreadable' in row['reasons']
                      else 'HOLO_EXPERIMENT_OUTSIDE_SCOPE' if 'experiment_method' in row['reasons'] else 'HOLO_SCIENCE_DEFERRED')
            admissions[sid] = dict(status=status,reasons=row['reasons'])
            if scope := row.get('target_scope_evidence'):
                admissions[sid]['target_scope_evidence'] = scope
            outcomes[sid] = admissions[sid]
            by_site[sid] = dict(technical={},measurements={})
    require(set(outcomes)==set(routes)==set(admissions)==set(by_site),'incomplete mixed site ledger')
    outcomes = {sid:dict(value, holo_ligand_role=routes[sid]['holo_ligand_role']) for sid,value in outcomes.items()}
    fixed(root/'holo_admission.json', dict(sites=admissions))
    fixed(root/'discovery_outcomes.json',outcomes)
    fixed(root/'dispatch_consumer_index.json',current_index(root,current_decisions(root,required=True)))
    for name in ('dispatch_consumer_index.json','holo_admission.json','discovery_outcomes.json','mixed_routes.json'):
        files[name] = sha(root/name)
    fixed(root/'dispatch_closeout.json',dict(screen={'state':'screened'}, files=files, discovery=outcomes,by_site=by_site))
    result = root/'mixed_independent_review.json'
    fixed(result,dict(schema=1,dispatch_sha256=sha(root/'dispatch_closeout.json'),scorer_sha256=scorer_sha,records=records))
    return release(root,result,sha(result))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('freeze', type=Path)
    parser.add_argument('batch')
    args = parser.parse_args()
    root = args.root.resolve()
    with writer_lock(root/'.mixed-writer.lock'):
        print(json.dumps(batch(root,args.freeze.resolve(strict=True),args.batch)))
