"""Build the public APHCP status from selected, accepted local receipts."""
from datetime import date, datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import re


STATUS = 'docs/public/status.md'
SOURCES = 'config/public_review_sources.local.json'
REGISTRATION = ('REGISTERED', 'REVIEW', 'OUT_OF_SCOPE')
OBSERVATIONS = (*REGISTRATION, 'OBSERVED', 'PREPARATION_USE_RECORDED')
PENDING = {
    'm3_new_batch': 'Use a genuinely new input batch to verify registration and chemistry annotation end to end.',
    'm3_effective_decision': 'Verify that lookup selects the effective scientific decision while retaining its history.',
    'm3_long_tail': 'Reduce repeat Assembly preparation during independent readback for entries with many systems; measure throughput on the next authorized window.',
    'm3_rolling_measurement': 'Measure sustained whole-catalog throughput and allocated storage; the bounded scale gate is not a completion date.',
    'm3_scale': 'Measure sustained throughput on a separately approved production increment; the bounded pilot is not a scale estimate.',
    'm3_retry_balance': 'Verify that sustained recovery keeps pace with mainline technical gaps before resuming large-scale rolling production.',
    'm3_connectivity': 'Keep partner-connection and role exceptions under review; the bounded pilot does not broaden scientific acceptance.'
}
SHA = re.compile(r'[0-9a-f]{64}')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def runtime_fingerprint(payload):
    """Hash the public executable inputs, independent of review docs and tests."""
    prefixes = ('src/', 'scripts/', 'migrations/', 'config/', 'workflow/')
    dependencies = {'pyproject.toml', 'requirements-local.txt', 'requirements-server.txt', '.streamlit/config.toml'}
    review_tools = {'scripts/public_review_status.py', 'scripts/sync_github.py'}
    rows = [[name, sha256(data.replace(b"\r\n", b"\n")).hexdigest()] for name, data in sorted(payload.items())
            if (name.startswith(prefixes) or name in dependencies) and name not in review_tools]
    return sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest()


def receipt(root, name):
    base = (root / 'reports/inventory').resolve()
    path = (base / name).resolve()
    require(path.is_relative_to(base) and path.suffix == '.json', 'Receipt must be JSON inside reports/inventory')
    raw = path.read_bytes()
    return json.loads(raw.decode('utf-8-sig')), sha256(raw).hexdigest()


def count(value):
    require(type(value) is int and value >= 0, 'Expected a nonnegative count in receipt')
    return value


def counts(section, names):
    return {key: count(section.get(key, 0)) for key in names}


def utc(value):
    dt = datetime.fromisoformat(value.replace('Z', '+00:00'))
    require(dt.tzinfo is not None, 'Verification timestamp must carry a time zone')
    return dt.astimezone(timezone.utc).isoformat(timespec='seconds')


def code_link(verified, current):
    if verified is None:
        return 'Unknown: the historical Run is not pinned to a public runtime fingerprint.'
    require(isinstance(verified, str) and SHA.fullmatch(verified), 'Invalid verified public runtime fingerprint')
    if verified == current:
        return 'The accepted evidence covers this public runtime fingerprint.'
    return f'Current public runtime is not covered by this evidence (verified runtime: `{verified}`).'


def pilot_section(root, source):
    pilot, _ = receipt(root, source)
    transition = pilot['transition']
    keys = ('INDEX_MATCH', 'INDEX_VERSION_MISMATCH', 'NO_LIGAND_ANNOTATION')
    routes = counts(pilot['strata'], keys)
    exported = counts(pilot['entry_routes_with_readback'], keys)
    states = counts(pilot['m3_outcomes'], REGISTRATION)
    systems = pilot['system_statuses']
    require(pilot['status'] == 'PASS' and pilot['formal_release_count'] == 0 and
            pilot['protected_registries_unchanged'] is True and pilot['replay_preserved_files_and_results'] is True and
            all(transition[k] is True for k in ('test_only','reverse_order_pass','same_system','same_files','catalog_pass')) and
            sum(routes.values()) == pilot['entries'] and all(0 < exported[k] <= routes[k] for k in keys) and
            sum(map(count,systems.values())) == pilot['candidate_count'] and
            sum(states.values()) == pilot['registration_count'] == systems['EXPORTED_READBACK'],
            'Incremental M3 pilot receipt is incomplete or inconsistent')
    return f"""## M3 · New-batch pilot (unpublished)

- Independently verified: **{utc(pilot['verified_utc'])}**. **{sum(routes.values()):,}** new entries: **{routes[keys[0]]:,}** same-revision, **{routes[keys[1]]:,}** different-revision, and **{routes[keys[2]]:,}** without PLINDER ligand annotations.
- **{count(pilot['candidate_count']):,}** candidate systems, **{systems['EXPORTED_READBACK']:,}** structures read back. **{states['REGISTERED']:,}** newly confirmed in this isolated staging batch and **{states['REVIEW']:,}** held with files retained. These numbers are separate from the historical totals above.
- A test-only `REVIEW` → `REGISTERED` transition preserved the same system and files, retained both decisions, and was independent of run order. Replaying the real batch reused its outputs.

"""


def production_section(root, source, heading="First continuous production batch"):
    batch, _ = receipt(root, source)
    frozen = count(batch['frozen_entries']); originals = count(batch['originals_verified'])
    structures = batch['structural_states']; decisions = batch['review_dispositions']
    fetched = count(batch['archive_network_bytes']); systems = count(batch['new_catalog_queryable'])
    require(batch['status'] == 'STAGED_COMPLETE' and not batch['pending_technical'] and
            frozen == originals == sum(map(count, batch['entry_statuses'].values())) and
            count(batch['candidates']) == sum(map(count, structures.values())) and
            sum(map(count, decisions.values())) <= count(structures['EXPORTED_READBACK']) and
            systems <= structures['EXPORTED_READBACK'] and
            count(batch['catalog_queryable_total']) >= systems and batch['same_input_reused'] is True and
            batch['unified_lookup_verified'] is True and batch['targeted_retry_verified'] is True,
            'Continuous M3 verification or replay is incomplete')
    left, right = map(date.fromisoformat, batch['window'])
    elapsed = batch['pipeline_seconds']
    require(left < right and type(elapsed) in (int, float) and 0 < elapsed < 86400 * 30,
            'Invalid continuous production window or measurement')
    return f'''## M3 · {heading} (unpublished)

- Independently verified: **{utc(batch['verified_utc'])}**. First release dates from **{left}** (included) to **{right}** (excluded).
- **{frozen:,}** exact-revision originals verified; **{count(batch['candidates']):,}** candidates, **{structures['EXPORTED_READBACK']:,}** read back and **{systems:,}** new retrievable systems. **{count(decisions.get('REGISTERED',0)):,}** confirmed in staging; **{count(decisions.get('REVIEW',0)):,}** held for review. Unified catalog: **{batch['catalog_queryable_total']:,}** retrievable systems.
- **{fetched:,} bytes** of archival response bodies; **{elapsed:.1f} s** for the production pipeline in this window. Replaying the same input reused committed phases. In a separate control, the resume command repaired one failed Entry without modifying prior results.

'''


def recovery_section(root, name):
    r, _ = receipt(root, name)
    first, later = r['fourth_batch'], r['isolated']
    require(r['scope'] == 'ISOLATED_ONLY' and r['live_head_unchanged'] is True and
            count(first['entries']) == count(first['reused']) + count(first['recovered']) and
            count(later['settled']) == count(later['entries']) and
            later['next_primary_before_retry'] is True and later['replay_unchanged'] is True and
            count(later['retry_receipts']) == 1 and count(first['releases']) == 0,
            'Missing completed isolated rolling recovery evidence')
    return f'''## M3 · Rolling recovery control (isolated, unpublished)

- Verified: **{utc(r['verified_utc'])}**. The interrupted batch reconciled **{first['entries']:,}** entries in an isolated catalog: **{first['reused']:,}** reused, **{first['recovered']:,}** recovered. The live catalog pointer was left in place.
- A separate **{later['entries']:,}**-entry control sealed its next primary batch before the slow-file retry merged. A bounded Range retry recovered the previously partial archive bodies. The retry wave merged once, and replay did not change committed receipts.
- This is engineering verification on already scoped entries. Sustained production throughput and the live controller handoff are outside this control.

'''


def rolling_gate_section(root, name):
    r, _ = receipt(root, name)
    batches = r['main_new_batches']
    pending = sum(len(v) for v in r['pending'].values())
    require(r['status'] == 'PAUSED_OBSERVATION_LIMIT' and len(batches) == 2 and
            all(r[key] is True for key in ('old_hashes_unchanged', 'observed_no_batch_7',
                                           'writer_locks_free', 'seed_records_preserved')) and
            count(r['settled']) + pending == count(r['attempted']) and
            r['attempted'] + count(r['unattempted']) == count(r['frozen_rolling_entries']) and
            count(r['confirmed']) <= count(r['queryable']) and count(r['releases']) == 0,
            'Production recovery gate evidence is incomplete')
    attempts = sum(count(b['frozen']) for b in batches.values())
    pending_main = sum(len(b['pending_final']) for b in batches.values())
    attempt_times = [b['wall_from_previous_gate_s'] for _, b in sorted(batches.items())]
    require(attempts > 0 and 0 <= pending_main <= attempts and
            all(type(t) in (float, int) and t > 0 for t in attempt_times), 'Invalid production recovery samples')
    seal = ' / '.join(f'{t:.1f} s' for t in attempt_times)
    return f'''## M3 · Bounded production recovery gate (unpublished)

- Independently verified: **{utc(r['verified_utc'])}**. The previous controller was closed, its sealed history was preserved, and the interrupted batch was completed by reusing **{count(r['b4_reused']):,}** settled entries and recovering **{count(r['b4_recovered']):,}** missing ones.
- Exactly two new production batches attempted **{attempts:,}** entries; **{pending_main:,}** were still pending in those batches at the observation limit. Successive batch seals took **{seal}**, including handoff/preflight where applicable. These observations do not establish a full-catalog ETA.
- The staging catalog contained **{r['queryable']:,}** retrievable structures, including **{r['confirmed']:,}** confirmed in staging. Overall, **{r['settled']:,} / {r['frozen_rolling_entries']:,}** frozen rolling entries were settled; **{pending:,}** attempted entries remained pending. Production paused at the gate; no dataset release was created.

'''


def after_ten_section(root, name):
    r, _ = receipt(root, name)
    retry=r['retry']; paired=r['paired']; timing=r['timing']; control=r['control']
    require(r['scope']=='ISOLATED_EXISTING_GAPS' and retry['input']==160 and
            count(retry['recovered'])+count(retry['remaining'])==retry['input'] and
            control['main_unchanged'] is True and count(control['main_batches'])==10 and
            control['restart_verified'] is True and control['same_structural_evidence'] is True and
            count(control['releases'])==0 and paired['whole']['n']==paired['ranges']['n']==24,
            'Isolated after-ten evidence is incomplete or inconsistent')
    registry=r.get('registry_speedup'); replay=r.get('rerun'); detail=''
    if registry:
        require(all(registry[k] is True for k in ('equivalent_review_sha256','equal_registry_counts',
                                                   'quick_check_and_foreign_keys_passed')),
                'Registry speed control did not retain the same checks and decisions')
        detail+=f"- With the same {count(registry['candidates'])}-system staging input, registration took **{registry['before_full_s']:.1f} → {registry['after_full_s']:.1f} s**. The database integrity and foreign-key checks still ran, and the review result hash and registry counts matched.\n"
    if replay:
        require(replay['unchanged'] is True and replay['remaining']==retry['remaining'] and replay['formal_unchanged'] is True,
                'Same-input isolate replay does not match the accepted state')
        detail+=f"- Same-input replay preserved **{count(replay['evidence_files'])}** checked evidence files, including the catalog, receipts, and source proofs.\n"
    return f'''## M3 · Engineering verification after ten main batches (isolated)

- Evidence snapshot **{utc(r['verified_utc'])}**: **{retry['recovered']:,}** of **{retry['input']:,}** existing technical gaps recovered; **{retry['remaining']:,}** remained at the snapshot. The main catalog pointer was unchanged and no new main batch started.
- Verified that retries continue during a main-stage wait. In an isolated process interruption, recovery waited for the inherited writer lease and reused the committed receipt and source proof. Intentional exit did not restart.
- Under the same 30-second transfer budget, whole GET verified **{count(paired['whole']['verified'])} of 24** and Range verified **{count(paired['ranges']['verified'])} of 24**, with **{count(paired['whole']['requests'])}** and **{count(paired['ranges']['requests'])}** requests respectively. The small-file Range threshold was retained.
- On the same existing heavy entry, structure build took **{timing['build_before_s']:.1f} → {timing['build_after_s']:.1f} s**; the separate independent review control took **{timing['review_before_s']:.1f} → {timing['review_after_s']:.1f} s**, with equivalent candidate decisions and structure evidence. These are isolated timings, not whole-pipeline throughput.
{detail}
'''



def three_main_section(root, name, runtime):
    r, _ = receipt(root, name)
    progress, main, catalog = r['progress'], r['mainline'], r['catalog']
    batches = r['batch']
    require(sorted(batches) == ['b0011', 'b0012', 'b0013'] and
            r['status'] == 'PASS_BOUNDED_EXECUTION' and progress['status'] == 'PAUSED_OBSERVATION_LIMIT' and
            progress['partitions_completed'] == 13 and r['partition_14_preflight_or_dispatch'] is False and
            all(r[k] is True for k in ('sqlite_integrity_ok', 'sqlite_foreign_keys_ok', 'controller_exit_clean')) and
            sum(count(b['first_pending']) for b in batches.values()) == count(main['new_gaps']) and
            sum(count(b['pending_at_stop']) for b in batches.values()) == count(progress['attempted_pending_count']) and
            count(r['staging_release_count']) == 0,
            'Three-batch production boundary or per-batch evidence does not reconcile')
    attempted = sum(count(b['frozen']) for b in batches.values())
    during, after = count(main['merged_before_or_at_third_commit']), count(main['merged_after_third_commit'])
    settled, pending, unattempted = (count(progress[k]) for k in
                                     ('new_settled_entries', 'attempted_pending_count', 'unattempted_entries'))
    frozen = count(r['frozen_rolling_entries'])
    q = sum(count(catalog.get(k, 0)) for k in ('OBSERVED', 'PREPARATION_USE_RECORDED', 'REGISTERED', 'REVIEW'))
    commit = r['execution_commit']
    require(isinstance(commit, str) and re.fullmatch(r'[0-9a-f]{40}', commit) and
            settled + pending + unattempted == frozen and
            sum(count(b['settled_at_stop']) for b in batches.values()) + pending == attempted and
            during + count(main['backlog_at_third_commit']) == main['new_gaps'] and
            after + pending == main['backlog_at_third_commit'],
            'Three-batch production totals or source commit do not reconcile')
    return f'''## M3 · Three consecutive production batches (unpublished)

- Verified **{utc(r['verified_utc'])}** against execution commit `{commit}`. {code_link(r.get('verified_public_runtime_sha256'), runtime)}
- Batches 11–13 attempted **{attempted:,}** entries. **{main['new_gaps']:,}** technical gaps appeared; **{during:,}** were recovered and merged by the last main seal and **{after:,}** more at shutdown, leaving **{pending:,}**. Batch 14 was neither preflighted nor dispatched. Three batches do not establish sustained recovery capacity or a full-catalog ETA.
- **{settled:,} / {frozen:,}** rolling entries were settled and **{unattempted:,}** had not started. The staging catalog contained **{q:,}** retrievable systems, including **{catalog.get('REGISTERED', 0):,}** confirmed in staging. Database integrity, foreign keys and file retrieval were checked. No dataset release was created.

'''


def archive_admission_section(root, name):
    r, _ = receipt(root, name)
    retry, main = r['existing_gaps'], r['mixed_load']
    commit = retry['code_commit']
    require(re.fullmatch(r'[0-9a-f]{40}', commit) and commit == main['code_commit'] and
            retry['status'] == main['status'] == 'PASS_BOUNDED_EXECUTION' and
            retry['final']['partitions'] == 13 and main['final']['partitions'] == 16 and
            retry['retry_input'] - retry['merged_total'] == retry['final']['pending'] == main['retry_input'] and
            main['retry_input'] + main['new_gaps'] - main['merged_total'] == main['final']['pending'] and
            all(x['staging_releases'] == 0 and x['no_next_preflight'] for x in (retry, main)),
            'Archive admission production evidence does not reconcile')
    after = count(main['merged_total']) - count(main['merged_during_main'])
    final = main['final']
    head = sum(count(b['head']['local_queue_timeout']) for b in main['main_batches'].values())
    sent = sum(count(b['head']['sent']) for b in main['main_batches'].values())
    get = sum(count(b['get']['partial_body_timeout']) for b in main['main_batches'].values())
    require(after >= 0 and count(final['settled']) + count(final['pending']) + count(final['unattempted']) ==
            count(main['source_reconcile']), 'Archive admission final totals do not reconcile')
    go = r['gate']
    require(go in ('HOLD_BACKLOG', 'HOLD_OTHER', 'PASS_BOUNDED_SCALE'), 'Unknown archive admission decision')
    phrase = {'HOLD_BACKLOG': 'Expansion was held because retries did not keep up.',
              'HOLD_OTHER': 'Expansion was held pending further engineering evidence.',
              'PASS_BOUNDED_SCALE': 'The measured window met the bounded scale gate.'}[go]
    return f'''## M3 · Archive admission and retry capacity (unpublished)

- Verified **{utc(main['verified_utc'])}** against execution commit `{commit}`. From **{retry['retry_input']:,}** existing gaps, **{retry['merged_total']:,}** were recovered and merged before the next main batch.
- Batches 14–16 attempted **{main['main_input']:,}** entries. **{sent:,}** HEAD requests reached HTTP; **{head:,}** timed out waiting locally. Main GET had **{get:,}** partial-body timeouts. The shared archive slot limit was unchanged.
- **{main['new_gaps']:,}** new technical gaps appeared. **{main['merged_during_main']:,}** were merged during production and **{after:,}** more at shutdown, leaving **{final['pending']:,}** pending overall. {phrase}
- **{final['settled']:,} / {main['source_reconcile']:,}** rolling entries were settled. The staging catalog contained **{count(main['catalog_count']):,}** retrievable systems; no dataset release was created.

'''


def balanced_scale_section(root, name):
    r, _ = receipt(root, name)
    audit, gate, launch = (r[k] for k in ('audit', 'gate', 'launch'))
    total = count(audit['source_reconcile'])
    final = audit['final']
    pending, exhausted = count(final['pending']), count(audit['terminal_retry']['exhausted'])
    retrieved = count(audit['catalog_count'])
    registered = count(audit['catalog_dispositions']['REGISTERED'])
    commit = audit['code_commit']
    require(re.fullmatch(r'[0-9a-f]{40}', commit) and audit['status'] == 'PASS_BOUNDED_EXECUTION' and
            audit['staging_releases'] == 0 and audit['no_next_preflight'] is True and
            count(final['partitions']) == 19 and registered <= retrieved and
            count(final['settled']) + pending + count(final['unattempted']) == total and pending == exhausted and
            gate['allowed'] is True and gate['same_input_replay'] is True and gate['target'] == 100 and
            gate['current_actionable'] == gate['observed_main_head_local_timeouts'] == 0 and
            any(k != 'closing' and b['state'] == 'DRAINED' for k, b in audit['balance_boundaries'].items()) and
            launch['observed_supervisor'] in ('RUNNING', 'RECOVERY_BACKOFF', 'NORMAL_EXIT') and
            launch['absolute_stop'] == 100 and launch['execution_commit'] == commit,
            'Missing reconciled balance pilot or verified bounded launch')
    return f'''## M3 · Bounded rolling-production launch (unpublished)

- Batches 17–19 passed the gate at **{utc(gate['checked_utc'])}** using `{commit}`. Automatic pause and resumption occurred under production load. File retrieval, same-input replay, and the closing backlog check passed.
- **{count(audit['main_input']):,}** new entries were attempted; **{count(audit['merged_total']):,}** retry entries were recovered. At the gate, **{count(final['settled']):,} / {total:,}** rolling entries were settled, **{exhausted:,}** technical entries had exhausted retries, and no actionable retries remained.
- The staging catalog then contained **{retrieved:,}** retrievable systems, including **{registered:,}** confirmed in staging. No dataset release was created.
- The subsequent run was independently observed after launch at **{utc(launch['observed_utc'])}** and is capped at absolute batch **100**. This is launch evidence, not a live status or completion claim.

'''


def pipeline_speed_section(root, name):
    data,_=receipt(root,name)
    a,b=data['baseline_s'],data['pipeline_s']; n=count(data['entries']); cases=count(data['reviewed_systems'])
    sample=count(data['route_input']); src=count(data['pro5000_verified']); alt=count(data['alternate_verified'])
    require(0<b<a and 0<cases and 0<n and 0<src<alt<=sample and data['same_scientific_results'] is True
            and data['same_input_replay'] is True and data['new_structure_downloads'] == 0 and data['staging_only'] is True,
            'Missing bounded pipeline and source-route comparison')
    return f'''## M3 · Pipeline and source acquisition comparison

- At **{utc(data['verified_utc'])}**, two isolated runs from the same catalog and **{n:,}** fixed entries compared serial and overlapped scheduling. Time decreased from **{a:.1f} s** to **{b:.1f} s** with **{cases:,}** identical reviewed system identities, QC outcomes and CIF hashes. This is a cached-input test, not a production throughput forecast.
- On a separate **{sample}**-file sample enriched for historical slow downloads, the alternate route verified **{alt}** files and the server route verified **{src}** on the first attempt with the same 30-second budget. The alternate-source cache verified input identities and reused all transferred files on replay. No dataset release was made.

'''


def through100_section(root, source):
    data, _ = receipt(root, source)
    total = count(data['rolling_entries']); settled = count(data['settled_before_supplement'])
    exhausted = count(data['exhausted_before_supplement']); unseen = count(data['unattempted'])
    structures = count(data['queryable_before_supplement']); confirmed = count(data['staged_confirmed'])
    added_entries = count(data['supplement_settled_entries']); added_systems = count(data['supplement_queryable_systems'])
    commit = data['continuation_execution_commit']
    require(settled + exhausted + unseen == total and data['sealed_batches'] == 100 and 0 < added_entries <= exhausted
            and 0 < confirmed <= structures and added_systems > 0 and data['supplement_whole_assembly_verified'] is True
            and data['supplement_scientific_disposition'] == 'REVIEW' and data['supplement_new_downloads'] == 0
            and data['published_releases'] == 0 and re.fullmatch(r'[0-9a-f]{40}', commit)
            and (data['continuation_first_active_partition'], data['continuation_gate'], data['continuation_stop']) == (101, 105, 200)
            and 0 < count(data['continuation_approved_entries']) <= unseen, 'Invalid batch-100 closure or bounded continuation')
    return f'''## M3 · Batch 100 closure and subsequent bounded launch

- At the batch-100 stop, **{settled:,}/{total:,}** rolling entries were settled, **{exhausted:,}** had exhausted retries, and **{unseen:,}** were not yet attempted. The unpublished catalog had **{structures:,}** retrievable systems, **{confirmed:,}** confirmed in staging.
- A targeted recheck reused frozen files and resolved **{added_entries:,}** technical entry exception. **{added_systems:,}** additional systems are retrievable with structural evidence; their scientific disposition is still REVIEW. No new coordinates were downloaded for this recheck.
- Batch **101** was observed in progress at **{utc(data['verified_utc'])}**, with an internal gate at **105** and an absolute stop at **200** for **{count(data['continuation_approved_entries']):,}** approved entries. Execution code: `{commit}`. Neither the gate nor completion is attested by this launch snapshot. No dataset release was created.

'''


def through200_section(root, source):
    receipt_data, _ = receipt(root, source)
    data = receipt_data['data']
    final, gate = data['stage_final'], data['gate']
    progress, retry = final['progress'], final['retry']
    commit = data['execution_commit']
    frozen = count(data['frozen_101_200'])
    rolling = count(data['rolling_entries'])
    settled = count(progress['new_settled_entries'])
    unattempted = count(progress['unattempted_entries'])
    exhausted = count(retry['exhausted'])
    window_exhausted = exhausted - count(gate['retry']['exhausted'])
    queryable, confirmed = count(final['queryable']), count(final['confirmed'])
    require(
        all(stage[k] is True for stage in (gate, final)
            for k in ('accepted', 'same_input_replay', 'provenance_and_foreign_keys_ok'))
        and (gate['window_start'], gate['sealed'], final['window_start'], final['sealed']) == (101, 105, 106, 200)
        and progress['partitions_completed'] == 200 and progress['active_partition'] is None
        and data['no_batch_201'] is True and data['writer_locks_free'] is True
        and data['watcher']['state'] == 'FINISHED' and data['supervisor']['state'] == 'NORMAL_EXIT'
        and all(count(retry[key]) == 0 for key in ('running', 'retryable_not_ready', 'verified_waiting_for_catalog'))
        and exhausted == count(retry['queued']) == count(progress['attempted_pending_count'])
        and rolling == settled + unattempted + exhausted
        and count(progress['m1_entries']) == rolling + sum(count(v) for v in progress['exclusions'].values())
        and frozen == sum(count(stage['plan_entries_this_window']) for stage in (gate, final))
        and 0 <= window_exhausted < frozen and 0 < confirmed <= queryable
        and count(final['published']) == 0 and re.fullmatch(r'[0-9a-f]{40}', commit),
        'Invalid batch-200 closure, replay, or accounting evidence',
    )
    gate_rate, final_rate = (stage['entries_per_hour'] for stage in (gate, final))
    require(0 < gate_rate < gate['observed_recent_primary_interval_baseline_entries_per_hour']
            and final_rate > 0 and gate['next_source_feed'] is None, 'Invalid batch-200 throughput evidence')
    return f'''## M3 · Batches 101–200 accepted and stopped

- Final acceptance: **{utc(final['verified_utc'])}**. Batch **200** sealed and production stopped as planned. No batch 201 dispatch or actionable retry backlog. File retrieval, provenance, foreign keys and same-input replay were verified.
- Batches 101–200: **{frozen - window_exhausted:,}/{frozen:,}** frozen PDB entries settled; **{window_exhausted:,}** exhausted technical retries. Rolling total: **{settled:,}/{rolling:,}** settled, **{exhausted:,}** exhausted, **{unattempted:,}** not yet attempted. The larger M1 inventory also includes excluded and already processed same-revision entries.
- The unpublished catalog has **{queryable:,}** retrievable systems, including **{confirmed:,}** confirmed in staging. PDB entries and systems use different denominators. Formal releases: **0**.
- Net throughput including retries and catalog merges: **{gate_rate:,.2f} entries/hour** in batches 101–105 with the backup feed; **{final_rate:,.2f} entries/hour** in batches 106–200 after switching to the server-only feed. Execution code: `{commit}`.

'''


def apo_trial_section(root, source, supplemental_source=None):
    trial, _ = receipt(root, source)
    natural = counts(trial['counts'], ('natural_targets', 'natural_targets_with_terminal_results',
                                     'natural_first_readback_passed', 'natural_delivered_pairs', 'natural_chain_copies',
                                     'natural_pairs_sampled', 'natural_pairs_author_confirmed'))
    cohort = trial['counts']
    program_pairs = count(cohort.get('natural_program_pairs', natural['natural_delivered_pairs']))
    hidden = count(cohort['hidden_actual'])
    reference = count(cohort['hidden_first_verified'])
    confirmed = natural['natural_first_readback_passed']
    author_confirmed = natural['natural_pairs_author_confirmed']
    sampled = natural['natural_pairs_sampled']
    require(0 < natural['natural_targets'] and confirmed <= natural['natural_targets_with_terminal_results'] <= natural['natural_targets'] and
            confirmed <= natural['natural_delivered_pairs'] <= natural['natural_chain_copies'] and
            natural['natural_delivered_pairs'] <= program_pairs and
            author_confirmed <= sampled <= program_pairs and
            reference <= hidden <= count(cohort['hidden_expected']) and trial['formal_pair_acceptances'] == 0 and
            trial['fixed_controls_all_pass'] is True and SHA.fullmatch(trial['final_output_seal_sha256']),
            'Apo trial aggregates do not reconcile')
    frozen = trial['autopilot_sha256']
    require(SHA.fullmatch(frozen), 'Invalid verified Apo entry point digest')
    actual = sha256((root / 'scripts/apo_c_autopilot.py').read_bytes()).hexdigest()
    code = 'Matches the synchronized Apo entry point.' if actual == frozen else 'Earlier Apo entry point used.'
    author_audit = f'Author-source audit confirmed **{author_confirmed}/{sampled}** sampled relations.'
    if 'natural_sampled_author_unresolved' in cohort:
        unresolved = count(cohort['natural_sampled_author_unresolved'])
        failed = count(cohort['natural_sampled_readback_failed'])
        require(author_confirmed + unresolved + failed == sampled, 'Apo author sample outcomes do not reconcile')
        if unresolved:
            author_audit += f' **{unresolved}** author checks remained unresolved.'
    if (review := trial.get('independent_author_review')) is not None:
        extra_confirmed = count(review['adjudicated_additional_confirmed'])
        excerpt_defects = count(review['misleading_excerpt_references'])
        missed = count(review['verified_missed_targets'])
        sampled_failures = count(review['failure_sample_count'])
        require(count(review['automated_confirmed']) + extra_confirmed == author_confirmed and
                excerpt_defects <= author_confirmed and missed <= sampled_failures <= natural['natural_targets'] - confirmed and
                SHA.fullmatch(review['evidence_sha256']) and
                missed == count(trial['verified_missed_delivery_lower_bound']),
                'Apo independent author adjudication does not reconcile')
        author_audit += (f' Review found **{excerpt_defects}** incorrect excerpts and confirmed their underlying pairs.'
                         f' A separate audit verified at least **{missed}** missed targets among **{sampled_failures}** non-deliveries checked.')
    recovery = f'{reference}/{hidden} hidden positives recovered.' if hidden else 'Zero independently verified hidden positives enrolled. Recall unavailable.'
    if supplemental_source:
        supplemental, _ = receipt(root, supplemental_source)
        held = count(supplemental['denominator'])
        recovered = count(supplemental['reference_delivered'])
        inspected = count(supplemental['reference_inspected'])
        selected = count(supplemental['reference_selected'])
        searched = count(supplemental['reference_searched'])
        planned = count(cohort['hidden_expected'])
        require(hidden == 0 and 0 < held <= planned and recovered <= inspected <= selected <= searched <= held and
                held == count(supplemental['terminal_targets']) and
                supplemental['autopilot_sha256'] == frozen and supplemental['scientific_rule'] == trial['rule'] and
                supplemental['parent_final_output_seal_sha256'] == trial['final_output_seal_sha256'] and
                SHA.fullmatch(supplemental['production_final_seal_sha256']) and
                supplemental['production_final_seal_sha256'] != trial['final_output_seal_sha256'],
                'Supplemental Apo trial aggregates do not reconcile')
        recovery = (f'The main run enrolled zero verified positives. A separately sealed blind run recovered '
                    f'**{recovered}/{held}** positives. The planned enrollment was {planned}.')
    hours = trial['run_elapsed_s'] / 3600
    require(hours > 0, 'Invalid Apo trial duration')
    return f'''## Apo · Bounded first-run research trial

- Independently checked on **{utc(trial['created_utc'])}**. {code}
- Natural cohort: **{confirmed:,}/{natural['natural_targets']:,}** targets obtained a first Apo passing structural readback. **{natural['natural_targets_with_terminal_results']:,}** targets had a terminal result. **{natural['natural_delivered_pairs']:,}** distinct target–Apo relations and **{natural['natural_chain_copies']:,}** assembly-chain copies passed readback.
- {author_audit} **{count(cohort['natural_readback_errors'])}** natural-cohort copy readbacks failed.
- Hidden positives: {recovery} The natural run took **{hours:.2f} hours**, yielding **{confirmed / hours:.1f}** targets with a first readback per elapsed hour.

'''


def apo_first_yield_section(root, source):
    trial, _ = receipt(root, source)
    c = trial['counts']
    values = {name: count(c[name]) for name in ('targets', 'first_before', 'first_after', 'gained', 'lost',
                                                 'pairs_before', 'pairs_after', 'pairs_gained', 'pairs_lost', 'copies_after')}
    require(values['first_after'] == values['first_before'] + values['gained'] - values['lost'] and
            values['pairs_after'] == values['pairs_before'] + values['pairs_gained'] - values['pairs_lost'] and
            values['first_after'] <= values['targets'] and values['first_after'] <= values['pairs_after'] <= values['copies_after'] and
            trial['fixed_parents_preserved'] and SHA.fullmatch(trial['new_seal']), 'Apo yield counts or output seal disagree')
    fresh = trial['fresh_studies']
    scored = fresh['confirmed_by_family']
    require(sum(row['denominator'] for row in scored) == count(fresh['denominator']) and
            sum(row['verified_reference_first'] for row in scored) == count(fresh['accepted']) and
            all(0 <= row['verified_reference_first'] <= row['denominator'] for row in scored), 'New blind panels disagree')
    plan = count(fresh['plan'])
    require(0 < fresh['denominator'] <= plan and
            count(c['targets_rerun']) + count(c['outcome_inherited']) == values['targets'],
            'Apo panels or replay coverage disagree')
    drill = trial['resume']
    require(drill['forced_exit'] < 0 and drill['first_before_interrupt'] > 0 and
            drill['resumed_targets'] >= drill['first_before_interrupt'] and
            drill['missing'] == drill['duplicate_results'] == 0 and drill['replayed_first_unchanged'] is True,
            'Apo worker restart was not verified')
    copies = values['copies_after']
    return f'''## Apo · First-pair recovery on fixed targets ({utc(trial['created_utc'])[:10]})

- The same **{values['targets']}** target sites yielded a first usable Apo for **{values['first_before']} → {values['first_after']}** sites. **{values['pairs_after']}** distinct target–Apo pairs and **{copies}** chain copies passed structural readback.
- Separately enrolled, previously unseen families yielded a first verified Apo for **{fresh['accepted']}/{fresh['denominator']}** known-positive targets. The planned reference denominator was **{fresh['plan']}**. Both panels use site-level counts. Overall recall remains unmeasured.
- A bounded search extension inspected **{sum(trial['actions_by_mode']['tail'].values())}** extra candidates in **{trial['selected_tail_targets']}** targets. **{trial['actions_by_mode']['tail'].get('SUPPORTED_RESEARCH_PAIR', 0)}** extra pairs passed. **{trial['shared_originals']}** fixed source files were reused across shards. A forced worker exit preserved completed results when the drill restarted the same command.

'''


def apo_publisher_entry_section(root, source):
    control, _ = receipt(root, source)
    rows = control['rows']
    require(control['unblinded_engineering_controls'] is True and rows and
            len({r['holo'] for r in rows}) == len(rows), 'Apo publisher control scope does not reconcile')
    for r in rows:
        delivered = set(r['delivered'])
        require(r['input_fields'] == ['id', 'question', 'split'] and
                SHA.fullmatch(r['result_sha256']) and SHA.fullmatch(r['config_sha256']) and
                delivered == {k for k, v in r['decisions'].items() if v == 'SUPPORTED_RESEARCH_PAIR'} and
                len(delivered) <= count(r['copies_read_back']) and
                all(v and all(p['basis'] == 'AUTHOR_SUPPLEMENT_ENUMERATES_UNBOUND_STRUCTURES' and p['page'] > 0
                              for p in v) for v in r['delivered'].values()), 'Apo publisher entry readback disagrees')
    pairs = sum(len(r['delivered']) for r in rows)
    requests = sum(count(r['publisher_cost'].get('requests', 0)) for r in rows)
    return (f'On {utc(control["created_utc"])[:10]}, a subsequent test supplied only Holo inputs for '
            f'**{len(rows)}** previously reviewed targets. The ordinary search and assessment workflow '
            f'delivered **{pairs}** target–Apo pairs with publisher figures and verified structures. '
            f'Publisher discovery used **{requests}** HTTP requests. These controls add no new blind cases.\n\n')


def apo_coordinate_site_section(root, source):
    data, _ = receipt(root, source)
    groups = counts(data['counts'], ('PASS', 'EXCLUDE', 'EXCLUDE_DOMAIN', 'REVIEW', 'SCOPE', 'TECHNICAL'))
    require(sum(groups.values()) == count(data['relations']) and groups['TECHNICAL'] == 0
            and groups['PASS'] == len(data['ranked_pairs']) == sum(len(x['ordered_apo']) for x in data['by_holo'])
            and groups['EXCLUDE_DOMAIN'] == count(data['verified_domain_count'])
            and data['rechecked_sites'] == data['accepted_copies'] >= groups['PASS']
            and data['sample_n'] == len(data['by_holo'])
            and data['holo_with_apo'] == sum(bool(x['ordered_apo']) for x in data['by_holo'])
            and data['all_qualified_delivered'] and data['all_deliveries_byte_identical_to_pre_domain']
            and SHA.fullmatch(data['sample_sha256']), 'Apo coordinate pilot receipts disagree')
    return (f"On {date.fromisoformat(data['decision_date_shanghai']).isoformat()} (Asia/Shanghai), "
            f"a mixed control and stratified pilot screened **{data['relations']}** experimental PDB "
            f"candidates for **{data['sample_n']}** Holo targets from a historical set of "
            f"{data['sampled_from_pdb']} distinct Holo PDB entries. Structural screening delivered "
            f"**{groups['PASS']}** target–Apo pairs across **{data['holo_with_apo']}** targets. "
            f"Every accepted copy was independently read back ({data['accepted_copies']} copies). "
            f"{groups['EXCLUDE_DOMAIN']} entries lacked the target domain, {groups['EXCLUDE']} had "
            f"modeled site occupancy, {groups['REVIEW']} remained unresolved, and {groups['SCOPE']} "
            f"were outside the single-model X-ray pilot scope. The mixed sample measures pilot yield.\n\n")


def apo_site_recovery_section(root, source):
    data, _ = receipt(root, source)
    regression = data['regression']
    cold = data['cold']
    first = cold['first_run']
    transfers = [row for rows in cold['per_file_requests'].values() for row in rows]
    successes = sum(row['exit_code'] == 0 and row['http_status'] == 200 for row in transfers)
    require({r['status'] for r in data['two_site']} == {'PASS', 'EXCLUDE'}
            and len({r['system_id'] for r in data['two_site']}) == 2
            and data['interrupt']['full_id_ranks_equal_after_reorder_and_restart']
            and data['interrupt']['exit_code'] == -9 and data['interrupt']['first_site_reused']
            and sum(regression['by_status'].values()) == regression['relations']
            and regression['by_status']['PASS'] == regression['pairs']
            and regression['all_assembly_hashes_equal'] and regression['rank_and_all_copies_equal']
            and first['cumulative_gets'] == len(transfers) and first['cumulative_body_bytes'] == sum(
                row['bytes_received'] for row in transfers)
            and successes == cold['archive_get_successes'] == first['distinct_pinned_files'] - first['snapshot_hits']
            and cold['resume_added_gets'] == 0 and not first['sources_still_missing']
            and cold['first_pairs_before_slow_completed'] and cold['original_hashes_match_reference'],
            'Site identity, recovery, or pinned retrieval evidence does not reconcile')
    return (f"On {utc(data['verified_utc'])[:10]}, two sites on one Holo retained different decisions "
            "after reversing their order and after a forced process stop. The ten-site replay matched "
            f"all **{regression['relations']}** prior decisions and **{regression['assembly_files']}** assembly hashes. "
            f"A separate fixed-input retrieval check read **{first['cumulative_body_bytes']:,}** response-body "
            f"bytes for **{successes}** missing originals. Repeating the check made zero additional archive GETs. "
            "These are engineering controls. First-pair recall on new targets requires an independent test.\n\n")


def apo_training_panel_section(root, source):
    report, _ = receipt(root, source)
    runs = report['runs']
    baseline, replay = runs['c'], runs['e']
    stats = replay['counts']
    n = count(stats['sites'])
    keys = ('pairs', 'copies', 'assets', 'ranks')
    groups = report['groups'].values()
    require(n and report['shared_keys_verified'] is True
            and sum(count(g['n']) for g in groups) == n
            and sum(count(g['any_apo']) for g in groups) == stats['any_apo']
            and sum(count(g['ref_pdb']) for g in groups) == stats['ref_pdb']
            and sum(count(g['ref_chain']) for g in groups) == stats['ref_chain']
            and 0 <= stats['ref_chain'] <= stats['ref_pdb'] <= min(stats['any_apo'], stats['searched']) <= n
            and all(runs[x]['counts'] == stats for x in ('c', 'd'))
            and all(SHA.fullmatch(replay['keys_sha256'][k]) and
                    all(runs[x]['keys_sha256'][k] == replay['keys_sha256'][k] for x in ('c', 'd')) for k in keys),
            'Training panel outcomes or replay identities disagree')
    cold = baseline['costs']
    return (f"On 2026-11-30 (Asia/Shanghai), a prespecified panel of **{n}** single-chain Holo sites from "
            f"CryptoBench and Apo2Mol training sets yielded a coordinate-verified site Apo for **{stats['any_apo']}/{n}** sites. "
            f"The reference PDB was retrieved for **{stats['searched']}/{n}**, delivered for **{stats['ref_pdb']}/{n}**, "
            f"and delivered on the named chain for **{stats['ref_chain']}/{n}**. All three runs agreed on "
            f"**{stats['pairs']}** accepted site–PDB pairs, **{stats['copies']}** chain copies, ranks and assembly hashes. "
            f"The first run used **{count(cold['coordinate_gets'])}** archive GETs "
            f"(**{count(cold['coordinate_body_bytes']):,}** response-body bytes). The deliberately enriched sample "
            "measures recovery on these sites.\n\n")


def render(root: Path, current_runtime: str):
    require(SHA.fullmatch(current_runtime), 'Invalid current public runtime fingerprint')
    src = json.loads((root / SOURCES).read_text(encoding='utf-8-sig'))
    m1, m3 = src['m1'], src['m3']
    rollup, rollup_hash = receipt(root, m1['rollup'])
    verified, _ = receipt(root, m1['verification'])
    require(verified['cross_window_status'] == 'INVENTORY_COMPLETE' and
            verified['merged_summary_sha256'] == rollup_hash,
            'M1 rollup is not the independently verified complete inventory')
    m1_counts = rollup['counts']
    entries = count(m1_counts['entries'])
    windows = count(rollup['window_count'])
    annotated = count(m1_counts['plinder_annotation_entries'])
    unannotated = count(m1_counts['plinder_no_annotation_entries'])
    candidates = count(m1_counts['plinder_candidate_systems'])
    require(entries == annotated + unannotated == rollup['denominator']['total_count'] == verified['entries'] and
            windows == verified['windows'] and candidates == verified['candidate_systems'] and
            unannotated == verified['plinder_no_annotation_entries'], 'M1 totals disagree')

    catalog, _ = receipt(root, m3['catalog_verification'])
    require(catalog['sqlite_integrity'] == catalog['protected_and_rerun_sha256'] == 'PASS' and
            count(catalog['missing_files']) == count(catalog['release_count']) == 0,
            'M3 catalog must be independently verified, retrievable and unpublished')
    review = dict.fromkeys(REGISTRATION, 0)
    registration_runs = m3['registration_runs']
    require(registration_runs, 'No accepted M3 registration receipts selected')
    seen = set()
    for run in registration_runs:
        first, _ = receipt(root, run['initial'])
        rerun, _ = receipt(root, run['rerun'])
        manifest, result = first['manifest_sha256'], first['results_sha256']
        require(SHA.fullmatch(manifest) and SHA.fullmatch(result) and manifest not in seen,
                'Invalid or duplicate M3 registration manifest')
        seen.add(manifest)
        run_counts = counts(first['dispositions'], REGISTRATION)
        require(first['status'] == rerun['status'] == 'M3_STAGING_UNPUBLISHED' and
                rerun['database_registration_reused'] is True and rerun['manifest_sha256'] == manifest and
                rerun['results_sha256'] == result and rerun['dispositions'] == first['dispositions'] and
                sum(run_counts.values()) == first['input_candidate_count'] == rerun['input_candidate_count'],
                'M3 registration and replay receipts disagree')
        for key in review:
            review[key] += run_counts[key]
    outcomes = counts(catalog['outcomes'], OBSERVATIONS)
    source_rows = count(catalog['source_rows'])
    retrievable = count(catalog['queryable_systems'])
    unknown_type = count(catalog['unknown_primary_class'])
    require(review == counts(catalog['previous_m3_decisions'], REGISTRATION) and
            all(review[k] == outcomes[k] for k in ('REGISTERED', 'REVIEW')) and
            sum(outcomes.values()) == source_rows == retrievable + outcomes['OUT_OF_SCOPE'] and
            unknown_type <= retrievable, 'M3 catalog and registration totals disagree')

    m1_at = utc(verified['verification_finished_utc'])
    m3_on = date.fromisoformat(m3['verified_on']).isoformat()
    m1_link = code_link(m1.get('verified_public_runtime_sha256'), current_runtime)
    m3_link = code_link(m3.get('verified_public_runtime_sha256'), current_runtime)
    pilot = pilot_section(root, src['m3_pilot_verification']) if src.get('m3_pilot_verification') else ''
    production = production_section(root, src['m3_continuous_verification']) if src.get('m3_continuous_verification') else ''
    next_window = src.get('m3_scale_gate_verification')
    if next_window:
        gate, _ = receipt(root, next_window)
        require(gate['accepted'] is True and 300 <= count(gate['frozen_entries']) <= 500,
                'Missing bounded production scale gate')
        production += production_section(root, next_window, 'Scale gate: second continuous production batch')
    recovery = recovery_section(root, src['m3_rolling_recovery']) if src.get('m3_rolling_recovery') else ''
    production_gate = rolling_gate_section(root, src['m3_rolling_production_gate']) if src.get('m3_rolling_production_gate') else ''
    after_ten = after_ten_section(root, src['m3_after_ten']) if src.get('m3_after_ten') else ''
    three_main = three_main_section(root, src['m3_three_main'], current_runtime) if src.get('m3_three_main') else ''
    admission = archive_admission_section(root, src['m3_archive_admission']) if src.get('m3_archive_admission') else ''
    balanced = balanced_scale_section(root, src['m3_balanced_scale']) if src.get('m3_balanced_scale') else ''
    speed = pipeline_speed_section(root, src['m3_pipeline_speed']) if src.get('m3_pipeline_speed') else ''
    through100 = through100_section(root, src['m3_through100']) if src.get('m3_through100') else ''
    through200 = through200_section(root, src['m3_through200']) if src.get('m3_through200') else ''
    apo = apo_trial_section(root, src['apo_trial'], src.get('apo_hidden_trial')) if src.get('apo_trial') else ''
    if src.get('apo_first_yield'):
        apo += apo_first_yield_section(root, src['apo_first_yield'])
    if src.get('apo_publisher_entry'):
        apo += apo_publisher_entry_section(root, src['apo_publisher_entry'])
    if src.get('apo_coordinate_site_pilot'):
        apo += apo_coordinate_site_section(root, src['apo_coordinate_site_pilot'])
    if src.get('apo_site_recovery'):
        apo += apo_site_recovery_section(root, src['apo_site_recovery'])
    if src.get('apo_training_panel'):
        apo += apo_training_panel_section(root, src['apo_training_panel'])
    pending = '\n'.join(f'- {PENDING[k]}' for k in src['open_review']) or '- None listed in this snapshot.'
    return f'''# APHCP public verification snapshot

Generated during GitHub synchronization from accepted local receipts. The dates below are **evidence dates**, not the time this page was generated. This snapshot describes inventory and unpublished staging; it is not a dataset release or a live service status.

Public runtime fingerprint (SHA-256): `{current_runtime}`

## M1 · Metadata inventory

- Independently verified: **{m1_at}**.
- **{entries:,} unique experimental protein PDB entries** across **{windows:,} date windows**.
- PLINDER ligand annotations: **{annotated:,}** entries with annotations; **{unannotated:,}** without. **{candidates:,}** indexed candidate systems, before structure QC.
- Verification and current public code: {m1_link}

## M3 · Staging registration and structure observation catalog

- Catalog independently verified: **{m3_on} (Asia/Shanghai)**.
- Registration review: **{sum(review.values()):,}** proposals; **{review['REGISTERED']:,}** confirmed in staging, **{review['REVIEW']:,}** held for review with files retained, **{review['OUT_OF_SCOPE']:,}** out of scope.
- Separate observation catalog: **{source_rows:,}** records, **{retrievable:,}** retrievable, including the **{review['REGISTERED']:,}** confirmed staging systems. The catalog has **{outcomes['OUT_OF_SCOPE']:,}** out-of-scope records without supplied assets. Its denominator differs from the registration review.
- **{unknown_type:,}** retrievable observations have an unknown primary chemical type. Unknown type does not by itself block eligible structures.
- Verification and current public code: {m3_link}

{pilot}{production}{recovery}{production_gate}{after_ten}{three_main}{admission}{balanced}{speed}{through100}{through200}{apo}## Open review

{pending}

See the [review guide](review.md) for scope, evidence definitions and review instructions.
'''
