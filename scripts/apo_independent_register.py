"""Cross-check a deposited residue register independently before rerunning an Apo scorer."""
from collections import Counter
from threading import RLock

import gemmi

_scoring_lock = RLock()


def _independent_register(scorer_hooks, subject, record):
    determine = scorer_hooks.get("sources")
    if not callable(determine) or len(subject["holo_identity"].get("binding_instances", ())) != 1:
        return None
    _, _, holo, apo, h_units, a_units, h_entity, _, h_rows, a_entity, a_chain, a_rows, *_, required = determine(subject, record)
    hseq, aseq = holo[3].get(h_entity), apo[3].get(a_entity)
    shared_accessions = set(holo[4].get(h_entity, ())) & set(apo[4].get(a_entity, ()))
    if not hseq or hseq != aseq or not required or not shared_accessions:
        return None
    if a_chain != record["apo_observation"].get("author_chain"):
        return None
    def seen(unit, organism):
        return Counter(residue.label_seq for _, residue in unit[1]
                       if residue.entity_type == gemmi.EntityType.Polymer
                       and residue.entity_id == organism and residue.label_seq in required)

    h_instance = subject["holo_identity"]["binding_instances"][0][0]
    a_instance = record["apo_observation"]["instance"]
    if any(count != Counter(dict.fromkeys(required, 1)) for count in (
            seen(h_units[h_instance], h_entity), seen(a_units[a_instance], a_entity))):
        return None
    if not all(i in h_rows and i in a_rows and h_rows[i].name == a_rows[i].name
               and str(h_rows[i].seqid) == str(a_rows[i].seqid)
               and h_rows[i].label_seq == a_rows[i].label_seq == i
               and 1 <= i <= len(hseq) for i in required):
        return None
    rows = record.get("mapped_site", ())
    if len(rows) != len(required):
        return None
    if {q.get("holo_label_seq") for q in rows} != required or any(
            row.get("holo_label_seq") != row.get("candidate_label_seq")
            or row.get("author_chain") != a_chain
            or str(row.get("author_seq")) != str(a_rows[row["candidate_label_seq"]].seqid)
            or str(row.get("holo_author_seq")) != str(h_rows[row["holo_label_seq"]].seqid)
            for row in rows):
        return None
    return hseq, set(required), dict(source="matching_deposited_sequence_and_original_author_residues",
                                   site_positions=sorted(required), shared_accessions=sorted(shared_accessions))


def independently_score(scorer, subject, record, branches):
    """Recompute ordinary geometry with the verified exact-construct register."""
    with _scoring_lock:
        hooks = scorer.decide.__globals__
        evaluate = hooks.get("evaluate")
        state = evaluate.__globals__ if callable(evaluate) else {}
        native_align = state.get("align_primary")
        if not callable(native_align):
            return scorer.decide(subject, record, branches)
        try:
            verified = _independent_register(hooks, subject, record)
        except (ValueError, KeyError, IndexError, ArithmeticError, OSError):
            verified = None
        if not verified:
            return scorer.decide(subject, record, branches)
        native_sequence, independently_visible_site, audit = verified
        flagged = []

        def exact_register(hseq, aseq, h_native, a_native, h_tags, a_tags, site):
            base = native_align(hseq, aseq, h_native, a_native, h_tags, a_tags, site)
            flags = dict(base[1])
            prior = flags.get("site_native_sequence_map_disagreements")
            if (not prior or hseq != native_sequence or aseq != native_sequence
                    or set(site) != independently_visible_site or set(site) & (h_tags | a_tags)):
                return base
            mapping, n, identity = base[0]
            flags["prior_site_native_sequence_map_disagreements"] = list(prior)
            flags["site_native_sequence_map_disagreements"] = []
            flags["site_sequence_alignment_agrees_with_native_index"] = len(site)
            flagged.extend(prior)
            return ({i: i for i in range(1, len(native_sequence) + 1)}, n, identity), flags

        previous = hooks.get("align_primary")
        state["align_primary"] = exact_register
        if "align_primary" in hooks:
            hooks["align_primary"] = exact_register
        try:
            result = scorer.decide(subject, record, branches)
        finally:
            state["align_primary"] = native_align
            if previous is not None:
                hooks["align_primary"] = previous
        if flagged:
            audit["prior_disagreements"] = sorted(set(flagged))
            result = dict(result, independent_deposited_register=audit)
        return result
