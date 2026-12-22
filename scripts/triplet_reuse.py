"""Validate cross-version reuse candidates without ever granting new eligibility."""
import hashlib
from triplet_sources import require
from triplet_science import identity


def reusable(record, parts, reference, original_inputs, expected_inputs):
    """Caller has opened both snapshots with their own trusted pins.
    The reference comes from the current candidate + chain audit, never from the old row.
    """
    require(original_inputs==expected_inputs and bool(expected_inputs),'Different source snapshot')
    identity(record)
    src=record['evidence']['source']
    fields=('sid','pid','qualified_no','record_no','cid','aid','mid','layer','role','chemistry',
            'receipt_sha','target_evidence_sha','system_sha','holo_identity','apo_assembly','apo_model',
            'holo_sha','apo_sha','apo_assembly_sha','holo_revision','apo_revision','mapped_site',
            'correspondence','apo_chains','observation','structural_use','restriction','annotation')
    require(all(src[k]==reference[k] for k in fields),'Source, assignment or usage changed')
    require(record['flags']==reference['flags'],'Changed flags')
    require(set(parts)==set(record['assets'])=={'apo','ligand','holo'},'Missing part')
    for k,p in parts.items():
        require(hashlib.sha256(p).hexdigest()==record['assets'][k],'Invalid component')
    return 'limited' if reference['flags']&255 else 'measured'


def label_status(record, label, config, source_pin, approved_code):
    if label is None:
        return 'absent'
    require(config['native_sha']==source_pin and config['scope']==record['scope'],'Annotation snapshot')
    require(label['key'][1:]==[record[k] for k in ('sid','pid','qualified_no')] and
            label['assets']==record['assets'] and label['record_no']==record['evidence']['source']['record_no']
            and label['flags']==record['flags'] and label['motion']==record['motion'] and
            label['scope']==record['scope'] and label['direction']=='Holo_to_Apo','Annotation identity')
    require(('context' in label)==(record['motion']=='measured' and config['context']),'Annotation reach')
    if not config['context'] or config['code']!=approved_code:
        return 'recompute'
    return 'same_version'
