"""Conservative local registration trials for a fixed, fully observed site."""

from collections import defaultdict

import gemmi
import numpy as np

from apo_c_pair import align_coordinates


AUDIT = "local_anchor_audit_v1"
TRIAL = "isolated_anchor_stable_projection_v5_local_shell"
LOCAL_LIMIT_A = 1.5
ANCHOR_LIMIT_A = 2.0


def well_spread(holo, candidate):
    return len(holo) >= 3 and all(
        np.linalg.matrix_rank(coords - coords.mean(axis=0)) >= 2
        for coords in (holo, candidate)
    )


def fit(holo, candidate, target, *, independent=False):
    if independent:
        estimate = gemmi.superpose_positions(
            [gemmi.Position(*p) for p in candidate], [gemmi.Position(*p) for p in holo]
        )
        fitted = np.array([tuple(estimate.transform.apply(gemmi.Position(*p))) for p in holo])
        projected = np.array([tuple(estimate.transform.apply(gemmi.Position(*p))) for p in target])
    else:
        rotation, translation, _ = align_coordinates(holo, candidate)
        fitted = holo @ rotation + translation
        projected = target @ rotation + translation
    residuals = np.linalg.norm(fitted - candidate, axis=1)
    return projected, residuals, float(np.sqrt(np.mean(residuals**2)))


def max_shift(first, second):
    return float(np.max(np.linalg.norm(first - second, axis=1)))


def trial_ensemble(holo, candidate, target, site_rows, *, independent=False, supporting_rows=()):
    """Test one anomalous anchor against the untrimmed fit and every necessary side."""
    primary, residuals, rmsd = fit(holo, candidate, target, independent=independent)
    outliers = np.flatnonzero(residuals > ANCHOR_LIMIT_A)
    per_side = defaultdict(list)
    for index, row in enumerate(site_rows):
        per_side[row["holo_instance"]].append(index)
    diagnostic = {
        "policy": TRIAL,
        "primary_rmsd_A": rmsd,
        "anchor_residuals": [
            {"holo_copy": row["holo_instance"], "holo_position": row["holo_label_seq"],
             "candidate_copy": row["candidate_instance"], "candidate_position": row["candidate_label_seq"],
             "residual_A": float(error)}
            for row, error in zip(site_rows, residuals, strict=True)
        ],
        "per_required_side": {side: {"anchor_count": len(indices)} for side, indices in per_side.items()},
    }
    if not np.isfinite(rmsd) or rmsd > LOCAL_LIMIT_A or len(outliers) != 1:
        return [], diagnostic | {"trial_status": "UNTRIMMED_FIT_OR_OUTLIER_COUNT_UNRESOLVED"}
    omit = int(outliers[0])
    direct_count = len(holo)
    selected = [i for i in range(direct_count) if i != omit]
    def anchor_key(row):
        return {k: row[k] for k in ("holo_instance", "candidate_instance", "holo_label_seq", "candidate_label_seq")}

    keys = [anchor_key(row) for row in site_rows]
    diagnostic["omitted_direct_anchor"] = keys[omit]
    support_keys = [anchor_key(row) for row in supporting_rows]
    diagnostic["mapped_local_support"] = support_keys
    if supporting_rows:
        holo = np.vstack((holo, [row["holo_xyz"] for row in supporting_rows]))
        candidate = np.vstack((candidate, [row["candidate_xyz"] for row in supporting_rows]))
        for offset, row in enumerate(supporting_rows, direct_count):
            per_side[row["holo_instance"]].append(offset)
            selected.append(offset)
    keys.extend(support_keys)
    if len(selected) < 4:
        return [], diagnostic | {"trial_status": "NO_REDUNDANT_DIRECT_SITE_SUPPORT"}
    alternative_fits = [primary]
    trial_details = []
    # Require the same placement to be supported by each necessary side, then
    # perturb every retained anchor. Keep the original placement in occupancy checks.
    subsets = [("retained_anchors", selected)]
    for side, indices in per_side.items():
        retained = [i for i in indices if i != omit]
        diagnostic["per_required_side"][side].update(
            retained_count=len(retained),
            retained_direct_anchors=[keys[i] for i in retained if i < direct_count],
            support_anchors=[keys[i] for i in retained if i >= direct_count],
        )
        subsets.append((side, retained))
    subsets.extend((f"leave_retained_anchor_{drop}", [i for i in selected if i != drop]) for drop in selected)
    for label, indices in subsets:
        if not well_spread(holo[indices], candidate[indices]):
            return [], diagnostic | {"trial_status": "INSUFFICIENT_OBSERVED_SIDE_SUPPORT", "failed_trial": label}
        placed, errors, trial_rmsd = fit(holo[indices], candidate[indices], target, independent=independent)
        displacement = max_shift(primary, placed)
        trial_details.append({"support": label, "anchors": len(indices),
                              "anchor_keys": [keys[i] for i in indices], "rmsd_A": trial_rmsd,
                              "max_retained_residual_A": float(max(errors)), "max_target_shift_A": displacement})
        # A leave-one-out perturbation measures placement sensitivity, as in
        # the original complete-site ensemble. The actual retained and
        # necessary-side fits must still pass the per-anchor check.
        anchor_gate = not label.startswith("leave_retained_anchor_") and max(errors) > ANCHOR_LIMIT_A
        if (not np.isfinite(displacement) or not np.isfinite(trial_rmsd)
                or trial_rmsd > LOCAL_LIMIT_A or anchor_gate or displacement > LOCAL_LIMIT_A):
            return [], diagnostic | {"trial_status": "ALTERNATE_PROJECTION_UNRESOLVED", "trials": trial_details}
        alternative_fits.append(placed)
    return alternative_fits, diagnostic | {"trial_status": "STABLE_OBSERVED_SIDE_SUPPORT", "trials": trial_details}

