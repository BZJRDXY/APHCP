"""The registration trial keeps necessary sides and the untrimmed placement."""

import numpy as np

from apo_c_local_alignment import max_shift, trial_ensemble


def case():
    holo = np.array([[-1, -1, 0], [1, -1, 0], [-1, 1, 0], [1, 1, 0], [0, 0, 0]], dtype=float)
    candidate = holo.copy()
    candidate[-1, 0] = 2.7
    target = np.array([[0, 0, 1], [.4, .5, 1]])
    site = [
        dict(holo_instance="1.A", candidate_instance="1.B", holo_label_seq=n, candidate_label_seq=n + 10)
        for n in range(1, len(holo) + 1)
    ]
    return holo, candidate, target, site


def test_stable_trial_keeps_original_and_recomputes_independently():
    holo, candidate, target, site = case()
    placements, evidence = trial_ensemble(holo, candidate, target, site)
    independent, other = trial_ensemble(holo, candidate, target, site, independent=True)
    assert evidence["trial_status"] == other["trial_status"] == "STABLE_OBSERVED_SIDE_SUPPORT"
    assert len(placements) == len(independent) == 7
    assert max_shift(placements[0], target) > .1
    assert max_shift(placements[1], target) < 1e-8
    assert all(max_shift(a, b) < 1e-6 for a, b in zip(placements, independent, strict=True))


def test_outlier_cannot_remove_a_necessary_side():
    holo, candidate, target, site = case()
    site[-1].update(holo_instance="1.C", candidate_instance="1.D")
    placements, evidence = trial_ensemble(holo, candidate, target, site)
    assert placements == []
    assert evidence["trial_status"] == "INSUFFICIENT_OBSERVED_SIDE_SUPPORT"
    assert evidence["per_required_side"]["1.C"]["retained_count"] == 0


def test_high_target_displacement_keeps_site_unresolved():
    holo, candidate, target, site = case()
    candidate[-1, 1] = 4.
    placements, evidence = trial_ensemble(holo, candidate, target, site)
    assert placements == []
    assert evidence["trial_status"] == "UNTRIMMED_FIT_OR_OUTLIER_COUNT_UNRESOLVED"

