"""Guard eligibility for local target placement before screening alternate sources."""
from math import isfinite
from triplet_sources import require


def target_limits(target):
    """Mirror placement's target-only gate. Keep geometry issues separate."""
    atoms = target["atoms"]
    xyz = target["xyz"]
    require(len(atoms) == len(xyz) and
            all(len(x) == 3 and all(isfinite(k) for k in x) for x in xyz),
            "Target coordinates")
    require(all(isfinite(a[-1]) for a in atoms), "Non-finite occupancy")
    reasons = []
    if len(atoms) < 3:
        reasons.append("few_target_atoms")
    if target["has_alt"]:
        reasons.append("alternative_target")
    if any(a[-1] < 0.5 for a in atoms):
        reasons.append("low_occupancy_target")
    return reasons


def screen_status(geometry, limits):
    """Never promote an untested geometry or overrule a formal measurement."""
    if geometry == "clear" and limits:
        return "no_local_check"
    return geometry
