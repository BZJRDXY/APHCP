"""Choose complete, structurally identifiable copies for independent neighborhood readback."""

import math

REVIEW_REASONS = {"NONWATER_CONTACT_IN_MAPPED_SITE", "ALTERNATE_CONFORMATIONS_REQUIRE_REVIEW"}
ROUTE = "MEASURE_COMPLETE_COPY_NEIGHBORHOOD"


def nearby_copy_can_be_measured(observation, *, allow_three_anchor=False):
    decision = observation["decision"]
    reasons = set(decision.get("reasons", ()))
    if (observation["status"] != "ACTUAL_CONTACTS_MEASURED" or decision["status"] != "REVIEW"
            or decision.get("identity_basis") in (None, "UNRESOLVED")
            or "NONWATER_CONTACT_IN_MAPPED_SITE" not in reasons or not reasons <= REVIEW_REASONS
            or decision.get("incomplete_site_altloc_positions")):
        return False
    rows = observation["mapped_site"]
    if not rows or len({row["candidate_label_seq"] for row in rows}) != len(rows):
        return False
    neighbors = decision["unresolved_nonwater_contacts"]
    rmsd = decision["local_ca_rmsd_A"]
    count = decision["local_alignment_ca_count"]
    minimum = (3 if allow_three_anchor and len(rows) == count == 3
               and decision["identity_basis"] == "SAME_DEPOSITED_CONSTRUCT_AND_SITE" else 4)
    return (bool(neighbors) and all(row["kind"] == "polymer" for row in neighbors)
            and count >= minimum
            and 4 * decision["local_alignment_ca_count"] >= 3 * len(rows)
            and ((rmsd is None and minimum == 3)
                 or (rmsd is not None and math.isfinite(rmsd) and rmsd <= 1.5)))


def readback_clearance(assessment, extra):
    """Match all initially unresolved residues to independent assembly readback."""
    def key(row):
        return (row["instance"], row["chain"], str(row["residue"]), row["component"])

    near = {key(row): row["distance_to_placed_ligand_A"] for row in extra["nonwater_near_pocket"]}
    sought = [(row["instance"], row["author_chain"], str(row["author_seq"]), row["component"])
              for row in assessment["unresolved_nonwater_contacts"]]
    distances = [near.get(item) for item in sought]
    fit = extra["local_ca_rmsd_independent_A"]
    cleared = (bool(distances) and all(x is not None and x > 4 for x in distances)
               and fit is not None and math.isfinite(fit) and fit <= 1.5)
    return {"status": "OBSERVED_PERIPHERAL_POLYMER" if cleared else "UNRESOLVED_POLYMER_CONTACT",
            "model_scope": "first deposited model", "contacts": [
                {"instance": item[0], "author_chain": item[1], "author_seq": item[2], "component": item[3],
                 "distance_to_placed_ligand_A": dist} for item, dist in zip(sought, distances, strict=True)]}
