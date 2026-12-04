
import json

import pytest

from apo_c_natural_roster import history_identifiers, history_pdbs, historical_reframe


FIRST = "holo:1AAA:one"
SECOND = "holo:2BBB:two"


@pytest.mark.parametrize("document", [
    {"sites": 2, "systems": {FIRST: {"review_state": "CREDIBLE"}, SECOND: None}},
    {FIRST: {}, SECOND: {}},
    {"samples": [{"id": FIRST}, {"case": {"system_id": SECOND, "pdb": "2BBB"}}]},
    {"by_site": [{"system_id": FIRST}, SECOND]},
    [FIRST, SECOND],
])
def test_history_uses_holo_ids_in_arrays_and_dictionary_keys(document):
    assert history_identifiers(document) == ({"1AAA", "2BBB"}, {FIRST, SECOND}, [])


def test_explicit_invalid_history_identifies_file_and_bad_row(tmp_path):
    path = tmp_path / "bad_index.json"
    path.write_text(json.dumps({"systems": {FIRST: {"pdb": "2BBB"}}}))
    with pytest.raises(ValueError, match="bad_index.json.*holo:1AAA:one.*conflicting"):
        history_pdbs([], [path])
    path.write_text(json.dumps({"systems": {"summary_only": 30}}))
    with pytest.raises(ValueError, match="bad_index.json.*dictionary keyed"):
        history_pdbs([], [path])


def test_reapply_history_uses_frozen_metadata_rows_and_keeps_denominator(tmp_path):
    orig = tmp_path / "orig"
    result = tmp_path / "result"
    orig.mkdir()
    result.mkdir()
    rows = [
        dict(system_id=FIRST,pdb="1AAA",revision="1.0",route="ordinary_metadata_eligible"),
        dict(system_id=SECOND,pdb="2BBB",revision="1.1",route="historical_holo_pdb"),
        dict(system_id="holo:3CCC:three",pdb="3CCC",revision="1.0",route="target_size_or_type"),
    ]
    (orig/"mother_table.jsonl").write_text("".join(json.dumps(row)+"\n" for row in rows))
    eligible, counts, states = historical_reframe(orig/"freeze.json",
        {"unique_systems":3,"observed_row_counts":{"REGISTERED":3}}, {"1AAA","2BBB"},result)
    assert not eligible
    assert counts == {"historical_holo_pdb":2,"target_size_or_type":1}
    assert states == {"REGISTERED":3}
    output = [json.loads(line) for line in (result/"mother_table.jsonl").read_text().splitlines()]
    assert output == [dict(rows[0],route="historical_holo_pdb"),*rows[1:]]

