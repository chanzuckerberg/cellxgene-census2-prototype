"""The catalog test: a selector evaluated on the value sets of each catalog row."""

from typing import Any

import narwhals as nw
import pytest

import census2_sdk
from census2_sdk import value_sets
from census2_sdk.selectors import A, SelectorLike

ROWS: list[dict[str, Any]] = [
    # dataset_id, value sets, and the catalog's is_primary_data summary
    {"dataset_id": "a", "tissue": ["liver", "lung"], "sex": ["female"], "n_obs": 9},
    {"dataset_id": "b", "tissue": ["lung"], "sex": ["female", "male"], "n_obs": 9},
    {"dataset_id": "c", "tissue": ["kidney"], "sex": ["male"], "n_obs": 9},
]
for _row in ROWS:
    _row["is_primary_data"] = "all_true" if _row["dataset_id"] != "c" else "mixed"

EVERY: tuple[list[str], list[str]] = (["a", "b", "c"], [])


def verdicts(
    selector: SelectorLike, rows: list[dict[str, Any]] = ROWS
) -> tuple[list[str], list[str]]:
    """The kept rows and the whole rows of `rows` for `selector`."""
    plan = census2_sdk._plan(selector)
    assert plan is not None
    keep, whole = value_sets.test(rows, plan.catalog_expr, plan.analysis)
    names = [str(r["dataset_id"]) for r in rows]
    return (
        [n for n, k in zip(names, keep, strict=True) if k],
        [n for n, w in zip(names, whole, strict=True) if w],
    )


def test_the_value_sets_prune_or_and_not() -> None:
    tissue, sex = A.obs["tissue"], A.obs["sex"]
    lung = tissue == "lung"
    assert verdicts(lung) == (["a", "b"], ["b"])
    assert verdicts(~lung) == (["a", "c"], ["c"])
    assert verdicts(lung | (sex == "male")) == (["a", "b", "c"], ["b", "c"])
    assert verdicts(lung & ~sex.is_in(["female"])) == (["b"], [])
    assert verdicts(A.obs["dataset_id"] != "b") == (["a", "c"], ["a", "c"])
    assert verdicts(~A.obs["is_primary_data"]) == (["c"], [])
    assert verdicts(tissue.str.starts_with("l")) == (["a", "b"], ["a", "b"])


def test_a_column_without_a_value_set_is_unknown() -> None:
    """`nnz` has no value set: a null of its type, so a term on it gives null."""
    big = A.obs["nnz"] >= 500
    kidney = A.obs["tissue"] == "kidney"
    assert verdicts(big) == EVERY
    assert verdicts(big & kidney) == (["c"], [])
    # null | true is true, but a row with an unknown column is never whole.
    assert verdicts(big | kidney) == EVERY


def test_is_null_is_unknown_and_the_rest_still_prunes() -> None:
    """The value sets hold no null, so `is_null` gives null in the catalog test."""
    sex = A.obs["sex"]
    assert verdicts(sex.is_null()) == EVERY
    assert verdicts(sex.is_not_null()) == EVERY
    assert verdicts((A.obs["tissue"] == "blood") & sex.is_null()) == ([], [])
    assert verdicts((A.obs["tissue"] == "kidney") & sex.is_not_null()) == (["c"], [])


def test_a_multi_valued_column_holds_the_joined_values() -> None:
    rows: list[dict[str, Any]] = [
        {"dataset_id": "a", "disease": ["normal"], "n_obs": 3},
        {"dataset_id": "b", "disease": ["flu ||  normal", "normal"], "n_obs": 3},
    ]
    disease = A.obs["disease"]
    assert verdicts(disease.has_any(["flu"]), rows) == (["b"], [])
    assert verdicts(disease.has_all(["flu", "normal"]), rows) == (["b"], [])
    assert verdicts(disease.has_any(["normal"]), rows) == (["a", "b"], ["a", "b"])


def test_every_row_stays_when_the_evaluation_raises() -> None:
    plan = census2_sdk._plan(A.obs["tissue"] == "lung")
    assert plan is not None
    # The cast of "lung" to an integer raises in pyarrow.
    raising = nw.col("tissue").cast(nw.Int64) > 0
    keep, whole = value_sets.test(ROWS, raising, plan.analysis)
    assert keep.all() and not whole.any()


def test_the_cap_makes_the_largest_sets_unknown(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Above the cap, a row's largest set becomes unknown: kept, and not whole."""
    both = (A.obs["sex"] == "female") & A.obs["tissue"].is_in(["liver", "lung"])
    assert verdicts(both) == (["a", "b"], ["a"])
    monkeypatch.setattr(value_sets, "MAX_COMBINATIONS", 1)
    # Row a has two tissues and row b two sexes, so each loses that set. Row c
    # still fits, and its known sex excludes it.
    assert verdicts(both) == (["a", "b"], [])
    assert verdicts(A.obs["tissue"] == "kidney") == (["a", "c"], ["c"])


def test_an_empty_value_set() -> None:
    row: dict[str, Any] = {"dataset_id": "d", "tissue": [], "n_obs": 4}
    assert value_sets.value_set(row, "tissue") is None  # the cells hold nulls
    assert value_sets.value_set({**row, "n_obs": 0}, "tissue") == []
    assert value_sets.value_set(row, "dataset_id") == ["d"]
    assert value_sets.value_set(row, "nnz") is None
