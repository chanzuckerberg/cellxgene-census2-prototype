"""Tests for the untyped core: an obs filter is any boolean Narwhals expression.

These tests build each filter by hand from `nw.col`, and they use no part of the
typed layer. Each capability of the core works for such a filter.
"""

from typing import Any, cast

import narwhals as nw
import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import pytest

from census2_sdk import filter_expr, value_sets
from census2_sdk.filter_expr import UNKNOWN, Analysis, analyze

# --- the plan of a filter ----------------------------------------------------------


def test_analyze_finds_the_columns_of_nested_operands() -> None:
    expr = (
        ((nw.col("tissue") == "lung") | nw.col("sex").is_in(["female", "male"]))
        & ~nw.col("is_primary_data")
        & (nw.col("nnz") > nw.col("n_measured_vars") * 0.5)
    )
    assert analyze(expr) == Analysis(
        frozenset({"tissue", "sex", "is_primary_data", "nnz", "n_measured_vars"}),
        True,
        frozenset(),
    )
    assert analyze(nw.col("a", "b") > 1).columns == frozenset({"a", "b"})
    # A string bound of `is_between` is a column name, as Narwhals reads it.
    between = analyze(nw.col("nnz").is_between("lo", "hi"))
    assert between.columns == frozenset({"nnz", "lo", "hi"})
    assert analyze(nw.col("nnz").is_between(1, 5, closed="left")).null_safe


def test_analyze_names_the_text_columns() -> None:
    expr = nw.col("tissue").str.starts_with("lu") & (nw.col("sex") == "female")
    analysis = analyze(expr)
    assert analysis.columns == frozenset({"tissue", "sex"})
    assert analysis.text_columns == {"tissue"}
    assert analysis.null_safe
    decoded = nw.col("disease").cast(nw.String).str.contains("flu", literal=True)
    assert analyze(decoded).text_columns == {"disease"}


def test_a_filter_without_a_column_reads_none() -> None:
    assert analyze(nw.lit(True)) == Analysis(frozenset(), True, frozenset())


@pytest.mark.parametrize(
    "expr",
    [
        nw.all() == "lung",
        nw.nth(0) == "lung",
        nw.exclude("tissue") == "lung",
        nw.col("nnz") > nw.col("nnz").mean(),
        nw.col("nnz").sum().over("tissue") > 3,
    ],
    ids=["all", "nth", "exclude", "aggregation", "over"],
)
def test_an_unknown_node_kind_gives_an_unknown_plan(expr: nw.Expr) -> None:
    assert analyze(expr) == UNKNOWN


@pytest.mark.parametrize(
    "expr",
    [
        nw.col("tissue").is_null(),
        ~nw.col("tissue").is_null() & (nw.col("sex") == "female"),
        nw.col("is_primary_data").fill_null(True),
        nw.col("tissue").str.to_lowercase() == "lung",
        nw.when(nw.col("nnz") > 3).then(True).otherwise(False),
    ],
    ids=["is_null", "not is_null", "fill_null", "to_lowercase", "when"],
)
def test_an_operation_that_hides_a_null_is_not_null_safe(expr: nw.Expr) -> None:
    """These filters give a definite answer for a null input, so the catalog test skips."""
    analysis = analyze(expr)
    assert analysis.columns is not None
    assert not analysis.null_safe


def test_a_filter_that_is_not_an_expression_raises() -> None:
    for value in [{"tissue": "lung"}, "tissue == 'lung'", True, None]:
        with pytest.raises(TypeError, match="narwhals.Expr"):
            analyze(cast("Any", value))


# --- evaluation ----------------------------------------------------------------------


def table() -> Any:
    """Five cells: a dictionary column with a null, numbers, and booleans with a null."""
    tissue = pa.DictionaryArray.from_arrays(
        np.array([0, 1, -1, 2, 1], dtype=np.int8),
        pa.array(["kidney", "lung", "lung lobe"]),
        mask=np.array([False, False, True, False, False]),
    )
    return pa.table(
        {
            "tissue": tissue,
            "nnz": pa.array([1, 5, 9, 3, 7]),
            "flag": pa.array([True, False, None, True, False]),
        }
    )


def kept(expr: nw.Expr) -> list[int]:
    values, _ = filter_expr.evaluate(table(), expr, analyze(expr))
    return [int(i) for i in np.flatnonzero(values)]


def test_evaluate_gives_values_and_validity() -> None:
    expr = nw.col("tissue") == "lung"
    values, valid = filter_expr.evaluate(table(), expr, analyze(expr))
    assert list(values) == [False, True, False, False, True]
    assert list(valid) == [True, True, False, True, True]


def test_nulls_follow_three_valued_logic() -> None:
    """`~` of a null is null, so a negated term drops the null cells, unlike pandas."""
    assert kept(nw.col("tissue").is_in(["kidney", "lung"])) == [0, 1, 4]
    assert kept(~nw.col("tissue").is_in(["kidney"])) == [1, 3, 4]
    assert kept(nw.col("tissue") != "kidney") == [1, 3, 4]
    assert kept(nw.col("flag")) == [0, 3]
    assert kept(~nw.col("flag")) == [1, 4]  # the null cell 2 is in neither
    # Kleene logic: null | true is true, and null & false is false.
    assert kept(nw.col("flag") | (nw.col("nnz") > 8)) == [0, 2, 3]
    assert kept(~(nw.col("flag") & (nw.col("nnz") > 100))) == [0, 1, 2, 3, 4]


def test_text_columns_are_decoded() -> None:
    """A string operation on a dictionary column works after `evaluate` decodes it."""
    starts = nw.col("tissue").str.starts_with("lung")
    assert kept(starts) == [1, 3, 4]
    assert kept(nw.col("tissue").str.contains("lobe", literal=True)) == [3]
    # The same expression on the raw dictionary column has no kernel in pyarrow.
    raw = Analysis(frozenset({"tissue"}), True, frozenset())
    with pytest.raises(pa.ArrowNotImplementedError):
        filter_expr.evaluate(table(), starts, raw)
    # An unknown plan decodes every dictionary column.
    values, _ = filter_expr.evaluate(table(), starts, UNKNOWN)
    assert list(np.flatnonzero(values)) == [1, 3, 4]


def test_a_filter_without_a_column_gives_one_value_for_each_row() -> None:
    assert kept(nw.lit(True)) == [0, 1, 2, 3, 4]


def test_a_filter_that_is_not_boolean_raises() -> None:
    with pytest.raises(TypeError, match="gives int64, not bool"):
        kept(nw.col("nnz"))


# --- the catalog test on the value sets ---------------------------------------------

ROWS: list[dict[str, Any]] = [
    # dataset_id, value sets, and the catalog's is_primary_data summary
    {"dataset_id": "a", "tissue": ["liver", "lung"], "sex": ["female"], "n_obs": 9},
    {"dataset_id": "b", "tissue": ["lung"], "sex": ["female", "male"], "n_obs": 9},
    {"dataset_id": "c", "tissue": ["kidney"], "sex": ["male"], "n_obs": 9},
]
for _row in ROWS:
    _row["is_primary_data"] = "all_true" if _row["dataset_id"] != "c" else "mixed"


def verdicts(expr: nw.Expr) -> tuple[list[str], list[str]]:
    """The kept rows and the whole rows of `ROWS` for `expr`."""
    keep, whole = value_sets.test(ROWS, expr, analyze(expr))
    names = [str(r["dataset_id"]) for r in ROWS]
    return (
        [n for n, k in zip(names, keep, strict=True) if k],
        [n for n, w in zip(names, whole, strict=True) if w],
    )


def test_the_value_sets_prune_or_and_not() -> None:
    lung = nw.col("tissue") == "lung"
    assert verdicts(lung) == (["a", "b"], ["b"])
    assert verdicts(~lung) == (["a", "c"], ["c"])
    assert verdicts(lung | (nw.col("sex") == "male")) == (["a", "b", "c"], ["b", "c"])
    assert verdicts(lung & ~nw.col("sex").is_in(["female"])) == (["b"], [])
    assert verdicts(nw.col("dataset_id") != "b") == (["a", "c"], ["a", "c"])
    assert verdicts(~nw.col("is_primary_data")) == (["c"], [])
    assert verdicts(nw.col("tissue").str.starts_with("l")) == (["a", "b"], ["a", "b"])


def test_a_column_without_a_value_set_is_unknown() -> None:
    """`nnz` has no value set: a null of its type, so a term on it gives null."""
    big = nw.col("nnz") >= 500
    assert verdicts(big) == (["a", "b", "c"], [])
    assert verdicts(big & (nw.col("tissue") == "kidney")) == (["c"], [])
    # null | true is true, but a row with an unknown column is never whole.
    assert verdicts(big | (nw.col("tissue") == "kidney")) == (["a", "b", "c"], [])


def test_the_test_skips_a_filter_that_it_cannot_prove() -> None:
    every: tuple[list[str], list[str]] = (["a", "b", "c"], [])
    # Not null-safe: is_null gives a definite answer for an unknown value.
    assert verdicts(~nw.col("tissue").is_null() & (nw.col("tissue") == "x")) == every
    # Unknown columns.
    assert verdicts(nw.all() == "x") == every
    # The evaluation raises: is_in on a column of the null type.
    assert verdicts(nw.col("author_cell_type").is_in(["T cell"])) == every


def test_without_a_filter_every_row_is_whole() -> None:
    keep, whole = value_sets.test(ROWS, None, UNKNOWN)
    assert keep.all() and whole.all()


def test_the_cap_makes_the_largest_sets_unknown(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Above the cap, a row's largest set becomes unknown: kept, and not whole."""
    female = nw.col("sex") == "female"
    both = female & nw.col("tissue").is_in(["liver", "lung"])
    assert verdicts(both) == (["a", "b"], ["a"])
    monkeypatch.setattr(value_sets, "MAX_COMBINATIONS", 1)
    # Row a has two tissues and row b two sexes, so each loses that set. Row c
    # still fits, and its known sex excludes it.
    assert verdicts(both) == (["a", "b"], [])
    assert verdicts(nw.col("tissue") == "kidney") == (["a", "c"], ["c"])


def test_an_empty_value_set() -> None:
    row: dict[str, Any] = {"dataset_id": "d", "tissue": [], "n_obs": 4}
    assert value_sets.value_set(row, "tissue") is None  # the cells hold nulls
    assert value_sets.value_set({**row, "n_obs": 0}, "tissue") == []
    assert value_sets.value_set(row, "dataset_id") == ["d"]
    assert value_sets.value_set(row, "nnz") is None
