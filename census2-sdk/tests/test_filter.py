"""Tests for the untyped core: a filter is any boolean Narwhals expression.

These tests build each filter by hand from `nw.col`, and they use no part of the
typed layer. Each capability of the core works for such a filter.
"""

import random
from pathlib import Path
from typing import Any, cast

import narwhals as nw
import numpy as np
import pandas as pd
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import pytest
import zarr
from anndata.io import read_elem
from test_sdk import (
    REFERENCE_IDS,
    STORES,
    X,
    corpus,
    log_reads,
    make_store,
    member,
    one_store_catalog,
    read_arrays,
)

import census2_sdk
from census2_sdk import filter_expr, obs_read, value_sets
from census2_sdk.filter_expr import UNKNOWN, Analysis, analyze

__all__ = ["corpus"]  # the fixture of test_sdk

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


# --- filters over the test stores ----------------------------------------------------


def store_obs(corpus: dict[str, Path]) -> dict[str, pd.DataFrame]:
    """The whole `obs` of each test store, as anndata reads it."""
    frames = {}
    for dataset_id in STORES:
        group = zarr.open_group(corpus["prefix"] / f"v-{dataset_id}.zarr", mode="r")
        frames[dataset_id] = cast("pd.DataFrame", read_elem(cast("Any", group["obs"])))
    return frames


def scan(frames: dict[str, pd.DataFrame], expr: nw.Expr) -> set[str]:
    """The cell keys that `expr` selects in each whole `obs`, by Narwhals on pandas.

    This applies the same expression to the same cells with another backend, and
    without the catalog or the reads of the SDK. The test stores hold no null, so
    the null rules of pandas do not apply.
    """
    keys: set[str] = set()
    for dataset_id, obs in frames.items():
        kept = nw.from_native(obs, eager_only=True).filter(expr)
        keys |= {f"{dataset_id}_{j}" for j in kept["observation_joinid"].to_list()}
    return keys


def selected(census: census2_sdk.Census, expr: nw.Expr | None) -> set[str]:
    result = census.get_anndata("homo_sapiens", expr)
    return set() if result is None else set(result.obs_names)


def candidates(census: census2_sdk.Census, expr: nw.Expr) -> pd.DataFrame:
    """The catalog rows that the catalog test keeps for `expr`, with `whole`."""
    return census._candidates("homo_sapiens", expr, analyze(expr))


# Eight terms. The last two are on `observation_joinid`, which has no value set,
# so the catalog does not know them.
TERMS = [
    nw.col("tissue") == "lung",
    nw.col("tissue").is_in(["liver", "kidney"]),
    nw.col("tissue").str.starts_with("li"),
    member("disease", "flu"),
    nw.col("is_primary_data"),
    nw.col("dataset_id") == "ds-b",
    nw.col("observation_joinid").is_in(["ds-a-1", "ds-b-2", "ds-c-3"]),
    nw.col("observation_joinid") != "ds-b-4",
]


def random_filter(rng: random.Random, terms: list[nw.Expr]) -> nw.Expr:
    """One to four terms, joined by `&` or `|`, each term perhaps negated."""
    expr = rng.choice(terms)
    for _ in range(rng.randint(0, 3)):
        other = rng.choice(terms)
        if rng.random() < 0.3:
            other = ~other
        expr = expr & other if rng.random() < 0.5 else expr | other
    return ~expr if rng.random() < 0.3 else expr


def test_random_filters_equal_a_scan_of_every_store(corpus: dict[str, Path]) -> None:
    """Through the catalog and the reads, each filter selects the cells of the scan.

    A wrong exclusion drops cells, and a wrong whole verdict adds cells, so either
    shows here.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    frames = store_obs(corpus)
    rng = random.Random(1)
    for _ in range(40):
        expr = random_filter(rng, TERMS)
        assert selected(census, expr) == scan(frames, expr), expr


def test_count_cells_equals_the_n_obs_of_get_anndata(corpus: dict[str, Path]) -> None:
    """The counted columns take any expression, and the count is exact."""
    census = census2_sdk.open_census([corpus["catalog"]])
    counted = TERMS[:6] + [nw.col("assay_ontology_term_id") == "EFO:0009922"]
    rng = random.Random(2)
    for _ in range(25):
        expr = random_filter(rng, counted)
        n = census.count_cells("homo_sapiens", expr)
        assert n == len(selected(census, expr)), expr


def test_the_value_sets_of_the_stores_prune_or_and_not(
    corpus: dict[str, Path],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])

    def ids(expr: nw.Expr) -> list[str]:
        return list(candidates(census, expr)["dataset_id"])

    kidney = nw.col("tissue") == "kidney"
    assert ids(kidney | member("disease", "flu")) == ["ds-b", "ds-c"]
    assert ids(~nw.col("tissue").is_in(["lung", "liver"])) == ["ds-c"]
    assert ids(member("disease", "normal") & member("disease", "flu")) == ["ds-b"]
    joinid = nw.col("observation_joinid") == "ds-a-1"  # unknown in the catalog
    assert ids(joinid & kidney) == ["ds-c"]
    rows = candidates(census, kidney | joinid)
    assert len(rows) == 3  # null | false is null, so each row stays
    # True for every combination of ds-c, but a column is unknown: not whole.
    assert not rows["whole"].any()


def test_whole_stores_read_no_filter_column(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A store where the catalog proves every cell selected reads no filter column."""
    census = census2_sdk.open_census([corpus["catalog"]])
    lung_or_liver = nw.col("tissue").is_in(["lung", "liver"])
    rows = candidates(census, lung_or_liver)
    assert dict(zip(rows["dataset_id"], rows["whole"], strict=True)) == {
        "ds-a": True,
        "ds-b": True,
    }
    keys = log_reads(monkeypatch)
    obs = census.get_obs("homo_sapiens", lung_or_liver, column_names=["dataset_id"])
    assert obs is not None and len(obs) == 30 + 25
    assert not [k for k in read_arrays(keys) if k.startswith("obs/tissue")]
    result = census.get_anndata("homo_sapiens", lung_or_liver)
    assert result is not None and result.uns["census2"]["stores_whole"] == 2
    # A store is never whole for a column without a value set. The catalog's
    # is_primary_data summary is a value set: every cell of the test stores is
    # primary.
    some = nw.col("observation_joinid") != "x"
    assert not candidates(census, lung_or_liver & some)["whole"].any()
    primary = lung_or_liver & nw.col("is_primary_data")
    assert candidates(census, primary)["whole"].all()
    assert candidates(census, ~nw.col("is_primary_data")).empty


def test_a_store_that_selects_no_cell_reads_nothing_more(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    read: list[str] = []
    original = obs_read.read_columns

    def spy(group: Any, names: Any, listed: Any) -> Any:
        read.extend(names)
        return original(group, names, listed)

    monkeypatch.setattr(obs_read, "read_columns", spy)
    keys = log_reads(monkeypatch)
    # The catalog keeps the two lung stores, and no cell holds the key "none".
    expr = (nw.col("tissue") == "lung") & (nw.col("observation_joinid") == "none")
    assert census.get_anndata("homo_sapiens", expr) is None
    assert sorted(read) == ["observation_joinid"] * 2 + ["tissue"] * 2
    assert not [k for k in read_arrays(keys) if not k.startswith("obs/")]


def test_categories_are_the_labels_in_use(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = census.get_anndata("homo_sapiens", nw.col("tissue") == "lung")
    assert result is not None
    assert list(result.obs["tissue"].cat.categories) == ["lung"]
    assert list(result.obs["dataset_id"].cat.categories) == ["ds-a", "ds-b"]


def test_text_columns_are_decoded_in_the_stores(corpus: dict[str, Path]) -> None:
    """A string operation reads a categorical column of a store as its strings."""
    census = census2_sdk.open_census([corpus["catalog"]])
    starts = nw.col("tissue").str.starts_with("li")
    rows = candidates(census, starts)
    assert list(rows["dataset_id"]) == ["ds-a"] and not rows["whole"].any()
    assert selected(census, starts) == scan(store_obs(corpus), starts)


def test_nulls_in_a_store_follow_three_valued_logic(tmp_path: Path) -> None:
    """A null tissue matches neither `== "lung"` nor its negation."""
    adata = make_store(
        "ds-n", 12, ["ENSG00000000000"], ["lung", "liver"], ["normal"], 3
    )
    tissue = adata.obs["tissue"].astype(object)
    tissue.iloc[:3] = None
    adata.obs["tissue"] = pd.Categorical(tissue)
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-n")])
    lung = nw.col("tissue") == "lung"
    # The joinid term keeps the store from being whole, so the store evaluates.
    some = nw.col("observation_joinid") != "x"
    cells = {f"ds-n_ds-n-{i}": t for i, t in enumerate(tissue)}
    for expr, want in [
        (lung, {"lung"}),
        (~lung, {"liver"}),
        (lung | ~lung, {"lung", "liver"}),
        (~(lung | ~lung), set()),
    ]:
        got = selected(census, expr & some)
        assert got == {k for k, t in cells.items() if t in want}, expr
    # is_null gives a definite answer for a null, so it selects the null cells.
    assert selected(census, nw.col("tissue").is_null()) == {
        k for k, t in cells.items() if t is None
    }


@pytest.mark.parametrize(
    ("expr", "every_column"),
    [
        ((nw.col("tissue") == "lung") & (nw.len() > 0), True),
        (~nw.col("tissue").is_null() & (nw.col("tissue") == "lung"), False),
        (
            nw.col("is_primary_data").fill_null(False) & (nw.col("tissue") == "lung"),
            False,
        ),
    ],
    ids=["unknown node kind", "is_null", "fill_null"],
)
def test_the_fail_safe_paths_give_the_same_cells(
    corpus: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    expr: nw.Expr,
    every_column: bool,
) -> None:
    """A filter that the plan cannot fully read skips the catalog test.

    An unknown node kind also reads every obs column. The cells stay the same.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    rows = candidates(census, expr)
    assert len(rows) == 3 and not rows["whole"].any()
    read: list[str] = []
    original = obs_read.read_columns

    def spy(group: Any, names: Any, listed: Any) -> Any:
        read.extend(names)
        return original(group, names, listed)

    monkeypatch.setattr(obs_read, "read_columns", spy)
    obs = census.get_obs("homo_sapiens", expr, column_names=["dataset_id"])
    assert obs is not None
    lung = census.get_obs(
        "homo_sapiens", nw.col("tissue") == "lung", column_names=["dataset_id"]
    )
    assert lung is not None
    pd.testing.assert_frame_equal(obs, lung)
    assert ("disease" in read) == every_column


def test_a_missing_filter_column_raises_in_each_call(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    donor = nw.col("donor_id") == "d1"
    for call in (census.get_anndata, census.get_obs):
        with pytest.raises(ValueError, match=r"obs has no column \['donor_id'\]"):
            call("homo_sapiens", donor)
    with pytest.raises(ValueError, match="the catalog counts no"):
        census.count_cells("homo_sapiens", donor)


# --- the var filter, and the obs columns of get_anndata -------------------------------


def test_the_var_filter_selects_the_genes(corpus: dict[str, Path]) -> None:
    """The genes equal a filter of the whole var, and X and the layer keep their columns."""
    census = census2_sdk.open_census([corpus["catalog"]])
    full = census.get_var("homo_sapiens")
    genes = nw.col("feature_id").is_in(REFERENCE_IDS[3:8]) | (
        nw.col("feature_name") == "GENE15"
    )
    want = full["feature_id"].isin(REFERENCE_IDS[3:8]) | (
        full["feature_name"] == "GENE15"
    )
    var = census.get_var("homo_sapiens", genes)
    pd.testing.assert_frame_equal(var, full[want])

    lung = nw.col("tissue") == "lung"
    every = census.get_anndata("homo_sapiens", lung, layers=["normalized"])
    result = census.get_anndata(
        "homo_sapiens", lung, var_filter=genes, layers=["normalized"]
    )
    assert every is not None and result is not None
    pd.testing.assert_frame_equal(cast("pd.DataFrame", result.var), var)
    columns = np.flatnonzero(want.to_numpy())
    assert np.array_equal(X(result).toarray(), X(every).toarray()[:, columns])
    normalized = cast("Any", every.layers["normalized"]).toarray()[:, columns]
    assert np.array_equal(
        cast("Any", result.layers["normalized"]).toarray(), normalized
    )
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.obs), cast("pd.DataFrame", every.obs)
    )


def test_the_var_filter_reads_the_index_as_its_own_column(
    corpus: dict[str, Path],
) -> None:
    """The index of var has no name, so a filter reads it as `_index`."""
    census = census2_sdk.open_census([corpus["catalog"]])
    var = census.get_var("homo_sapiens", nw.col("_index").str.ends_with("7"))
    assert list(var.index) == [g for g in REFERENCE_IDS if g.endswith("7")]


def test_a_missing_var_column_raises_before_a_store_read(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    symbol = nw.col("symbol") == "GENE3"
    with pytest.raises(ValueError, match=r"var has no column \['symbol'\]"):
        census.get_var("homo_sapiens", symbol)
    keys = log_reads(monkeypatch)
    with pytest.raises(ValueError, match=r"var has no column \['symbol'\]"):
        census.get_anndata("homo_sapiens", var_filter=symbol)
    assert not [k for k in read_arrays(keys) if not k.startswith("var/")]


def test_get_anndata_reads_only_the_named_columns(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The result holds the named columns, and the reads take no other column.

    The SDK also reads the filter columns, `dataset_id`, and the cell key. For the
    normalized layer, it reads `assay_ontology_term_id`, and the result leaves it
    out when the call does not name it.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    # The cell key has no value set, so no store is whole and each reads the filter.
    expr = nw.col("observation_joinid") != "ds-b-4"
    every = census.get_anndata("homo_sapiens", expr, layers=["normalized"])
    assert every is not None
    keys = log_reads(monkeypatch)
    result = census.get_anndata(
        "homo_sapiens", expr, column_names=["disease"], layers=["normalized"]
    )
    assert result is not None
    assert list(result.obs.columns) == ["disease"]
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.obs), cast("pd.DataFrame", every.obs)[["disease"]]
    )
    assert np.array_equal(
        cast("Any", result.layers["normalized"]).toarray(),
        cast("Any", every.layers["normalized"]).toarray(),
    )
    read = {k.split("/")[1] for k in read_arrays(keys) if k.startswith("obs/")}
    needed = {"disease", "observation_joinid", "dataset_id", "assay_ontology_term_id"}
    assert read == needed
