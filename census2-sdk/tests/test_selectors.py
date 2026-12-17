"""Tests for the selector core: the nodes, `analyze`, `compile`, and `evaluate`.

The tests build each selector from the untyped refs of `census2_sdk.selectors.A`.
`KINDS` stands in for the kinds that the SDK passes in from the store format.
"""

from typing import Any, cast

import narwhals as nw
import numpy as np
import pandas as pd
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import pytest
from anndata import acc as anndata_acc
from anndata.acc import AdRef

from census2_sdk.selectors import (
    INDEX,
    A,
    Analysis,
    Kind,
    Selector,
    SelectorLike,
    analyze,
    compile,
    evaluate,
    members_pattern,
)

KINDS: dict[str | None, Kind] = {
    "tissue": Kind.TEXT,
    "disease": Kind.MULTI_VALUE,
    "nnz": Kind.NUMBER,
    "flag": Kind.BOOL,
}
SEP = " || "

tissue, disease, nnz, flag = (A.obs[c] for c in ("tissue", "disease", "nnz", "flag"))


def table() -> Any:
    """Five cells: dictionary columns with a null, numbers, and booleans with a null."""
    return pa.table(
        {
            "tissue": pa.DictionaryArray.from_arrays(
                np.array([0, 1, -1, 2, 1], dtype=np.int8),
                pa.array(["kidney", "lung", "lung lobe"]),
                mask=np.array([False, False, True, False, False]),
            ),
            "disease": pa.array(
                ["normal", "normal ||  flu", "flu", "flu-like", None]
            ).dictionary_encode(),
            "nnz": pa.array([1, 5, 9, 3, 7]),
            "flag": pa.array([True, False, None, True, False]),
        }
    )


def kept(selector: SelectorLike, *, catalog: bool = False) -> list[int]:
    analysis = analyze(selector, "obs", KINDS)
    values, _ = evaluate(table(), compile(selector, sep=SEP, catalog=catalog), analysis)
    return [int(i) for i in np.flatnonzero(values)]


# --- every node kind ------------------------------------------------------------------

NODES: list[tuple[str, SelectorLike, set[str], list[int]]] = [
    # name, selector, text columns, kept cells
    ("eq", tissue == "lung", set(), [1, 4]),
    ("ne", tissue != "kidney", set(), [1, 3, 4]),  # the null cell 2 is in neither
    ("eq number", nnz == 9, set(), [2]),
    ("ne number", nnz != 5, set(), [0, 2, 3, 4]),
    ("lt", nnz < 5, set(), [0, 3]),
    ("le", nnz <= 5, set(), [0, 1, 3]),
    ("gt", nnz > 5, set(), [2, 4]),
    ("ge", nnz >= 7, set(), [2, 4]),
    ("reflected", 5 < nnz, set(), [2, 4]),
    ("is_in", tissue.is_in(["kidney", "lung"]), set(), [0, 1, 4]),
    ("is_in number", nnz.is_in([1, 9]), set(), [0, 2]),
    ("between", nnz.is_between(3, 7), set(), [1, 3, 4]),
    ("between none", nnz.is_between(3, 7, closed="none"), set(), [1]),
    ("between left", nnz.is_between(3, 7, closed="left"), set(), [1, 3]),
    ("between right", nnz.is_between(3, 7, closed="right"), set(), [1, 4]),
    ("starts_with", tissue.str.starts_with("lung"), {"tissue"}, [1, 3, 4]),
    ("ends_with", tissue.str.ends_with("lobe"), {"tissue"}, [3]),
    ("contains", tissue.str.contains("ng l"), {"tissue"}, [3]),
    ("contains literal", tissue.str.contains("."), {"tissue"}, []),
    ("has_any", disease.has_any(["flu"]), {"disease"}, [1, 2]),
    ("has_any two", disease.has_any(["normal", "flu-like"]), {"disease"}, [0, 1, 3]),
    ("has_all", disease.has_all(["normal", "flu"]), {"disease"}, [1]),
    ("is_null", tissue.is_null(), set(), [2]),
    ("is_not_null", tissue.is_not_null(), set(), [0, 1, 3, 4]),
    ("truth", flag, set(), [0, 3]),
    ("not truth", ~flag, set(), [1, 4]),  # the null cell 2 is in neither
    ("and", (tissue == "lung") & (nnz > 5), set(), [4]),
    # Kleene logic: null | true is true, and null & false is false.
    ("or", flag | (nnz > 8), set(), [0, 2, 3]),
    ("not", ~(flag & (nnz > 100)), set(), [0, 1, 2, 3, 4]),
    ("ref and node", flag & (tissue == "lung"), set(), []),
    ("node or ref", (tissue == "lung") | flag, set(), [0, 1, 3, 4]),
]


@pytest.mark.parametrize(
    ("selector", "text", "want"), [n[1:] for n in NODES], ids=[n[0] for n in NODES]
)
def test_every_node_kind_analyzes_compiles_and_evaluates(
    selector: SelectorLike, text: set[str], want: list[int]
) -> None:
    analysis = analyze(selector, "obs", KINDS)
    assert analysis.text_columns == text
    assert analysis.columns >= text
    assert kept(selector) == want


def test_the_analysis_names_every_column() -> None:
    selector = ((tissue == "lung") | disease.has_any(["flu"])) & ~flag & (nnz > 3)
    assert analyze(selector, "obs", KINDS) == Analysis(
        frozenset({"tissue", "disease", "flag", "nnz"}), frozenset({"disease"})
    )


def test_the_index_is_a_column_when_the_kinds_name_it() -> None:
    """The key `None` of the kinds gives the index, which the table holds as `INDEX`."""
    genes = A.var.index.str.ends_with("7") | (A.var["feature_name"] == "CD4")
    kinds: dict[str | None, Kind] = {None: Kind.TEXT, "feature_name": Kind.TEXT}
    analysis = analyze(genes, "var", kinds)
    assert analysis == Analysis(frozenset({INDEX, "feature_name"}), frozenset({INDEX}))
    frame = pa.table({INDEX: ["g7", "g8", "g9"], "feature_name": ["CD8", "CD4", "X"]})
    values, _ = evaluate(frame, compile(genes, sep=SEP), analysis)
    assert list(values) == [True, True, False]


def test_a_numpy_literal_becomes_a_plain_literal() -> None:
    assert (nnz > np.int64(3)) == (nnz > 3)
    assert type(cast("Any", nnz > np.int64(3)).value) is int
    assert nnz.is_between(cast("Any", np.int64(1)), np.float64(2.5)) == nnz.is_between(
        1, 2.5
    )


def test_the_catalog_compile_makes_is_null_unknown() -> None:
    """With `catalog`, `is_null` is a null, and Kleene logic decides on the rest."""
    lung_and_null = (tissue == "lung") & tissue.is_null()
    assert kept(lung_and_null) == []
    analysis = analyze(lung_and_null, "obs", KINDS)
    values, valid = evaluate(
        table(), compile(lung_and_null, sep=SEP, catalog=True), analysis
    )
    # Not lung: false. Lung, or a null tissue: unknown.
    assert list(values) == [False] * 5
    assert list(valid) == [True, False, False, True, False]
    for unknown in (tissue.is_null(), tissue.is_not_null()):
        values, valid = evaluate(
            table(), compile(unknown, sep=SEP, catalog=True), analysis
        )
        assert not values.any() and not valid.any()
    assert kept((nnz > 8) | tissue.is_null(), catalog=True) == [2]


# --- the checks of analyze ----------------------------------------------------------


@pytest.mark.parametrize(
    ("selector", "error", "match"),
    [
        ({"tissue": "lung"}, TypeError, "a selector is a predicate on refs"),
        ("tissue == 'lung'", TypeError, "not str"),
        (A.X[:, "g1"] > 1, TypeError, "columns of obs and var only"),
        (A.layers["counts"]["c1", :] > 1, TypeError, "columns of obs and var only"),
        (A.obsm["pca"][:, 0] > 1, TypeError, "columns of obs and var only"),
        (A.var["feature_name"] == "CD4", TypeError, "a column of var, not of obs"),
        (A.obs["donor_id"] == "d1", ValueError, "obs has no column 'donor_id'"),
        (A.obs.index == "cell1", ValueError, "obs has no index"),
        (tissue == A.obs["sex"], TypeError, "compared with the ref"),
        (nnz < A.obs["n_measured_vars"], TypeError, "compared with the ref"),
        (tissue == None, TypeError, r"use is_null\(\)"),
        (tissue.is_in(["lung", None]), TypeError, r"use is_null\(\)"),
        (tissue < "m", TypeError, "text column, which takes ==.*, not <"),
        (tissue.is_between("a", "m"), TypeError, "not is_between"),
        (tissue.has_any(["lung"]), TypeError, "not has_any"),
        (tissue, TypeError, "not its truth value"),
        (disease == "flu", TypeError, "multi-valued column, which takes has_any"),
        (disease.is_in(["flu"]), TypeError, "multi-valued column.*not is_in"),
        (disease.str.contains("flu"), TypeError, "not str.contains"),
        (nnz.str.starts_with("1"), TypeError, "number column.*not str.starts_with"),
        (nnz == "5", TypeError, "number column.*not the str '5'"),
        (nnz.is_in([1, "2"]), TypeError, "not the str '2'"),
        (nnz.is_between(1, "9"), TypeError, "not the str '9'"),
        (nnz == True, TypeError, "not the bool True"),
        (tissue == 3, TypeError, "text column.*not the int 3"),
        (flag == True, TypeError, "bool column.*not =="),
        (flag.is_in([True]), TypeError, "bool column.*not is_in"),
        ((tissue == "lung") & (nnz == "x"), TypeError, "not the str 'x'"),
        (~(nnz == "x"), TypeError, "not the str 'x'"),
    ],
)
def test_analyze_refuses_with_a_message(
    selector: object, error: type[Exception], match: str
) -> None:
    with pytest.raises(error, match=match):
        analyze(cast("Selector", selector), "obs", KINDS)


def test_a_node_takes_literals_of_json_types_only() -> None:
    with pytest.raises(TypeError, match="not the str 'lung'"):
        tissue.is_in("lung")
    with pytest.raises(ValueError, match="at least one value"):
        tissue.is_in([])
    with pytest.raises(TypeError, match="takes a str, int, float, or bool"):
        tissue.is_in(cast("Any", [["lung"]]))
    with pytest.raises(TypeError, match="takes str values"):
        disease.has_any(cast("Any", [1]))
    with pytest.raises(TypeError, match="takes a str, not 1"):
        tissue.str.starts_with(cast("Any", 1))
    with pytest.raises(TypeError, match="takes a str, int, float, or bool"):
        nnz.is_between(1, cast("Any", [2]))
    with pytest.raises(ValueError, match="closed is"):
        nnz.is_between(1, 2, closed=cast("Any", "all"))
    # A value that is not a literal gives NotImplemented, so Python compares by
    # identity for == and refuses an ordering.
    assert cast("Any", tissue == ["lung"]) is False
    with pytest.raises(TypeError, match="not supported"):
        nnz < cast("Any", [1])  # noqa: B015


# --- evaluate --------------------------------------------------------------------------


def test_evaluate_gives_values_and_validity() -> None:
    lung = tissue == "lung"
    values, valid = evaluate(
        table(), compile(lung, sep=SEP), analyze(lung, "obs", KINDS)
    )
    assert list(values) == [False, True, False, False, True]
    assert list(valid) == [True, True, False, True, True]


def test_evaluate_decodes_the_text_columns() -> None:
    """Narwhals on pyarrow has no string kernel for a dictionary column."""
    starts = tissue.str.starts_with("lung")
    raw = Analysis(frozenset({"tissue"}), frozenset())
    with pytest.raises(pa.ArrowNotImplementedError):
        evaluate(table(), compile(starts, sep=SEP), raw)
    assert kept(starts) == [1, 3, 4]


def test_evaluate_refuses_a_result_that_is_not_boolean() -> None:
    with pytest.raises(TypeError, match="gives int64, not bool"):
        evaluate(table(), nw.col("nnz"), Analysis(frozenset({"nnz"}), frozenset()))


def test_the_pattern_finds_a_member() -> None:
    cells = pd.Series(
        ["flu", "normal ||  flu", "normal", "flu-like", "a.b || flu", "axb"],
        dtype="category",
    )
    frame = nw.from_native(pd.DataFrame({"disease": cells}), eager_only=True)

    def rows(selector: SelectorLike) -> list[int]:
        expr = compile(selector, sep=SEP)
        return frame.with_row_index().filter(expr)["index"].to_list()

    assert rows(disease.has_any(["flu"])) == [0, 1, 4]
    assert rows(disease.has_all(["normal", "flu"])) == [1]
    assert rows(disease.has_any(["a.b"])) == [4]  # the dot is a literal dot
    pattern = r"(?:^|\|\|)\s*(?:a\|b)\s*(?:\|\||$)"
    assert members_pattern(["a|b"], " || ") == pattern


# --- the truth of == on refs ------------------------------------------------------------


def test_refs_work_as_dict_keys_and_in_sets() -> None:
    """A fresh ref of the same column finds the key: `__bool__` gives ref equality."""
    table = {A.obs["tissue"]: 1, A.var["feature_name"]: 2, A.obs.index: 3}
    assert table[A.obs["tissue"]] == 1
    assert table[A.var["feature_name"]] == 2
    assert table[A.obs.index] == 3
    assert A.obs["tissue"] in [A.obs["sex"], A.obs["tissue"]]
    assert A.obs["tissue"] not in [A.obs["sex"], A.var["tissue"]]
    assert len({A.obs["tissue"], A.obs["tissue"], A.obs["sex"]}) == 2
    assert A.obs["tissue"] in {A.obs["tissue"]}


def test_our_refs_equal_the_refs_of_anndata() -> None:
    """A ref ignores its `ref_class`: it equals the `anndata.acc.A` ref of its column."""
    plain = anndata_acc.A.obs["tissue"]
    assert type(plain) is not type(A.obs["tissue"])
    assert bool(A.obs["tissue"] == plain)
    assert bool(plain == A.obs["tissue"])  # the subclass reflects the comparison
    assert hash(A.obs["tissue"]) == hash(plain)
    assert {plain: 1}[A.obs["tissue"]] == 1
    ours: dict[AdRef[Any, Any], int] = {A.obs["tissue"]: 1}
    assert ours[plain] == 1
    assert not bool(A.obs["tissue"] != plain)
    assert bool(A.obs["tissue"] != anndata_acc.A.obs["sex"])


def test_a_string_that_names_a_ref_compares_as_that_ref() -> None:
    """As in anndata, `"obs.tissue"` names a ref, so the truth is ref equality."""
    assert bool(A.obs["tissue"] == "obs.tissue")
    assert not bool(A.obs["tissue"] == "obs.sex")
    assert bool(A.obs["tissue"] != "obs.sex")
    # In a selector, the node holds the string as a literal value.
    assert kept(tissue == "obs.tissue") == []
    assert kept(tissue != "obs.tissue") == [0, 1, 3, 4]


@pytest.mark.parametrize(
    "misuse",
    [
        lambda: (tissue == "lung") and (nnz > 3),
        lambda: (tissue == "lung") or (nnz > 3),
        lambda: not (tissue == "lung"),  # noqa: SIM201  # the misuse under test
        lambda: bool(nnz > 3),
        lambda: bool(tissue.is_in(["lung"])),
        lambda: 1 if disease.has_any(["flu"]) else 0,
        lambda: [c for c in [tissue == "lung"] if c],
    ],
    ids=["and", "or", "not", "bool", "is_in", "if", "filter"],
)
def test_the_truth_of_a_comparison_with_a_literal_raises(
    misuse: Any,  # a function without arguments
) -> None:
    with pytest.raises(TypeError, match="a selector has no truth value"):
        misuse()
