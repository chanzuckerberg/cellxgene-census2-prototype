"""Tests for the typed layer: typed refs build the nodes of the untyped refs.

The `# type: ignore[...]` lines are tests of the types. mypy runs in strict mode, which
reports an ignore that is not used, so each line must give exactly that error.
"""

import ast
import subprocess
import sys
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from anndata import acc as anndata_acc
from anndata.acc import AdRef
from test_sdk import corpus

import census2_sdk
from census2_sdk import A, acc
from census2_sdk.acc import (
    BoolRef,
    CategoryRef,
    FloatRef,
    IntRef,
    MultiValueRef,
    StringRef,
)
from census2_sdk.selectors import Ref, Selector, SelectorLike
from census2_sdk.store_format import KINDS

__all__ = ["corpus"]  # the fixture of test_sdk

SRC = Path(census2_sdk.__file__).parent

o = acc.obs

# Each typed selector, and the same selector from untyped refs.
PAIRS: list[tuple[SelectorLike, SelectorLike]] = [
    (o.tissue == "lung", A.obs["tissue"] == "lung"),
    (o.tissue != "lung", A.obs["tissue"] != "lung"),
    (o.tissue.is_in(["lung", "liver"]), A.obs["tissue"].is_in(["lung", "liver"])),
    (o.tissue.str.starts_with("lu"), A.obs["tissue"].str.starts_with("lu")),
    (o.tissue.str.ends_with("ng"), A.obs["tissue"].str.ends_with("ng")),
    (o.tissue.str.contains("un"), A.obs["tissue"].str.contains("un")),
    (o.observation_joinid == "x", A.obs["observation_joinid"] == "x"),
    (o.disease.has_any(["flu"]), A.obs["disease"].has_any(["flu"])),
    (o.disease.has_all(["a", "b"]), A.obs["disease"].has_all(["a", "b"])),
    (o.nnz == 3, A.obs["nnz"] == 3),
    (o.nnz != 3, A.obs["nnz"] != 3),
    (o.nnz < 3, A.obs["nnz"] < 3),
    (o.nnz <= 3, A.obs["nnz"] <= 3),
    (o.nnz > 3, A.obs["nnz"] > 3),
    (o.nnz >= 3, A.obs["nnz"] >= 3),
    (o.nnz.is_in([1, 2]), A.obs["nnz"].is_in([1, 2])),
    (o.raw_sum.is_between(1, 2.5), A.obs["raw_sum"].is_between(1, 2.5)),
    (
        o.raw_sum.is_between(1, 2, closed="left"),
        A.obs["raw_sum"].is_between(1, 2, closed="left"),
    ),
    (o.donor_id.is_null(), A.obs["donor_id"].is_null()),
    (o.donor_id.is_not_null(), A.obs["donor_id"].is_not_null()),
    (
        o.is_primary_data & (o.sex == "male"),
        A.obs["is_primary_data"] & (A.obs["sex"] == "male"),
    ),
    (
        (o.sex == "male") & o.is_primary_data,
        (A.obs["sex"] == "male") & A.obs["is_primary_data"],
    ),
    (o.is_primary_data | (o.nnz > 1), A.obs["is_primary_data"] | (A.obs["nnz"] > 1)),
    ((o.nnz > 1) | o.is_primary_data, (A.obs["nnz"] > 1) | A.obs["is_primary_data"]),
    (~o.is_primary_data, ~A.obs["is_primary_data"]),
    (o.tissue == A.obs["sex"], A.obs["tissue"] == A.obs["sex"]),
]


@pytest.mark.parametrize(("typed", "untyped"), PAIRS, ids=[repr(u) for _, u in PAIRS])
def test_typed_and_untyped_refs_build_equal_nodes(
    typed: SelectorLike, untyped: SelectorLike
) -> None:
    assert type(typed) is type(untyped)
    assert typed == untyped
    assert repr(typed) == repr(untyped)


def test_each_column_has_a_ref_of_its_kind() -> None:
    classes = {
        "Category": CategoryRef,
        "MultiValue": MultiValueRef,
        "String": StringRef,
        "Bool": BoolRef,
        "Int64": IntRef,
        "Float64": FloatRef,
    }
    for name, kind in KINDS.items():
        ref = getattr(o, name)
        assert type(ref) is classes[kind], name
        assert isinstance(ref, AdRef) and not isinstance(ref, Ref), name
        assert repr(ref) == f"A.obs[{name!r}]"
    # The escape hatch gives an untyped ref, for a column outside the schema.
    assert type(o["leiden"]) is Ref and repr(o["leiden"]) == "A.obs['leiden']"


def test_a_typed_ref_equals_the_untyped_and_the_anndata_ref() -> None:
    plain = anndata_acc.A.obs["disease"]
    for typed in (o.tissue, o.disease, o.nnz, o.is_primary_data):
        untyped = A.obs[str(typed.idx)]
        assert bool(typed == untyped) and bool(untyped == typed)
        assert hash(typed) == hash(untyped)
        table: dict[AdRef[Any, Any], int] = {untyped: 1}
        assert table[typed] == 1
    assert bool(o.disease == plain) and hash(o.disease) == hash(plain)
    assert o.disease in [A.obs["tissue"], A.obs["disease"]]
    assert bool(o.disease != A.obs["tissue"])
    # A string that names a ref gives ref equality. Its type is a literal's, so
    # mypy reports it as the misuse of the next test.
    assert bool(o.disease == "obs.disease")  # type: ignore[deprecated]


def test_a_multi_valued_ref_refuses_a_literal() -> None:
    """mypy reports `==` and `!=` with a literal (`deprecated`), and they raise."""
    with pytest.raises(TypeError, match="multi-valued"):
        o.disease == "flu"  # type: ignore[deprecated]  # noqa: B015
    with pytest.raises(TypeError, match="multi-valued"):
        o.disease != "flu"  # type: ignore[deprecated]  # noqa: B015
    assert not hasattr(o.disease, "is_in")


def test_mypy_reports_a_predicate_that_the_kind_does_not_take() -> None:
    """Each misuse is a type error. At run time, it raises, or analyze refuses it."""
    with pytest.raises(TypeError):
        o.tissue < 5  # type: ignore[operator]  # noqa: B015
    with pytest.raises(AttributeError):
        o.disease.is_in(["flu"])  # type: ignore[attr-defined]
    with pytest.raises(AttributeError):
        o.tissue.has_any(["lung"])  # type: ignore[attr-defined]
    with pytest.raises(AttributeError):
        o.nnz.str.contains("1")  # type: ignore[attr-defined]
    with pytest.raises(AttributeError):
        o.leiden  # type: ignore[attr-defined]  # noqa: B018
    refused: list[Any] = [
        o.nnz >= "x",  # type: ignore[operator]
        o.tissue.is_in([1]),  # type: ignore[list-item]
    ]
    for selector in refused:
        with pytest.raises(TypeError, match="column, which takes"):
            census2_sdk._plan(selector)


def test_mypy_reports_a_comparison_with_a_literal_of_another_type() -> None:
    """mypy then takes `==` of the literal, so the comparison is a bool, not a node.

    A bool is not a selector, so the call that takes it is the type error.
    """
    for misuse in (o.tissue == 5, o.is_primary_data == True):
        with pytest.raises(TypeError, match="column, which takes"):
            census2_sdk._plan(misuse)  # type: ignore[arg-type]


def test_a_typed_selector_selects_the_cells_of_the_untyped_one(
    corpus: dict[str, Path],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    typed: Selector = o.tissue.is_in(["lung", "kidney"]) & o.disease.has_any(["flu"])
    untyped = A.obs["tissue"].is_in(["lung", "kidney"]) & A.obs["disease"].has_any(
        ["flu"]
    )
    want = census.get_obs("homo_sapiens", untyped)
    assert len(want)
    pd.testing.assert_frame_equal(census.get_obs("homo_sapiens", typed), want)
    assert census.count_cells("homo_sapiens", typed) == len(want)


# --- the seams of the typed layer ------------------------------------------------------


def test_the_sdk_does_not_load_the_typed_layer() -> None:
    """`import census2_sdk` loads the core and not `census2_sdk.acc`."""
    code = (
        "import sys, census2_sdk; "
        "assert 'census2_sdk.selectors' in sys.modules; "
        "assert 'census2_sdk.acc' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_no_other_module_imports_the_typed_layer() -> None:
    for path in sorted(SRC.glob("*.py")):
        if path.name == "acc.py":
            continue
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.ImportFrom):
                module = node.module or ""
                names = {f"{module}.{a.name}" for a in node.names} | {module}
            elif isinstance(node, ast.Import):
                names = {a.name for a in node.names}
            else:
                continue
            assert "census2_sdk.acc" not in names, path.name
