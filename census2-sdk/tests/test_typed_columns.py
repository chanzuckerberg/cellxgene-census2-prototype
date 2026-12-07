"""Tests for the typed layer, and for the seam between it and the untyped core.

mypy checks this file under `--strict`, with the error code `deprecated` on (see
`pyproject.toml`). Each `assert_type` states the static type of a typed operator.
Each `# type: ignore[...]` proves that mypy reports a misuse: mypy reports an ignore
that it does not need.
"""

import ast
import subprocess
import sys
from pathlib import Path
from typing import Any, assert_type

import narwhals as nw
import pandas as pd
import pytest
from test_sdk import corpus, member

import census2_sdk
from census2_sdk import schema
from census2_sdk.typed_columns import (
    CategoryColumn,
    FloatColumn,
    IntColumn,
    MultiValueColumn,
    StringColumn,
    TypedObs,
    members_pattern,
    obs,
)

__all__ = ["corpus"]  # the fixture of test_sdk

SRC = Path(census2_sdk.__file__).parent


# --- static types ---------------------------------------------------------------------


def test_the_columns_have_the_types_of_the_schema() -> None:
    assert_type(obs.tissue, CategoryColumn)
    assert_type(obs.disease, MultiValueColumn)
    assert_type(obs.observation_joinid, StringColumn)
    assert_type(obs.is_primary_data, nw.Expr)
    assert_type(obs.nnz, IntColumn)
    assert_type(obs.raw_sum, FloatColumn)
    assert_type(obs["author_cell_type"], nw.Expr)
    for name, kind in schema.KINDS.items():
        column = getattr(obs, name)
        want = {
            "Category": CategoryColumn,
            "MultiValue": MultiValueColumn,
            "String": StringColumn,
            "Bool": nw.Expr,
            "Int64": IntColumn,
            "Float64": FloatColumn,
        }[kind]
        assert type(column) is want, name


def test_every_operator_gives_a_plain_expression() -> None:
    """Each typed operator returns exactly `nw.Expr`, which the core takes."""
    built = [
        assert_type(obs.tissue == "lung", nw.Expr),
        assert_type(obs.tissue != "lung", nw.Expr),
        assert_type(obs.tissue.isin(["lung"]), nw.Expr),
        assert_type(obs.tissue.str.starts_with("lu"), nw.Expr),
        assert_type(obs.observation_joinid == "x", nw.Expr),
        assert_type(obs.disease.has_any(["flu"]), nw.Expr),
        assert_type(obs.disease.has_all(["flu", "normal"]), nw.Expr),
        assert_type(obs.nnz == 3, nw.Expr),
        assert_type(obs.nnz != 3, nw.Expr),
        assert_type(obs.nnz < 3, nw.Expr),
        assert_type(obs.nnz <= 3, nw.Expr),
        assert_type(obs.nnz > 3, nw.Expr),
        assert_type(obs.nnz >= 3, nw.Expr),
        assert_type(obs.raw_sum.between(1.0, 2.5, inclusive="left"), nw.Expr),
        assert_type(obs.tissue.expr, nw.Expr),
        assert_type(obs.is_primary_data & (obs.tissue == "lung"), nw.Expr),
        assert_type(~obs.is_primary_data | (obs.nnz > 3), nw.Expr),
    ]
    assert all(type(expr) is nw.Expr for expr in built)


def test_a_misuse_is_a_type_error() -> None:
    """mypy reports each of these lines, and the ignores prove it."""
    with pytest.raises(TypeError, match="multi-valued"):
        obs.disease == "flu"  # type: ignore[deprecated]  # noqa: B015
    with pytest.raises(TypeError, match="multi-valued"):
        obs.disease != "flu"  # type: ignore[deprecated]  # noqa: B015
    with pytest.raises(TypeError, match="has_any"):
        obs.disease.isin(["flu"])  # type: ignore[deprecated]
    with pytest.raises(AttributeError):
        obs.tisue  # type: ignore[attr-defined]  # noqa: B018
    with pytest.raises(TypeError, match="not the str"):
        obs.tissue.isin("lung")
    with pytest.raises(ValueError, match="at least one"):
        obs.disease.has_any([])


def static_misuse() -> None:
    """Misuses that only mypy reports. The tests do not call this function."""
    obs.nnz >= "x"  # type: ignore[operator]  # noqa: B015
    # mypy does not report `obs.tissue == 3`: it accepts the reflected `int.__eq__`.
    obs.raw_sum.between(1, 2, inclusive="all")  # type: ignore[arg-type]


# --- the same cells as the hand-written expressions -----------------------------------


def test_the_pattern_finds_a_member() -> None:
    cells = pd.Series(
        ["flu", "normal ||  flu", "normal", "flu-like", "a.b || flu", "axb"],
        dtype="category",
    )
    frame = nw.from_native(pd.DataFrame({"disease": cells}), eager_only=True)

    def kept(expr: nw.Expr) -> list[int]:
        return frame.with_row_index().filter(expr)["index"].to_list()

    assert kept(obs.disease.has_any(["flu"])) == [0, 1, 4]
    assert kept(obs.disease.has_all(["normal", "flu"])) == [1]
    assert kept(obs.disease.has_any(["a.b"])) == [4]  # the dot is a literal dot
    assert members_pattern(["a|b"]) == r"(?:^|\|\|)\s*(?:a\|b)\s*(?:\|\||$)"


PAIRS: list[tuple[str, nw.Expr, nw.Expr]] = [
    ("eq", obs.tissue == "lung", nw.col("tissue") == "lung"),
    ("ne", obs.tissue != "lung", nw.col("tissue") != "lung"),
    (
        "isin",
        obs.tissue.isin(["lung", "kidney"]),
        nw.col("tissue").is_in(["lung", "kidney"]),
    ),
    (
        "str",
        obs.tissue.str.starts_with("li"),
        nw.col("tissue").cast(nw.String).str.starts_with("li"),
    ),
    ("has_any", obs.disease.has_any(["flu"]), member("disease", "flu")),
    (
        "has_all",
        obs.disease.has_all(["normal", "flu"]),
        member("disease", "normal") & member("disease", "flu"),
    ),
    (
        "bool",
        ~obs.is_primary_data | (obs.dataset_id == "ds-c"),
        ~nw.col("is_primary_data") | (nw.col("dataset_id") == "ds-c"),
    ),
    (
        "joinid",
        obs.observation_joinid.isin(["ds-a-1", "ds-b-2"]),
        nw.col("observation_joinid").is_in(["ds-a-1", "ds-b-2"]),
    ),
    ("hatch", obs["tissue"] == "kidney", nw.col("tissue") == "kidney"),
]


@pytest.mark.parametrize(
    ("typed", "hand"), [p[1:] for p in PAIRS], ids=[p[0] for p in PAIRS]
)
def test_a_typed_filter_selects_the_cells_of_its_hand_written_form(
    corpus: dict[str, Path], typed: nw.Expr, hand: nw.Expr
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    left = census.get_obs("homo_sapiens", typed)
    right = census.get_obs("homo_sapiens", hand)
    if right is None:
        assert left is None
        return
    assert left is not None
    pd.testing.assert_frame_equal(left, right)


# --- the seam -------------------------------------------------------------------------


def test_the_core_does_not_import_the_typed_layer() -> None:
    code = (
        "import sys, census2_sdk\n"
        "assert 'census2_sdk.typed_columns' not in sys.modules, 'imported'\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def imports(path: Path) -> set[str]:
    """The modules that the Python file at `path` imports, by their full names."""
    found: set[str] = set()
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            found.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            found.add(node.module)
            found.update(f"{node.module}.{alias.name}" for alias in node.names)
    return found


def test_only_filter_expr_reads_the_private_nodes_of_narwhals() -> None:
    private = "narwhals._expression_parsing"
    users = {
        path.name
        for path in SRC.glob("*.py")
        if any(m == private or m.startswith(f"{private}.") for m in imports(path))
    }
    assert users == {"filter_expr.py"}


def test_the_core_and_its_tests_use_no_typed_column() -> None:
    core = [p for p in SRC.glob("*.py") if p.name != "typed_columns.py"]
    tests = Path(__file__).parent
    for path in [*core, tests / "test_filter.py", tests / "test_sdk.py"]:
        found = {m for m in imports(path) if "typed_columns" in m}
        assert not found, (path.name, found)


def test_the_typed_obs_is_a_schema_obs() -> None:
    """`TypedObs` binds the type parameters of the schema, so a new column appears."""
    assert isinstance(obs, schema.Obs) and isinstance(obs, TypedObs)
    assert set(schema.KINDS) <= set(dir(obs))
    typed: Any = obs
    assert all(getattr(typed, name) is not None for name in schema.OBS_COLUMNS)
