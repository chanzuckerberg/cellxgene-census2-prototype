"""Plan and evaluate a filter, which is any boolean Narwhals expression.

The core of the SDK takes a filter as a plain `narwhals.Expr`, such as

    (nw.col("tissue") == "lung") & ~nw.col("sex").is_in(["male"])

and every capability of the core works for such an expression, written by hand. The
core has no query class and no expression helpers. The typed layer
(`census2_sdk.typed_columns`) is optional: it builds the same plain expressions, and
this module does not import it.

An obs filter selects cells, and a var filter selects genes. The functions of this
module serve both. The plan matters for an obs filter, because the cells are in
many stores. A var filter evaluates once, on the `var` of one store.

The SDK plans a filter before it evaluates it. `analyze` walks the expression and
gives an `Analysis`:

- `columns`: the columns that the filter reads. From each store, the SDK reads only
  these `obs` columns before it evaluates an obs filter, and a categorical column as
  its codes. A store whose value sets prove that every cell matches reads none of them.
- `null_safe`: true when each operation of the filter gives null for a null input.
  The catalog test (`census2_sdk.value_sets`) evaluates the filter with a null for
  each value that the catalog does not know, so it is sound only for such a filter.
- `text_columns`: the columns that a string operation (`str.*`) reads. Narwhals on
  pyarrow has no string kernels for dictionary arrays, so `evaluate` decodes these
  columns first. `==` and `is_in` work on the codes.

`evaluate` evaluates the filter with Narwhals on a pyarrow table: the cells of a
store, the combinations of the catalog test, the cell counts of the catalog, or the
genes of `var`.

**The fail-safe rule.** A gap in the walk costs speed and never correctness. When the
walk finds an operation that it does not know, `columns` is None, and the SDK reads
every `obs` column of each store. When it finds an operation that is not on the
null-safe list, such as `is_null` or `fill_null`, `null_safe` is false, and the SDK
keeps every store of the organism without the catalog test.

Narwhals has no public API to inspect an expression yet. Polars has one,
`Expr.meta.root_names()`. This module reads the private node chain `Expr._nodes`,
and it is the only module of the SDK that imports `narwhals._expression_parsing`.
annsel reads the same nodes for its `group_by`. A change of the private nodes gives
an unknown analysis, which the fail-safe rule covers.
"""

from dataclasses import dataclass
from typing import Any

import narwhals as nw
import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
from narwhals._expression_parsing import ExprKind

__all__ = ["NULL_SAFE", "UNKNOWN", "Analysis", "analyze", "evaluate"]

# The elementwise operations that give null for a null input. `&` and `|` follow
# Kleene logic: `True | null` is true and `False & null` is false, and both still
# give null where the other side does not decide. `alias` changes only the name.
NULL_SAFE = frozenset(
    {"__eq__", "__ne__", "__lt__", "__le__", "__gt__", "__ge__"}
    | {"__and__", "__or__", "__invert__", "is_in", "is_between", "cast", "alias"}
    | {"str.contains", "str.starts_with", "str.ends_with"}
    | {f"__{op}__" for op in ("add", "sub", "mul", "truediv", "floordiv", "mod")}
    | {f"__r{op}__" for op in ("add", "sub", "mul", "truediv", "floordiv", "mod")}
    | {"__pow__", "__rpow__", "__neg__"}
)
# The name of the evaluated filter in the table.
KEEP = "__census2_keep"


@dataclass(frozen=True)
class Analysis:
    """The plan of a filter. `columns` is None when the walk cannot name them."""

    columns: frozenset[str] | None
    null_safe: bool
    text_columns: frozenset[str]


UNKNOWN = Analysis(None, False, frozenset())


def analyze(expr: nw.Expr) -> Analysis:
    """The columns, the null safety, and the text columns of `expr`.

    `expr` must be a `narwhals.Expr`; any other value raises `TypeError`.
    """
    if not isinstance(expr, nw.Expr):
        raise TypeError(
            f"a filter is a narwhals.Expr, such as nw.col('tissue') == 'lung', "
            f"not {type(expr).__name__}"
        )
    columns: set[str] = set()
    text: set[str] = set()
    null_safe = True
    pending = [expr]
    while pending:
        nodes = getattr(pending.pop(), "_nodes", None)
        if not isinstance(nodes, tuple) or not nodes:
            return UNKNOWN
        head = nodes[0]
        names = list(head.kwargs["names"]) if head.kind is ExprKind.COL else []
        for node in nodes:
            if node.kind is ExprKind.COL:
                columns.update(node.kwargs["names"])
            elif node.kind is ExprKind.ELEMENTWISE:
                null_safe = null_safe and node.name in NULL_SAFE
                if node.name.startswith("str."):
                    text.update(names)
            elif node.kind is not ExprKind.LITERAL:
                return UNKNOWN  # `nw.all()`, a selector, an aggregation, `over`, ...
            if any(_holds_expr(v) for v in node.kwargs.values()):
                return UNKNOWN
            for operand in node.exprs:
                if isinstance(operand, nw.Expr):
                    pending.append(operand)
                elif isinstance(operand, str) and not node.str_as_lit:
                    # Narwhals reads such a string as a column name, as in
                    # `is_between("a", "b")`.
                    columns.add(operand)
    return Analysis(frozenset(columns), null_safe, frozenset(text))


def _holds_expr(value: object) -> bool:
    if isinstance(value, list | tuple):
        return any(_holds_expr(v) for v in value)
    return isinstance(value, nw.Expr)


def evaluate(
    table: Any, expr: nw.Expr, analysis: Analysis
) -> tuple[np.ndarray, np.ndarray]:
    """`expr` for each row of the pyarrow `table`: its value, and True where it is valid.

    Both are NumPy boolean arrays. A null gives False in the values and in the
    validity. The function decodes the dictionary columns of `analysis.text_columns`
    first, or every dictionary column when `analysis.columns` is None. A result that
    is not boolean raises `TypeError`.
    """
    decode = table.column_names if analysis.columns is None else analysis.text_columns
    for name in decode:
        if name in table.column_names:
            column = table[name]
            if pa.types.is_dictionary(column.type):
                index = table.column_names.index(name)
                table = table.set_column(
                    index, name, column.cast(column.type.value_type)
                )
    frame = nw.from_native(table, eager_only=True)
    result = frame.with_columns(expr.alias(KEEP))[KEEP].to_native()
    if result.type != pa.bool_():
        raise TypeError(f"the filter gives {result.type}, not bool")
    values = np.asarray(result.fill_null(False), dtype=bool)
    valid = np.asarray(result.is_valid(), dtype=bool)
    return values, valid
