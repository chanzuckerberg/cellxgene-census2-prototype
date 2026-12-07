"""Test a filter against the catalog: evaluate it on the value sets of each row.

A catalog row records the value set of each indexed column of its store. Each cell
of the store holds one value of each set, so its values are one combination of the
sets. `test` makes a table of every combination of each row's value sets, for the
filter's columns, and evaluates the filter on all the tables at once, with
`filter_expr.evaluate`. It does not walk the expression for this test.

- A column without a value set in the row, such as `nnz`, `donor_id`,
  `observation_joinid`, or a column that the row does not record, is a null in each
  combination: a value that the catalog does not know. The null has the column's
  type in `schema.OBS_COLUMNS`, so that `nnz >= 500` evaluates. A column that the
  schema does not name gets the null type.
- The row is excluded when every combination gives false. A null, or a true,
  keeps the row.
- The row is whole when every combination gives true and no column is unknown.
  The SDK then reads no filter column of the store.

`dataset_id` holds the row's identity, and `is_primary_data` the catalog's summary
(`all_true`, `all_false`, or `mixed`). A multi-valued column holds the row's joined
values, as the store does.

The test is sound for a null-safe filter (`filter_expr.Analysis.null_safe`), in which
each operation gives null for a null input: a cell that matches makes its
combination true or null, never false. Thus the test runs only for such a filter,
with known columns, and every row stays when the evaluation raises.

A row whose table would pass `MAX_COMBINATIONS` rows makes the columns with the most
values unknown, one at a time, until the table fits. This only removes information,
so the test stays sound, and the row is not whole.

The whole verdict relies on the store format's rule that an indexed column holds no
null. A store that breaks the rule and is proved whole keeps its null cells.
"""

from collections.abc import Sequence
from typing import Any

import narwhals as nw
import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types

from census2_sdk import filter_expr, obs_read
from census2_sdk.catalog import INDEXED, unrecorded
from census2_sdk.filter_expr import Analysis
from census2_sdk.schema import OBS_COLUMNS, ColType

__all__ = ["MAX_COMBINATIONS", "test", "value_set"]

# The largest table of one row. Above it, the row's largest sets become unknown.
MAX_COMBINATIONS = 100_000
PRIMARY = {"all_true": [True], "all_false": [False], "mixed": [True, False]}
# The Arrow type of the nulls of a column that the row does not know, by its `ColType`.
NULL_TYPES = {
    ColType.CATEGORY: pa.string(),
    ColType.STRING: pa.string(),
    ColType.BOOL: pa.bool_(),
    ColType.INT64: pa.int64(),
    ColType.FLOAT64: pa.float64(),
}

Sets = list[list[Any] | None]


def value_set(row: dict[str, Any], column: str) -> list[Any] | None:
    """The values that the row records for `column`, or None when it records none.

    An empty set of a store with cells is not recorded: its cells hold nulls.
    """
    if column == "dataset_id":
        return [str(row["dataset_id"])]
    found: list[Any] | None = None
    if column == "is_primary_data":
        found = PRIMARY.get(str(row.get(column)))
    elif column in INDEXED and not unrecorded(row.get(column)):
        found = [str(v) for v in row[column]]
    if found is not None and not found and int(row.get("n_obs") or 0) > 0:
        return None
    return found


def _size(sets: Sets) -> int:
    return int(np.prod([1 if s is None else len(s) for s in sets]))


def _capped(sets: Sets) -> Sets:
    """`sets` with the largest sets unknown, one at a time, until the table fits."""
    sets = list(sets)
    while _size(sets) > MAX_COMBINATIONS:
        largest = max(range(len(sets)), key=lambda j: len(sets[j] or ()))
        sets[largest] = None
    return sets


def test(
    rows: Sequence[dict[str, Any]], expr: nw.Expr | None, analysis: Analysis
) -> tuple[np.ndarray, np.ndarray]:
    """For each row: kept, and whole.

    Without a filter, every row is kept and whole. When the test cannot run, every
    row is kept and none is whole.
    """
    n = len(rows)
    if expr is None:
        return np.ones(n, dtype=bool), np.ones(n, dtype=bool)
    keep, whole = np.ones(n, dtype=bool), np.zeros(n, dtype=bool)
    if not n or analysis.columns is None or not analysis.null_safe:
        return keep, whole
    columns = sorted(analysis.columns)
    sets = [_capped([value_set(row, c) for c in columns]) for row in rows]
    counts = np.array([_size(s) for s in sets], dtype=np.int64)
    total = int(counts.sum())
    data = {c: _column(c, sets, j, counts, total) for j, c in enumerate(columns)}
    try:
        values, valid = filter_expr.evaluate(
            obs_read.table(data, total), expr, analysis
        )
    except (TypeError, ValueError, NotImplementedError):
        # Such as `is_in` on a column of the null type.
        return keep, whole
    owner = np.repeat(np.arange(n), counts)
    true = np.bincount(owner, weights=values, minlength=n)
    false = np.bincount(owner, weights=~values & valid, minlength=n)
    known = np.array([all(s is not None for s in r) for r in sets], dtype=bool)
    keep = false < counts
    whole = known & (counts > 0) & (true == counts)
    return keep, whole


def _column(
    column: str, sets: list[Sets], j: int, counts: np.ndarray, total: int
) -> obs_read.FilterData:
    """Column `j` of the combination tables of the rows, one after another."""
    known = [r[j] for r in sets if r[j] is not None]
    if not known:
        col_type = OBS_COLUMNS.get(column)
        null_type = pa.null() if col_type is None else NULL_TYPES[col_type]
        return obs_read.Arrow(pa.nulls(total, null_type))
    parts: list[np.ndarray] = []
    nulls: list[np.ndarray] = []
    labels: dict[Any, int] = {}
    for r, count in zip(sets, counts, strict=True):
        if not count:
            continue
        values = r[j]
        if values is None:
            parts.append(np.zeros(count, dtype=np.int32))
            nulls.append(np.ones(count, dtype=bool))
            continue
        codes = np.array([labels.setdefault(v, len(labels)) for v in values])
        # The combinations of one row in C order: this column repeats each value
        # once for each combination of the columns after it, and tiles over the
        # columns before it.
        after = _size(r[j + 1 :])
        parts.append(np.tile(np.repeat(codes, after), count // (len(values) * after)))
        nulls.append(np.zeros(count, dtype=bool))
    codes_all = np.concatenate(parts) if parts else np.zeros(0, dtype=np.int32)
    mask = np.concatenate(nulls) if nulls else np.zeros(0, dtype=bool)
    dictionary = list(labels)
    if column == "is_primary_data":
        values_all = (
            np.array(dictionary, dtype=bool)[codes_all]
            if dictionary
            else codes_all.astype(bool)
        )
        return obs_read.Values(values_all, mask if mask.any() else None)
    return obs_read.Arrow(
        pa.DictionaryArray.from_arrays(
            codes_all.astype(np.int32),
            pa.array([str(v) for v in dictionary], type=pa.string()),
            mask=mask if mask.any() else None,
        )
    )
