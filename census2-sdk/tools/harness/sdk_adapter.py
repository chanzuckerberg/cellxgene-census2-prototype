"""The Census 2 SDK as the stack under test of the validation harness.

`answer` takes one bound corpus query and the clamp of its recorded Census 1 result. It
translates the query's TileDB-SOMA `value_filter` into an SDK selector. It runs
`get_anndata`, `get_obs`, `get_var`, or `get_presence_matrix` over the catalog and returns
the canonical arrays of the result. The comparator then reads the two sides in the same
form.

The adapter translates a conjunction of equality and membership clauses on the `obs`
columns of the store format, and one on the `var` columns. A query outside that
grammar, or one that the SDK refuses before it opens a store, raises `Unsupported`
with the reason. The driver then lists the query instead of a false difference.

A var filter gives a selector for `get_var`, and the SDK selects the genes. For a
`get_anndata` query, the adapter gives the `feature_id`s of these genes to the SDK as
`var_ids`.

A presence result is the matrix of `get_presence_matrix` in the order of the SDK. It
also holds the `dataset_id` of each row and the `feature_id` of each column. The driver
aligns it with the Census 1 matrix by these labels.
"""

import ast
import functools
import operator
import re
from collections.abc import Iterable, Sequence
from typing import Any

from scipy import sparse

import census2_sdk
from census2_sdk import A
from census2_sdk.gene_reference import ORGANISMS
from census2_sdk.selectors import Kind, Selector, Truth
from harness.canonical import (
    Arrays,
    canonicalize_anndata,
    canonicalize_frame,
    presence_arrays,
)
from harness.corpus import BoundQuery

CLAUSE = re.compile(r"^(?P<column>\w+) (?P<op>==|in) (?P<value>.+)$")
# A presence query opens every store of the organism. With 32 workers, the read of the
# 1,086 human stores took 18 s from a laptop.
PRESENCE_WORKERS = 32


class Unsupported(Exception):
    """The SDK cannot express this query. The message names the reason."""


def _values(text: str) -> list[Any]:
    """The literal values of a clause, such as `'lung'`, `True`, or a list of them."""
    try:
        value = ast.literal_eval(text)
    except (SyntaxError, ValueError) as error:
        raise Unsupported(f"the filter value is not a literal: {text!r}") from error
    return value if isinstance(value, list) else [value]


def clauses(value_filter: str) -> list[str]:
    """The clauses of a conjunction, split on ` and ` outside quotes and brackets."""
    parts, start, quote, depth, i = [], 0, "", 0, 0
    while i < len(value_filter):
        c = value_filter[i]
        if quote:
            if c == "\\":
                i += 1  # the escaped character belongs to the string
            elif c == quote:
                quote = ""
        elif c in "'\"":
            quote = c
        elif c in "([":
            depth += 1
        elif c in ")]":
            depth -= 1
        elif depth == 0 and value_filter.startswith(" and ", i):
            parts.append(value_filter[start:i])
            start = i + len(" and ")
            i = start
            continue
        i += 1
    parts.append(value_filter[start:])
    return [p.strip() for p in parts]


def translate(value_filter: str, pins: dict[str, Any]) -> Selector:
    """The selector of a conjunction of equality and membership clauses on `obs`.

    Each clause names one obs column and its literal values. A boolean column takes
    the bare ref for `== True` and its negation for `== False`. A multi-valued column
    takes the bare term of the pin, and a cell matches when the term is a member of
    its value. The Census 1 filter lists the joined values that hold the term
    (`<column>_matches` in the pins), because Census 1 compares the whole string.
    """
    terms: list[Selector] = []
    for column, values in _clauses(value_filter):
        if column in census2_sdk.store_format.MULTIVALUED:
            if values != pins.get(f"{column}_matches"):
                raise Unsupported(f"no bare term is pinned for {column} = {values}")
            terms.append(A.obs[column].has_any([pins[column]]))
        elif census2_sdk.OBS_KINDS.get(column) is Kind.BOOL:
            terms.append(_truth(column, values))
        else:
            terms.append(A.obs[column].is_in(values))
    return functools.reduce(operator.and_, terms)


def _truth(column: str, values: list[Any]) -> Selector:
    """The selector of a clause on a boolean column: the bare ref, or its negation."""
    wanted = set(values)
    if wanted == {True}:
        return Truth(A.obs[column])
    if wanted == {False}:
        return ~A.obs[column]
    raise Unsupported(f"a boolean column takes True or False: {column} in {values}")


def translate_var(var_filter: str, columns: Iterable[str]) -> Selector:
    """The selector of a conjunction of equality and membership clauses on `var`.

    `columns` names the columns of `var`, and a clause on another column raises
    `Unsupported`.
    """
    held = set(columns)
    terms: list[Selector] = []
    for column, values in _clauses(var_filter):
        if column not in held:
            raise Unsupported(f"var has no column {column!r}: {var_filter!r}")
        terms.append(A.var[column].is_in(values))
    return functools.reduce(operator.and_, terms)


def _clauses(value_filter: str) -> list[tuple[str, list[Any]]]:
    """The column and the values of each clause of a conjunction."""
    parsed = []
    for clause in clauses(value_filter):
        match = CLAUSE.match(clause)
        if match is None:
            raise Unsupported(
                f"the adapter takes equality and membership only: {clause!r}"
            )
        parsed.append((match["column"], _values(match["value"])))
    return parsed


def answer(
    query: BoundQuery,
    census: census2_sdk.Census,
    clamp: Sequence[str],
    pins: dict[str, Any],
) -> tuple[Arrays, list[str]]:
    """The canonical arrays of the SDK's answer to `query`, and notes on how it ran."""
    accessors = {"get_anndata", "get_obs", "get_var", "get_presence_matrix"}
    if query.accessor not in accessors:
        raise Unsupported(f"the SDK has no {query.accessor} accessor")
    if query.modality != "census_data":
        raise Unsupported("the SDK reads no spatial experiment")
    organism = query.experiment
    if organism not in ORGANISMS:
        raise Unsupported(f"the SDK pins no gene reference for {organism}")
    if query.accessor == "get_presence_matrix":
        # The oracle runner does not clamp a presence query, so the clamp does not apply.
        presence = census.get_presence_matrix(organism, max_workers=PRESENCE_WORKERS)
        matrix = sparse.csr_matrix(presence.to_numpy())
        return presence_arrays(matrix, presence.index, presence.columns), []
    var_filter = None
    if query.var_filter:
        var_filter = translate_var(query.var_filter, census.get_var(organism).columns)
    if query.accessor == "get_var":
        # The oracle runner does not clamp a `get_var` query, so the clamp does not apply.
        var = census.get_var(organism, var_filter)
        return canonicalize_frame("var", var), []

    obs_filter: Selector = A.obs["dataset_id"].is_in(sorted(clamp))
    if query.obs_filter:
        obs_filter = translate(query.obs_filter, pins) & obs_filter
    try:  # the SDK refuses a column outside the store format, or a predicate of a kind
        census2_sdk.selectors.analyze(obs_filter, "obs", census2_sdk.OBS_KINDS)
    except (TypeError, ValueError) as error:
        raise Unsupported(str(error)) from error
    # Any other error of the read is a defect of the stores or the SDK, so it fails the run.
    if query.accessor == "get_obs":
        # The oracle runner asks Census 1 for the same columns.
        columns = ["dataset_id", "observation_joinid", *query.obs_columns]
        obs = census.get_obs(organism, obs_filter, column_names=columns)
        return canonicalize_frame("obs", obs), []
    layers = [name for name in query.layers if name != "raw"]
    if var_filter is not None:
        # The genes come from the reference. Thus a gene of the filter that the
        # reference does not hold is a difference of the gene sets, and not an error.
        var_ids = list(census.get_var(organism, var_filter).index)
        adata = census.get_anndata(organism, obs_filter, var_ids=var_ids, layers=layers)
    else:
        adata = census.get_anndata(organism, obs_filter, layers=layers)
    adata.uns["x_layer_name"] = "raw"
    return canonicalize_anndata(adata), []
