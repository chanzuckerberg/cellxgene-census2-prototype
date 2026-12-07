"""Typed columns of `obs`: an optional layer that builds plain Narwhals expressions.

    from census2_sdk.typed_columns import obs

    lung_t_cells = (obs.tissue == "lung") & obs.cell_type.isin(["T cell"])
    adata = census.get_anndata("homo_sapiens", lung_t_cells & (obs.nnz >= 500))

`obs` has one typed column for each column of `census2_sdk.schema.Obs`. Each operator
gives a plain `narwhals.Expr`, the same expression that a user can write by hand with
`nw.col`. Thus the core of the SDK takes it as it takes any other filter, and `&`,
`|`, and `~` are the operators of Narwhals. The core does not import this module.

The types add these checks:

- A type checker knows the columns and their kinds. It reports a column that the
  schema does not name, and an operator that the kind does not take, such as
  `obs.nnz >= "x"`.
- A multi-valued column, such as `disease`, takes `has_any` and `has_all`, which
  find a member of the joined value. `==`, `!=`, and `isin` on it raise `TypeError`,
  and mypy reports them with the error code `deprecated`.

The escape hatches give the rest of Narwhals: `obs["name"]` is `nw.col("name")` for a
column that the schema does not name, and `.expr` of a typed column is its `nw.col`.
A boolean column, such as `is_primary_data`, is a plain `nw.col` already.

The schema binds each kind to its class. `TypedObs` reads that binding from its base
class at run time, so the static types and the run-time objects come from one
definition.
"""

import re
import types
from collections.abc import Callable, Iterable
from functools import reduce
from typing import TYPE_CHECKING, Any, Literal, NoReturn, get_args, get_origin

import narwhals as nw
from narwhals.expr_str import ExprStringNamespace

from census2_sdk.schema import KINDS, MULTIVALUE_SEP, Obs

if TYPE_CHECKING:
    from typing_extensions import deprecated
else:  # the decorator only marks a misuse for a type checker

    def deprecated(message: str) -> Callable[[object], object]:
        return lambda f: f


__all__ = [
    "CategoryColumn",
    "FloatColumn",
    "IntColumn",
    "MultiValueColumn",
    "StringColumn",
    "TypedObs",
    "members_pattern",
    "obs",
    "re2_escape",
]

Number = int | float
Inclusive = Literal["both", "neither", "left", "right"]
# `between` takes the words of `pandas.Series.between`; Narwhals names one otherwise.
CLOSED: dict[str, Literal["both", "none", "left", "right"]] = {
    "both": "both",
    "neither": "none",
    "left": "left",
    "right": "right",
}

# RE2 takes a backslash before a punctuation character as that character.
_RE2_SPECIAL = re.compile(r"([\\.+*?()|\[\]{}^$])")


def re2_escape(text: str) -> str:
    """`text` as a literal in a regular expression of RE2 or of Python's `re`."""
    return _RE2_SPECIAL.sub(r"\\\1", text)


def members_pattern(values: Iterable[str]) -> str:
    """A regular expression that finds one of `values` as a member of a joined value.

    The members of a cell's value are joined by `schema.MULTIVALUE_SEP`. The pattern
    takes any space around a member, as the catalog strips it.
    """
    sep = re2_escape(MULTIVALUE_SEP.strip())
    either = "|".join(re2_escape(v) for v in values)
    return rf"(?:^|{sep})\s*(?:{either})\s*(?:{sep}|$)"


def _labels(values: Iterable[str], where: str) -> list[str]:
    """The values of `isin`, `has_any`, or `has_all`, as a list of at least one str."""
    if isinstance(values, str):
        raise TypeError(f"{where} takes a list of values, not the str {values!r}")
    labels = list(values)
    if not labels:
        raise ValueError(f"{where} takes at least one value")
    return labels


class _Column:
    """One `obs` column of the schema, by its name."""

    __slots__ = ("name",)

    def __init__(self, name: str) -> None:
        self.name = name

    @property
    def expr(self) -> nw.Expr:
        """The column as `nw.col`, for the rest of the Narwhals API."""
        return nw.col(self.name)

    def __repr__(self) -> str:
        return f"obs.{self.name}"


class CategoryColumn(_Column):
    """A column of labels, such as `tissue`: `==`, `!=`, `isin`, and `.str`."""

    __slots__ = ()

    def __eq__(self, other: str) -> nw.Expr:  # type: ignore[override]
        return nw.col(self.name) == other

    def __ne__(self, other: str) -> nw.Expr:  # type: ignore[override]
        return nw.col(self.name) != other

    __hash__ = None  # type: ignore[assignment]

    def isin(self, values: Iterable[str]) -> nw.Expr:
        """The value is one of `values`, as `pandas.Series.isin`."""
        return nw.col(self.name).is_in(_labels(values, f"{self!r}.isin"))

    @property
    def str(self) -> ExprStringNamespace[nw.Expr]:
        """The string operations of Narwhals, such as `starts_with`, on the labels."""
        return nw.col(self.name).cast(nw.String).str


class StringColumn(CategoryColumn):
    """A column of distinct strings (`observation_joinid`), with the same operators."""

    __slots__ = ()


class MultiValueColumn(_Column):
    """A multi-valued column, such as `disease`: a cell holds members joined by ' || '.

    `has_any` and `has_all` test it. `==`, `!=`, and `isin` raise `TypeError`,
    because a comparison of the joined value is rarely what a filter means.
    """

    __slots__ = ()

    def has_any(self, values: Iterable[str]) -> nw.Expr:
        """A member of the cell's value is one of `values`."""
        pattern = members_pattern(_labels(values, f"{self!r}.has_any"))
        return nw.col(self.name).cast(nw.String).str.contains(pattern)

    def has_all(self, values: Iterable[str]) -> nw.Expr:
        """Each of `values` is a member of the cell's value. Other members can occur."""
        labels = _labels(values, f"{self!r}.has_all")
        return reduce(lambda a, b: a & b, (self.has_any([v]) for v in labels))

    def _refuse(self, operator: str) -> NoReturn:
        raise TypeError(
            f"{self.name} is multi-valued: a cell can hold several values joined by "
            f"{MULTIVALUE_SEP!r}, so {operator} is refused. Use "
            f"obs.{self.name}.has_any([...]) for any of the values, or "
            f"obs.{self.name}.has_all([...]) for all of them"
        )

    @deprecated("a multi-valued column takes has_any([...]) or has_all([...])")
    def __eq__(self, other: object) -> NoReturn:
        self._refuse("==")

    @deprecated("a multi-valued column takes has_any([...]) or has_all([...])")
    def __ne__(self, other: object) -> NoReturn:
        self._refuse("!=")

    __hash__ = None  # type: ignore[assignment]

    @deprecated("a multi-valued column takes has_any([...]) or has_all([...])")
    def isin(self, values: Iterable[str]) -> NoReturn:
        self._refuse("isin")


class _NumberColumn(_Column):
    """A numeric column: comparisons with a number, and `between`."""

    __slots__ = ()

    def __eq__(self, other: Number) -> nw.Expr:  # type: ignore[override]
        return nw.col(self.name) == other

    def __ne__(self, other: Number) -> nw.Expr:  # type: ignore[override]
        return nw.col(self.name) != other

    __hash__ = None  # type: ignore[assignment]

    def __lt__(self, other: Number) -> nw.Expr:
        return nw.col(self.name) < other

    def __le__(self, other: Number) -> nw.Expr:
        return nw.col(self.name) <= other

    def __gt__(self, other: Number) -> nw.Expr:
        return nw.col(self.name) > other

    def __ge__(self, other: Number) -> nw.Expr:
        return nw.col(self.name) >= other

    def between(
        self, left: Number, right: Number, inclusive: Inclusive = "both"
    ) -> nw.Expr:
        """The value is from `left` to `right`, as `pandas.Series.between`."""
        return nw.col(self.name).is_between(left, right, closed=CLOSED[inclusive])


class IntColumn(_NumberColumn):
    """An integer column, such as `nnz`."""

    __slots__ = ()


class FloatColumn(_NumberColumn):
    """A floating-point column, such as `raw_sum`."""

    __slots__ = ()


def _bindings(cls: type) -> dict[str, Any]:
    """The class that `cls` binds to each type parameter of `schema.Obs`."""
    base = next(b for b in types.get_original_bases(cls) if get_origin(b) is Obs)
    names = [p.__name__ for p in Obs.__type_params__]
    return dict(zip(names, get_args(base), strict=True))


class TypedObs(
    Obs[CategoryColumn, MultiValueColumn, StringColumn, nw.Expr, IntColumn, FloatColumn]
):
    """The typed columns of `obs`. `obs["name"]` gives `nw.col("name")`."""

    def __init__(self) -> None:
        bound = _bindings(type(self))
        for name, kind in KINDS.items():
            column = bound[kind]
            setattr(self, name, nw.col(name) if column is nw.Expr else column(name))

    def __getitem__(self, name: str) -> nw.Expr:
        return nw.col(name)


obs = TypedObs()
