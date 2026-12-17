"""Typed refs of `obs`: an optional layer that builds the nodes of the selector core.

    from census2_sdk import acc

    lung_t_cells = (acc.obs.tissue == "lung") & acc.obs.cell_type.is_in(["T cell"])
    adata = census.get_anndata("homo_sapiens", lung_t_cells & (acc.obs.nnz >= 500))

`acc.obs` has one typed ref for each column of `store_format.Obs`. A typed ref is an
`anndata.acc.AdRef`, as an untyped ref of `census2_sdk.A` is, and each of its methods
builds the same node as the untyped method. Thus the SDK takes a typed selector as it
takes any other selector. The core does not import this module, and
`import census2_sdk` does not load it.

The types add these checks for a type checker:

- It knows the columns and their kinds. It reports a column that the schema does not
  name, and a predicate that the kind does not take, such as `acc.obs.tissue < 5` or
  `acc.obs.nnz >= "x"`. Each typed ref has only the methods of its kind.
- A multi-valued column, such as `disease`, takes `has_any` and `has_all`. `==` and
  `!=` with a literal raise `TypeError`, and mypy reports them with the error code
  `deprecated`. `==` with a ref stays ref equality, so a typed ref works as a dict
  key.

`acc.obs["name"]` gives the untyped ref `A.obs["name"]`, for a column that the schema
does not name. `acc.var` waits for a schema of `var`; until then, `A.var` names the
`var` columns.

The schema binds each kind to its ref class. `TypedObs` reads that binding from its
base class at run time, so the static types and the run-time refs come from one
definition.
"""

import types
from collections.abc import Callable, Iterable
from typing import TYPE_CHECKING, Any, NoReturn, get_args, get_origin, overload

from anndata.acc import AdAcc, AdRef

from census2_sdk.selectors import (
    A,
    And,
    Between,
    Closed,
    Compare,
    IsIn,
    Members,
    Not,
    Op,
    Or,
    Ref,
    SelectorLike,
    StrNamespace,
    Truth,
    Value,
    _as_ref,
    _BaseRef,
    _compare,
    _or_not_implemented,
    _selector,
)
from census2_sdk.store_format import KINDS, MULTIVALUE_SEP, Obs

if TYPE_CHECKING:
    from typing_extensions import deprecated
else:  # the decorator only marks a misuse for a type checker

    def deprecated(message: str) -> Callable[[object], object]:
        return lambda f: f


__all__ = [
    "BoolRef",
    "CategoryRef",
    "FloatRef",
    "IntRef",
    "MultiValueRef",
    "StringRef",
    "TypedObs",
    "obs",
]

Number = int | float


class CategoryRef(_BaseRef):
    """A column of labels, such as `tissue`: `==`, `!=`, `is_in`, and `.str`."""

    def __eq__(self, other: str | AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__eq__(other)

    def __ne__(self, other: str | AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__ne__(other)

    __hash__ = _BaseRef.__hash__

    def is_in(self, values: Iterable[str]) -> IsIn:
        """The value is one of `values`."""
        return IsIn.of(self, values)

    # Last in the class: the name `str` hides the builtin in the rest of the body.
    @property
    def str(self) -> StrNamespace:
        """The string predicates: `starts_with`, `ends_with`, and `contains`."""
        return StrNamespace(self)


class StringRef(CategoryRef):
    """A column of distinct strings (`observation_joinid`), with the same predicates."""


class MultiValueRef(_BaseRef):
    """A multi-valued column, such as `disease`: a cell holds members joined by ' || '.

    `has_any` and `has_all` test it. `==` and `!=` with a literal raise `TypeError`,
    because a comparison of the joined value is rarely what a selector means. `==`
    and `!=` with a ref, or with a string that names a ref, give ref equality.
    """

    def has_any(self, values: Iterable[str]) -> Members:
        """A member of the cell's value is one of `values`."""
        return Members.of(self, "any", values)

    def has_all(self, values: Iterable[str]) -> Members:
        """Each of `values` is a member of the cell's value. Other members can occur."""
        return Members.of(self, "all", values)

    def _refuse(self, symbol: str) -> NoReturn:
        raise TypeError(
            f"{self!r} is multi-valued: a cell can hold several values joined by "
            f"{MULTIVALUE_SEP!r}, so {symbol} with a literal is refused. Use "
            f"has_any([...]) for any of the values, or has_all([...]) for all of them"
        )

    def _ref_compare(self, op: Op, other: object) -> Compare:
        node = _compare(self, op, other)
        if node is not None and _as_ref(node.value) is None:
            self._refuse(op.value)
        return _or_not_implemented(node)

    @overload  # type: ignore[override]
    def __eq__(self, other: AdRef[Any, Any]) -> Compare: ...
    @overload
    @deprecated("a multi-valued column takes has_any([...]) or has_all([...])")
    def __eq__(self, other: Value) -> NoReturn: ...
    def __eq__(self, other: object) -> Compare:
        return self._ref_compare(Op.EQ, other)

    @overload  # type: ignore[override]
    def __ne__(self, other: AdRef[Any, Any]) -> Compare: ...
    @overload
    @deprecated("a multi-valued column takes has_any([...]) or has_all([...])")
    def __ne__(self, other: Value) -> NoReturn: ...
    def __ne__(self, other: object) -> Compare:
        return self._ref_compare(Op.NE, other)

    __hash__ = _BaseRef.__hash__


class _NumberRef(_BaseRef):
    """A numeric column: comparisons with a number, `is_between`, and `is_in`."""

    def __eq__(self, other: Number | AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__eq__(other)

    def __ne__(self, other: Number | AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__ne__(other)

    __hash__ = _BaseRef.__hash__

    def __lt__(self, other: Number) -> Compare:
        return _or_not_implemented(_compare(self, Op.LT, other))

    def __le__(self, other: Number) -> Compare:
        return _or_not_implemented(_compare(self, Op.LE, other))

    def __gt__(self, other: Number) -> Compare:
        return _or_not_implemented(_compare(self, Op.GT, other))

    def __ge__(self, other: Number) -> Compare:
        return _or_not_implemented(_compare(self, Op.GE, other))

    def is_between(
        self, lower: Number, upper: Number, closed: Closed = "both"
    ) -> Between:
        """The value is from `lower` to `upper`, as `narwhals.Expr.is_between`."""
        return Between(self, lower, upper, closed)

    def is_in(self, values: Iterable[Number]) -> IsIn:
        """The value is one of `values`."""
        return IsIn.of(self, values)


class IntRef(_NumberRef):
    """An integer column, such as `nnz`."""


class FloatRef(_NumberRef):
    """A floating-point column, such as `raw_sum`."""


class BoolRef(_BaseRef):
    """A boolean column, such as `is_primary_data`: the ref itself is a predicate.

    `&`, `|`, and `~` combine it with other selectors. `==` takes a ref only.
    """

    def __eq__(self, other: AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__eq__(other)

    def __ne__(self, other: AdRef[Any, Any]) -> Compare:  # type: ignore[override]
        return super().__ne__(other)

    __hash__ = _BaseRef.__hash__

    def __and__(self, other: SelectorLike) -> And:
        return And(Truth(self), _selector(other))

    def __rand__(self, other: SelectorLike) -> And:
        return And(_selector(other), Truth(self))

    def __or__(self, other: SelectorLike) -> Or:
        return Or(Truth(self), _selector(other))

    def __ror__(self, other: SelectorLike) -> Or:
        return Or(_selector(other), Truth(self))

    def __invert__(self) -> Not:
        return ~Truth(self)


def _bindings(cls: type) -> dict[str, Any]:
    """The class that `cls` binds to each type parameter of `store_format.Obs`."""
    base = next(b for b in types.get_original_bases(cls) if get_origin(b) is Obs)
    names = [p.__name__ for p in Obs.__type_params__]
    return dict(zip(names, get_args(base), strict=True))


class TypedObs(Obs[CategoryRef, MultiValueRef, StringRef, BoolRef, IntRef, FloatRef]):
    """The typed refs of `obs`. `acc.obs["name"]` gives the untyped `A.obs["name"]`."""

    def __init__(self) -> None:
        bound = _bindings(type(self))
        for name, kind in KINDS.items():
            setattr(self, name, AdAcc(ref_class=bound[kind]).obs[name])

    def __getitem__(self, name: str) -> Ref:
        return A.obs[name]


obs = TypedObs()
