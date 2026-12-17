"""Selectors: predicates on `anndata.acc` refs, compiled to Narwhals expressions.

A selector picks rows of one axis: the cells of `obs`, or the genes of `var`. It is a
small tree of frozen nodes. Each leaf names a column with a ref and holds literal
values:

    from census2_sdk.selectors import A

    lung = (A.obs["tissue"] == "lung") & A.obs["nnz"].is_between(500, 5000)

This module owns the syntax and the analysis of a selector. Narwhals owns the
semantics and the evaluation. `compile` gives a `narwhals.Expr` through the public
API of Narwhals, with one Narwhals call for each operator, and Narwhals evaluates it.
This module has no evaluator of its own.

**Refs.** `A` is `anndata.acc.AdAcc(ref_class=Ref)`. It gives refs such as
`A.obs["cell_type"]`, `A.var["feature_name"]`, `A.obs.index`, and `A.var.index`. A
`Ref` is an `anndata.acc.AdRef` that also has the predicate methods. A selector reads
the columns and the index of `obs` and `var`. `analyze` refuses a ref into `X`, a
layer, `obsm`, `varm`, `obsp`, or `varp`.

**The predicates**, by the kind of the column (`Kind`):

| Kind | Predicates |
|---|---|
| `TEXT` | `==`, `!=`, `is_in`, `str.starts_with`, `str.ends_with`, `str.contains` |
| `MULTI_VALUE` | `has_any`, `has_all` |
| `NUMBER` | `==`, `!=`, `<`, `<=`, `>`, `>=`, `is_between`, `is_in` |
| `BOOL` | the ref itself |
| every kind | `is_null`, `is_not_null` |

`&`, `|`, and `~` combine selectors. `str.contains` finds a substring, and it takes no
regular expression. A multi-valued column joins the members of a cell with a
separator, and `has_any` and `has_all` find members.

**The nodes** are `Compare`, `IsIn`, `Between`, `StrMatch`, `Members`, `IsNull`,
`Truth`, `And`, `Or`, and `Not`. A field holds a ref, a literal of a JSON type (`str`,
`int`, `float`, or `bool`), a tuple of literals, or an enum value. No node holds a
Narwhals expression.

**The functions.** The caller gives the facts of its data. This module holds nothing
specific to one dataset format.

- `analyze(selector, axis, kinds)` checks a selector against the kind of each column,
  and gives the columns that it reads (`Analysis`).
- `compile(selector, sep=...)` gives the Narwhals expression. `sep` is the separator
  of the multi-valued columns.
- `evaluate(table, expr, analysis)` evaluates the expression on a pyarrow table.

**`==` and `!=` on a ref** always give a `Compare` node, as a column of SQLAlchemy
does. Python then asks for the truth of the node in some places, such as a dict
lookup, `in`, or `and`. `Compare.__bool__` gives anndata's ref equality when the other
side is a ref, or a string that names one, such as `"obs.tissue"`. Thus refs keep
working as dict keys and in sets. For a literal, `__bool__` raises `TypeError`, so
`(A.obs["tissue"] == "lung") and (...)` fails. Every other node raises `TypeError` in
`__bool__`. A ref ignores its `ref_class` in `==` and in `hash`, so a ref of this
module equals the `anndata.acc.A` ref of the same column.
"""

import numbers
import operator
import re
from collections.abc import Callable, Hashable, Iterable, Mapping
from dataclasses import dataclass, replace
from enum import Enum
from functools import reduce
from typing import Any, Literal, NoReturn, assert_never, cast

import narwhals as nw
import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
from anndata import AnnData
from anndata.acc import AdAcc, AdRef, MetaAcc

__all__ = [
    "INDEX",
    "A",
    "Analysis",
    "And",
    "BaseRef",
    "Between",
    "Closed",
    "Compare",
    "IsIn",
    "IsNull",
    "Kind",
    "Members",
    "Not",
    "Op",
    "Or",
    "Ref",
    "Selector",
    "SelectorLike",
    "StrMatch",
    "StrNamespace",
    "StrOp",
    "Truth",
    "TruthOperators",
    "Value",
    "analyze",
    "as_ref",
    "as_selector",
    "compile",
    "evaluate",
    "members_pattern",
    "re2_escape",
]

# A literal of a node. `None` is a literal only so that `analyze` can refuse it with
# a message that names `is_null`.
type Value = str | int | float | bool | None
type Closed = Literal["both", "left", "right", "none"]
type Axis = Literal["obs", "var"]

# The name of the index in the table that `evaluate` reads. anndata reserves this
# name, so no column of `obs` or `var` has it.
INDEX = "_index"
# The name of the evaluated selector in the table.
KEEP = "__census2_keep"


class Kind(Enum):
    """The kind of a column. It decides which predicates the column takes."""

    TEXT = "text"
    MULTI_VALUE = "multi-valued"
    NUMBER = "number"
    BOOL = "bool"


class Op(Enum):
    """The operator of a `Compare` node."""

    EQ = "=="
    NE = "!="
    LT = "<"
    LE = "<="
    GT = ">"
    GE = ">="


class StrOp(Enum):
    """The operation of a `StrMatch` node, with the name of its Narwhals method."""

    STARTS_WITH = "starts_with"
    ENDS_WITH = "ends_with"
    CONTAINS = "contains"


def _literal(value: object, where: str) -> Value:
    """`value` as a literal of a node. Any other value raises `TypeError`."""
    if value is None or isinstance(value, str | bool | int | float):
        return value
    if isinstance(value, numbers.Integral):  # such as a NumPy integer
        return int(value)
    if isinstance(value, numbers.Real):
        return float(value)
    raise TypeError(f"{where} takes a str, int, float, or bool, not {value!r}")


def _literals(values: Iterable[object], where: str) -> tuple[Value, ...]:
    """The values of `is_in`, `has_any`, or `has_all`, as a tuple of one or more."""
    if isinstance(values, str):
        raise TypeError(f"{where} takes a list of values, not the str {values!r}")
    found = tuple(_literal(v, where) for v in values)
    if not found:
        raise ValueError(f"{where} takes at least one value")
    return found


class _Node:
    """The operators of every node: `&`, `|`, and `~`. A node has no truth value."""

    __slots__ = ()

    def __and__(self, other: "SelectorLike") -> "And":
        return And(cast("Selector", self), as_selector(other))

    def __rand__(self, other: "SelectorLike") -> "And":
        return And(as_selector(other), cast("Selector", self))

    def __or__(self, other: "SelectorLike") -> "Or":
        return Or(cast("Selector", self), as_selector(other))

    def __ror__(self, other: "SelectorLike") -> "Or":
        return Or(as_selector(other), cast("Selector", self))

    def __invert__(self) -> "Not":
        return Not(cast("Selector", self))

    def __bool__(self) -> bool:
        raise TypeError(
            "a selector has no truth value: combine selectors with &, |, and ~, "
            "not with and, or, and not"
        )


@dataclass(frozen=True)
class Compare(_Node):
    """`ref <op> value`. `analyze` refuses a ref as the value."""

    ref: AdRef[Any, Any]
    op: Op
    value: "AdRef[Any, Any] | Value"

    def __bool__(self) -> bool:
        """anndata's ref equality, for `==` or `!=` with a ref or a string that names one.

        A dict lookup, `in`, and a set ask for it. Any other node raises `TypeError`.
        """
        other = as_ref(self.value) if self.op in (Op.EQ, Op.NE) else None
        if other is None:
            return super().__bool__()
        return _same_ref(self.ref, other) == (self.op is Op.EQ)


@dataclass(frozen=True)
class IsIn(_Node):
    """The value of `ref` is one of `values`."""

    ref: AdRef[Any, Any]
    values: tuple[Value, ...]

    @classmethod
    def of(cls, ref: AdRef[Any, Any], values: Iterable[object]) -> "IsIn":
        return cls(ref, _literals(values, f"{ref!r}.is_in"))


@dataclass(frozen=True)
class Between(_Node):
    """The value of `ref` is from `lower` to `upper`. `closed` names the bounds it takes."""

    ref: AdRef[Any, Any]
    lower: Value
    upper: Value
    closed: Closed = "both"

    def __post_init__(self) -> None:
        # The bounds become plain literals, such as an int for a NumPy integer.
        for field in ("lower", "upper"):
            value = _literal(getattr(self, field), f"{self.ref!r}.is_between")
            object.__setattr__(self, field, value)
        if self.closed not in ("both", "left", "right", "none"):
            raise ValueError(
                f"closed is 'both', 'left', 'right', or 'none', not {self.closed!r}"
            )


@dataclass(frozen=True)
class StrMatch(_Node):
    """The text of `ref` starts with, ends with, or contains `text`."""

    ref: AdRef[Any, Any]
    op: StrOp
    text: str

    def __post_init__(self) -> None:
        if not isinstance(self.text, str):
            raise TypeError(
                f"{self.ref!r}.str.{self.op.value} takes a str, not {self.text!r}"
            )


@dataclass(frozen=True)
class Members(_Node):
    """A member of the multi-valued `ref` is one of `values` (`any`), or each of them (`all`)."""

    ref: AdRef[Any, Any]
    has: Literal["any", "all"]
    values: tuple[str, ...]

    @classmethod
    def of(
        cls, ref: AdRef[Any, Any], has: Literal["any", "all"], values: Iterable[str]
    ) -> "Members":
        found = _literals(values, f"{ref!r}.has_{has}")
        if not all(isinstance(v, str) for v in found):
            raise TypeError(f"{ref!r}.has_{has} takes str values, not {found!r}")
        return cls(ref, has, cast("tuple[str, ...]", found))


@dataclass(frozen=True)
class IsNull(_Node):
    """The value of `ref` is null."""

    ref: AdRef[Any, Any]


@dataclass(frozen=True)
class Truth(_Node):
    """The value of the boolean `ref` is true."""

    ref: AdRef[Any, Any]


@dataclass(frozen=True)
class And(_Node):
    left: "Selector"
    right: "Selector"


@dataclass(frozen=True)
class Or(_Node):
    left: "Selector"
    right: "Selector"


@dataclass(frozen=True)
class Not(_Node):
    operand: "Selector"


type Selector = (
    Compare | IsIn | Between | StrMatch | Members | IsNull | Truth | And | Or | Not
)
# What a call takes as a selector: a node, or a ref of a boolean column.
type SelectorLike = Selector | AdRef[Any, Any]

# Refs of the plain `AdRef` class, which a string resolves to.
_PLAIN: AdAcc[AdRef[Any, Any]] = AdAcc()


def as_selector(value: object) -> Selector:
    """`value` as a node. A ref is a predicate on its boolean column (`Truth`)."""
    if isinstance(value, _Node):
        return cast("Selector", value)
    if isinstance(value, AdRef):
        return Truth(value)
    raise TypeError(
        "a selector is a predicate on refs, such as A.obs['tissue'] == 'lung', "
        f"not {type(value).__name__}"
    )


def as_ref(value: object) -> AdRef[Any, Any] | None:
    """`value` as a ref: a ref, or a string that names one, such as `"obs.tissue"`."""
    if isinstance(value, AdRef):
        return value
    if isinstance(value, str):
        try:
            return _PLAIN.resolve(value, strict=False, vec=True)
        except (TypeError, ValueError):
            return None
    return None


def _plain(ref: AdRef[Any, Any]) -> Hashable:
    """The accessor of `ref` with the plain `AdRef` class, so that `ref_class` does not count."""
    acc = ref.acc
    return acc if acc.ref_class is AdRef else replace(acc, ref_class=AdRef)


def _same_ref(left: AdRef[Any, Any], right: AdRef[Any, Any]) -> bool:
    return _plain(left) == _plain(right) and bool(left.idx == right.idx)


class BaseRef(AdRef[Hashable, AnnData]):
    """The base class of a ref with predicates: `==`, `!=`, `hash`, and the null tests.

    `Ref` and the typed refs of a typed layer, such as `census2_sdk.acc`, subclass it.
    `==` and `!=` give a `Compare` node, whose truth value is anndata's ref equality
    (see the module docstring). `hash` ignores `ref_class`, as `==` does, so a ref
    hashes as the `anndata.acc.A` ref of the same column. A subclass that defines
    `__eq__` sets `__hash__ = BaseRef.__hash__`, because Python clears an inherited
    `__hash__` in that case.

    For any other value, such as a list, `==` and `!=` give `NotImplemented`, and
    Python compares by identity, as for an `AdRef`. A subclass builds its own
    comparison operators with `_comparison`, which has the same rule.
    """

    def __eq__(self, other: object) -> Compare:  # type: ignore[override]
        return self._comparison(Op.EQ, other)

    def __ne__(self, other: object) -> Compare:  # type: ignore[override]
        return self._comparison(Op.NE, other)

    def _comparison(self, op: Op, other: object) -> Compare:
        """`Compare(self, op, other)` for a ref or a literal, or else `NotImplemented`."""
        return _or_not_implemented(_compare(self, op, other))

    def __hash__(self) -> int:
        return hash((_plain(self), self.idx))

    def is_null(self) -> IsNull:
        """The value is null."""
        return IsNull(self)

    def is_not_null(self) -> Not:
        """The value is not null."""
        return Not(IsNull(self))


def _or_not_implemented(node: Compare | None) -> Compare:
    """`node`, or `NotImplemented`, so that Python tries the other operand.

    The test is `is None`, because the truth value of a node raises.
    """
    return NotImplemented if node is None else node


def _compare(ref: AdRef[Any, Any], op: Op, other: object) -> Compare | None:
    """`Compare(ref, op, other)`, or None for a value that is not a ref or a literal."""
    if isinstance(other, AdRef):
        return Compare(ref, op, other)
    try:
        return Compare(ref, op, _literal(other, op.value))
    except TypeError:
        return None


@dataclass(frozen=True)
class StrNamespace:
    """The string predicates of a text ref: `ref.str.starts_with("lu")`."""

    ref: AdRef[Any, Any]

    def starts_with(self, prefix: str) -> StrMatch:
        return StrMatch(self.ref, StrOp.STARTS_WITH, prefix)

    def ends_with(self, suffix: str) -> StrMatch:
        return StrMatch(self.ref, StrOp.ENDS_WITH, suffix)

    def contains(self, substring: str) -> StrMatch:
        """The text contains `substring`. A regular expression is not taken."""
        return StrMatch(self.ref, StrOp.CONTAINS, substring)


class TruthOperators:
    """`&`, `|`, and `~` on a ref of a boolean column: the ref is a predicate (`Truth`)."""

    def __and__(self, other: SelectorLike) -> And:
        return And(Truth(cast("AdRef[Any, Any]", self)), as_selector(other))

    def __rand__(self, other: SelectorLike) -> And:
        return And(as_selector(other), Truth(cast("AdRef[Any, Any]", self)))

    def __or__(self, other: SelectorLike) -> Or:
        return Or(Truth(cast("AdRef[Any, Any]", self)), as_selector(other))

    def __ror__(self, other: SelectorLike) -> Or:
        return Or(as_selector(other), Truth(cast("AdRef[Any, Any]", self)))

    def __invert__(self) -> Not:
        return ~Truth(cast("AdRef[Any, Any]", self))


class Ref(TruthOperators, BaseRef):
    """A ref with every predicate. `analyze` checks the predicate against the column's kind."""

    def __lt__(self, other: Value | AdRef[Any, Any]) -> Compare:
        return self._comparison(Op.LT, other)

    def __le__(self, other: Value | AdRef[Any, Any]) -> Compare:
        return self._comparison(Op.LE, other)

    def __gt__(self, other: Value | AdRef[Any, Any]) -> Compare:
        return self._comparison(Op.GT, other)

    def __ge__(self, other: Value | AdRef[Any, Any]) -> Compare:
        return self._comparison(Op.GE, other)

    def is_in(self, values: Iterable[Value]) -> IsIn:
        """The value is one of `values`."""
        return IsIn.of(self, values)

    def is_between(
        self, lower: Value, upper: Value, closed: Closed = "both"
    ) -> Between:
        """The value is from `lower` to `upper`, as `narwhals.Expr.is_between`."""
        return Between(self, lower, upper, closed)

    def has_any(self, values: Iterable[str]) -> Members:
        """A member of the multi-valued value is one of `values`."""
        return Members.of(self, "any", values)

    def has_all(self, values: Iterable[str]) -> Members:
        """Each of `values` is a member of the multi-valued value."""
        return Members.of(self, "all", values)

    # Last in the class: the name `str` hides the builtin in the rest of the body.
    @property
    def str(self) -> StrNamespace:
        """The string predicates: `starts_with`, `ends_with`, and `contains`."""
        return StrNamespace(self)


A: AdAcc[Ref] = AdAcc(ref_class=Ref)


# --- the analysis ---------------------------------------------------------------------

# The predicates of each kind, for the messages of `analyze`.
_TAKES = {
    Kind.TEXT: "==, !=, is_in, str.starts_with, str.ends_with, and str.contains",
    Kind.MULTI_VALUE: "has_any and has_all",
    Kind.NUMBER: "==, !=, <, <=, >, >=, is_between, and is_in",
    Kind.BOOL: "the ref itself, as in A.obs['is_primary_data'] & ...",
}


@dataclass(frozen=True)
class Analysis:
    """The columns that a selector reads, by their names in the table of `evaluate`.

    The index is `INDEX`. `text_columns` are the columns that a string predicate
    reads (`StrMatch` and `Members`). Narwhals on pyarrow has no string kernels for
    a dictionary array, so `evaluate` decodes these columns first.
    """

    columns: frozenset[str]
    text_columns: frozenset[str]


def _name(ref: AdRef[Any, Any]) -> str:
    """The name of the column of `ref` in the table of `evaluate`."""
    return INDEX if ref.idx is None else str(ref.idx)


def analyze(
    selector: SelectorLike, axis: Axis, kinds: Mapping[str | None, Kind]
) -> Analysis:
    """Check `selector` and give the columns that it reads.

    `axis` is `"obs"` or `"var"`, and each ref must be on it. `kinds` gives the kind
    of each column that the selector can read, and the key `None` gives the kind of
    the index. A column that `kinds` does not name raises `ValueError`. These raise
    `TypeError`:

    - a value that is not a selector, such as a dict
    - a ref into `X`, a layer, `obsm`, `varm`, `obsp`, or `varp`
    - a ref on the other axis
    - a predicate that the kind of its column does not take (see the module docstring),
      or a literal of another type, such as a str for a number
    - a comparison of a ref with a ref
    - `None` as a literal: `is_null()` tests for a null
    """
    columns: set[str] = set()
    text: set[str] = set()

    def column(ref: AdRef[Any, Any]) -> Kind:
        acc = ref.acc
        if not isinstance(acc, MetaAcc):
            raise TypeError(
                f"{ref!r}: a selector reads the columns of obs and var only, not "
                "X, layers, obsm, varm, obsp, or varp"
            )
        if acc.dim != axis:
            raise TypeError(f"{ref!r} is a column of {acc.dim}, not of {axis}")
        if ref.idx not in kinds:
            what = "index" if ref.idx is None else f"column {ref.idx!r}"
            raise ValueError(f"{axis} has no {what} that a selector reads")
        columns.add(_name(ref))
        return kinds[ref.idx]

    def refuse(ref: AdRef[Any, Any], kind: Kind, what: str) -> NoReturn:
        raise TypeError(
            f"{ref!r} is a {kind.value} column, which takes {_TAKES[kind]}, not {what}"
        )

    def literals(ref: AdRef[Any, Any], kind: Kind, values: Iterable[object]) -> None:
        for value in values:
            if value is None:
                raise TypeError(f"{ref!r}: None is not a value; use is_null()")
            if isinstance(value, AdRef):
                raise TypeError(
                    f"{ref!r} is compared with the ref {value!r}; a selector "
                    "compares a column with literal values"
                )
            text_ok = kind is Kind.TEXT and isinstance(value, str)
            number_ok = kind is Kind.NUMBER and isinstance(value, int | float)
            if isinstance(value, bool) or not (text_ok or number_ok):
                refuse(ref, kind, f"the {type(value).__name__} {value!r}")

    def walk(node: Selector) -> None:
        match node:
            case Compare(ref, op, value):
                kind = column(ref)
                if kind is not Kind.NUMBER and not (
                    kind is Kind.TEXT and op in (Op.EQ, Op.NE)
                ):
                    refuse(ref, kind, op.value)
                literals(ref, kind, [value])
            case IsIn(ref, values):
                kind = column(ref)
                if kind not in (Kind.TEXT, Kind.NUMBER):
                    refuse(ref, kind, "is_in")
                literals(ref, kind, values)
            case Between(ref, lower, upper, _):
                kind = column(ref)
                if kind is not Kind.NUMBER:
                    refuse(ref, kind, "is_between")
                literals(ref, kind, [lower, upper])
            case StrMatch(ref, op, _):
                if (kind := column(ref)) is not Kind.TEXT:
                    refuse(ref, kind, f"str.{op.value}")
                text.add(_name(ref))
            case Members(ref, has, _):
                if (kind := column(ref)) is not Kind.MULTI_VALUE:
                    refuse(ref, kind, f"has_{has}")
                text.add(_name(ref))
            case IsNull(ref):
                column(ref)
            case Truth(ref):
                if (kind := column(ref)) is not Kind.BOOL:
                    refuse(ref, kind, "its truth value")
            case And(left, right) | Or(left, right):
                walk(left)
                walk(right)
            case Not(operand):
                walk(operand)
            case _:
                assert_never(node)

    walk(as_selector(selector))
    return Analysis(frozenset(columns), frozenset(text))


# --- the compiled expression ----------------------------------------------------------

# RE2 takes a backslash before a punctuation character as that character.
_RE2_SPECIAL = re.compile(r"([\\.+*?()|\[\]{}^$])")

_OPERATORS: dict[Op, Callable[[nw.Expr, Value], nw.Expr]] = {
    Op.EQ: lambda column, value: column == value,
    Op.NE: lambda column, value: column != value,
    Op.LT: lambda column, value: column < value,
    Op.LE: lambda column, value: column <= value,
    Op.GT: lambda column, value: column > value,
    Op.GE: lambda column, value: column >= value,
}


def re2_escape(text: str) -> str:
    """`text` as a literal in a regular expression of RE2 or of Python's `re`."""
    return _RE2_SPECIAL.sub(r"\\\1", text)


def members_pattern(values: Iterable[str], sep: str) -> str:
    """A regular expression that finds one of `values` as a member of a joined value.

    `sep` joins the members of a value. The pattern takes any space around a member
    and around `sep`.
    """
    joint = re2_escape(sep.strip())
    either = "|".join(re2_escape(v) for v in values)
    return rf"(?:^|{joint})\s*(?:{either})\s*(?:{joint}|$)"


def compile(selector: SelectorLike, *, sep: str, catalog: bool = False) -> nw.Expr:
    """The Narwhals expression of a selector that `analyze` accepted.

    Each node gives one public Narwhals call. `has_any` gives `str.contains` with
    `members_pattern`, and `has_all` gives one such call for each value, joined by
    `&`. `sep` is the separator of the multi-valued columns.

    With `catalog`, `is_null` gives a null, which is unknown: the expression then
    evaluates on tables where a null stands for an unknown value, such as the value
    sets of a catalog. With Kleene logic, the other nodes still decide where they
    can.
    """

    def expr(node: Selector) -> nw.Expr:
        match node:
            case Compare(ref, op, value):
                if isinstance(value, AdRef) or value is None:
                    raise TypeError(f"analyze refuses {node!r}")
                return _OPERATORS[op](nw.col(_name(ref)), value)
            case IsIn(ref, values):
                return nw.col(_name(ref)).is_in(list(values))
            case Between(ref, lower, upper, closed):
                return nw.col(_name(ref)).is_between(lower, upper, closed=closed)
            case StrMatch(ref, op, text):
                strings = nw.col(_name(ref)).str
                if op is StrOp.STARTS_WITH:
                    return strings.starts_with(text)
                if op is StrOp.ENDS_WITH:
                    return strings.ends_with(text)
                return strings.contains(text, literal=True)
            case Members(ref, has, values):
                groups: list[Iterable[str]] = (
                    [values] if has == "any" else [[v] for v in values]
                )
                terms = [
                    nw.col(_name(ref)).str.contains(members_pattern(g, sep))
                    for g in groups
                ]
                return reduce(operator.and_, terms)
            case IsNull(ref):
                return (
                    nw.lit(None, nw.Boolean)
                    if catalog
                    else nw.col(_name(ref)).is_null()
                )
            case Truth(ref):
                return nw.col(_name(ref))
            case And(left, right):
                return expr(left) & expr(right)
            case Or(left, right):
                return expr(left) | expr(right)
            case Not(operand):
                return ~expr(operand)
            case _:
                assert_never(node)

    return expr(as_selector(selector))


def evaluate(
    table: Any,  # noqa: ANN401  # a pyarrow table; pyarrow has no types
    expr: nw.Expr,
    analysis: Analysis,
) -> tuple[np.ndarray, np.ndarray]:
    """`expr` for each row of the pyarrow `table`: its value, and True where it is valid.

    Both are NumPy boolean arrays. A null gives False in the values and in the
    validity. The function decodes the dictionary columns of `analysis.text_columns`
    first. A result that is not boolean raises `TypeError`.
    """
    for name in analysis.text_columns:
        if name in table.column_names:
            column = table[name]
            if pa.types.is_dictionary(column.type):
                index = table.column_names.index(name)
                table = table.set_column(
                    index, name, column.cast(column.type.value_type)
                )
    frame = nw.from_native(table, eager_only=True)
    # `with_columns` gives one value for each row, also for an expression without a
    # column, such as `nw.lit(None)`.
    result = frame.with_columns(expr.alias(KEEP))[KEEP].to_native()
    if result.type != pa.bool_():
        raise TypeError(f"the selector gives {result.type}, not bool")
    values = np.asarray(result.fill_null(False), dtype=bool)
    valid = np.asarray(result.is_valid(), dtype=bool)
    return values, valid
