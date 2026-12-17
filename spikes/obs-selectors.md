# Spike: selectors on `anndata.acc` refs, compiled to Narwhals

This file records the spike on the branch `spike/obs-selectors`. The branch is exploratory and is
not intended to merge. No decision in it is final. The draft pull request gives the summary, and
this file holds the details.

The spike asks one question: can the SDK own a small selector tree whose leaves are `anndata.acc`
refs, and give the evaluation to Narwhals through its public API only? #70 made a plain Narwhals
expression the whole filter interface. Its plan walked private nodes of Narwhals to find the
columns of a filter, and a gap in that walk gave an unknown plan. #59 proposed typed columns on
`anndata.acc` accessors. This branch keeps the reads, the catalog test, and the typed layer of #70,
and replaces the Narwhals expression with a selector:

```python
from census2_sdk import A

lung = (A.obs["tissue"] == "lung") & A.obs["nnz"].is_between(500, 5000)
adata = census.get_anndata("homo_sapiens", lung)
```

The short answer is yes. The selector compiles to Narwhals with one public call for each operator.
The SDK knows the columns of each selector before it opens a store, without a fail-safe path. The
ref class passes the accessor tests of anndata 0.13.5 and the scanpy tests that use `anndata.acc`,
with the same results as anndata's own ref class (section 5). The cost is about 350 more code lines
than #70's plan module (section 6).

## 1. Three layers over one schema

- **The schema** (`census2_sdk.store_format`). `Obs` is a generic class with one annotation for
  each `obs` column, in store order. Each annotation is a type parameter that names the kind of the
  column. `OBS_COLUMNS`, `KINDS`, and `MULTIVALUED` follow from it, and the writer imports them.
- **The core** (`census2_sdk.selectors`) is untyped and complete. It holds the refs, the nodes,
  `analyze`, `compile`, and `evaluate`, and it imports nothing from `census2_sdk`. The caller gives
  the kind of each column: `census2_sdk.OBS_KINDS` comes from the schema, and `get_var` takes the
  kinds of `var` from its dtypes. Every capability of the SDK works with the untyped refs of `A`.
- **The typed layer** (`census2_sdk.acc`) is optional. `acc.obs.tissue` is a typed ref that has
  only the predicates of its kind, and each typed method builds the node of the untyped method.
  `import census2_sdk` does not load this module.

```python
from census2_sdk import A
from census2_sdk.acc import obs

untyped = A.obs["tissue"].is_in(["lung", "liver"]) & A.obs["is_primary_data"]
typed = obs.tissue.is_in(["lung", "liver"]) & obs.is_primary_data
assert typed == untyped  # the same selector tree
```

## 2. The selector

**Refs.** `A` is `anndata.acc.AdAcc(ref_class=Ref)`. `Ref` subclasses `anndata.acc.AdRef` and adds
the predicate methods. Thus `A.obs["tissue"]` is an anndata ref, with anndata's `repr`, `resolve`,
JSON form, and structural equality. A selector reads the columns and the index of `obs` and `var`.

**Nodes.** A selector is a tree of frozen dataclasses: `Compare`, `IsIn`, `Between`, `StrMatch`,
`Members`, `IsNull`, `Truth`, `And`, `Or`, and `Not`. A field holds a ref, a literal of a JSON type,
a tuple of literals, or an enum value. No node holds a Narwhals expression.

**Predicates by kind:**

| Kind | Predicates |
|---|---|
| text | `==`, `!=`, `is_in`, `str.starts_with`, `str.ends_with`, `str.contains` |
| multi-valued | `has_any`, `has_all` |
| number | `==`, `!=`, `<`, `<=`, `>`, `>=`, `is_between`, `is_in` |
| bool | the ref itself |
| every kind | `is_null`, `is_not_null` |

`&`, `|`, and `~` combine selectors. `str.contains` finds a substring and takes no regular
expression.

**`analyze`** checks a selector against the kinds before the SDK opens a store. It raises
`TypeError` for a predicate that the kind of its column does not take, a literal of another type, a
ref into `X`, a layer, `obsm`, `varm`, `obsp`, or `varp`, a ref on the other axis, a comparison of
two refs, and `None` as a literal. It raises `ValueError` for a column without a kind. It gives the
columns that the selector reads, and the text columns that a string predicate reads.

**`compile`** gives a `narwhals.Expr` with one public Narwhals call for each node. `has_any` and
`has_all` give `str.contains` with an anchored pattern of the members, which RE2 and Python's `re`
both read. Narwhals owns the semantics, so nulls follow its three-valued logic, as in #70. Both
`analyze` and `compile` cover the nodes with an exhaustive `match` and `assert_never`, so mypy finds
a node that one of them does not handle.

**`==` on a ref** always gives a `Compare` node, as a column of SQLAlchemy does. Python asks for the
truth of `==` in some places, such as a dict lookup, `in`, and a set. `Compare.__bool__` then gives
anndata's ref equality when the other side is a ref or a string that names one, such as
`"obs.tissue"`. For a literal, it raises `TypeError`, so `(A.obs["tissue"] == "lung") and ...` fails.
Every other node raises `TypeError` in `__bool__`. A ref ignores its `ref_class` in `==` and in
`hash`, so a ref of `A` equals the `anndata.acc.A` ref of the same column.

This choice has one ambiguity. In a selector, `A.obs["tissue"] == "obs.tissue"` compares the column
with the literal `"obs.tissue"`. In a bool context, the same expression is ref equality, and it is
true. The tests record both.

## 3. The SDK

- `get_anndata`, `get_obs`, and `count_cells` take an obs selector, or None for every cell. The
  mapping filter of `main` and `count_cells(primary_only=...)` are gone. `A.obs["is_primary_data"]`
  is the selector for primary cells.
- `get_var` takes `var_filter`, a selector on the `var` columns. `A.var.index` is the `feature_id`.
  `get_anndata` keeps `var_ids`, so a caller selects genes with `get_var` and passes their
  `feature_id`s.
- `get_anndata` takes `column_names`, and the result holds only the named `obs` columns.
- `column_names` and `var_ids` take strings. Refs appear only in selectors.
- `uns["census2"]` holds the count of stores opened and the count of them that the catalog proved
  whole.

**The plan** of an obs selector is its analysis and two compiled expressions: one for the cells of a
store, and one for the catalog test. The catalog compile makes `is_null` and `is_not_null` a null
literal, which is unknown, because the value sets of a catalog row hold no null. With Kleene logic,
the other terms of the selector still decide where they can.

**The catalog test and the reads** come from #70 unchanged in their logic. For each catalog row, the
SDK makes a table of every combination of the row's value sets for the selector columns, and
Narwhals evaluates the catalog compile on it. A row where every combination is false is excluded.
A row where every combination is true, with no unknown column, is whole: its store reads no selector
column. Round 1 of a store read reads only the selector columns, a categorical column as its codes,
and a store that keeps no cell reads no `X`.

**The callers** of the SDK use selectors: the validation harness adapter translates a conjunction
of equality and membership clauses into a selector, and the bench driver and the Census 1
comparison build selectors from `A`.

## 4. The typed layer

- mypy and an editor know the columns and their kinds. A column that the schema does not name is an
  attribute error, and `obs.nnz >= "x"` is an operator error.
- A categorical column takes `==`, `!=`, `is_in`, and `.str`. A numeric column takes the
  comparisons, `is_between`, and `is_in`. A boolean column takes `&`, `|`, and `~`.
- A multi-valued column, such as `disease`, takes `has_any` and `has_all`. `==` with a literal
  raises `TypeError`, and mypy reports it with the error code `deprecated`.
- Each typed ref class subclasses `BaseRef` of the core, not `Ref`, so it does not inherit the
  predicates of other kinds. `acc.py` uses only public names of `selectors.py`: `BaseRef`, which
  holds `==`, `!=`, `hash`, and `_comparison` for the operators of a subclass; `TruthOperators`,
  which gives `&`, `|`, and `~` to a boolean ref; and the node classes. A typed layer of another
  schema can use the same names.

mypy checks the typed layer through `# type: ignore[...]` lines in `tests/test_acc.py`. Strict mode
reports an ignore that is not used, so each line proves its error. Two limits of mypy apply:

- `obs.tissue == 5` is not an error at the comparison. mypy falls back to `==` of the literal, and
  the result type is `bool`. The error appears where the result goes, such as an argument of
  `get_anndata`.
- `obs.disease == "obs.disease"` is reported as `deprecated`, although at run time it is ref
  equality in a bool context.

## 5. The ref class with anndata and scanpy

The ref class must work wherever anndata and scanpy take an `AdRef`. The check replaced
`anndata.acc.A` with `AdAcc(ref_class=census2_sdk.selectors.Ref)` before the tests imported it, and
ran the same tests with anndata's own `A` as the baseline.

**anndata 0.13.5**, `tests/accessors/test_accessors.py` and `test_get.py`, Python 3.12:

| Run | Passed | Skipped | xfailed | Errors |
|---|---:|---:|---:|---:|
| anndata's `A` | 319 | 4 | 1 | 52 |
| this branch's `A` | 319 | 4 | 1 | 52 |

The two runs give the same list of tests in each outcome. Each of the 52 errors is a GPU
parameter of `test_get_values` that needs `cupy`, which the environment does not have. A sanity
test confirmed that the test modules built refs of the selector class. The suite compares refs with
`==` in `assert`, tests `ad_ref in {A.obs.index, A.var.index}`, round-trips `repr` through `eval`
and the JSON form through `from_json`, and matches refs with `case AdRef(acc, idx)`. Each of these
passes through `Compare.__bool__` or the inherited behavior of `AdRef`.

**scanpy main** (commit `c1210a1`, 2026-12-15), the 30 test modules that use `anndata.acc` refs,
Python 3.13, anndata 0.13.5. The install came from a shallow clone without tags, so hatch-vcs took
the version `1.14.0.dev0` from the environment:

| Run | Passed | Failed | Skipped | xfailed |
|---|---:|---:|---:|---:|
| anndata's `A` | 2,157 | 1 | 1,257 | 29 |
| this branch's `A` | 2,157 | 1 | 1,257 | 29 |

The one failure in both runs is `test_out_single_wrong_kind`, which needs anndata 0.14. Most skips
are optional dependencies that the environment does not have: `dask` (810), `jax` (227), `igraph`
(65), and the scanpy 2 preview extras (61), which need anndata 0.14. The SDK pins anndata below
0.14, so these tests do not yet cover the scanpy 2 preview path.

A reading of `scanpy/get/_use.py`, `scanpy/get/_types.py`, and `scanpy/plotting/_v2/_api.py` found
no comparison of a ref with a literal in a bool context. scanpy checks refs with `isinstance`, reads
`ref.acc` and `ref.idx`, indexes `adata[ref]`, and resolves strings with `A.resolve`. The plotting
API of scanpy 2 uses the `A` of hv-anndata, which this check does not replace.

## 6. Measures

**Setting.** One laptop (Apple M1 Pro, macOS), Python 3.12.16, pyarrow 26.0.1, anndata 0.13.5, zarr
3.4.2, and pandas 3.1.2. This branch uses Narwhals 2.31.0, and #70 uses Narwhals 2.30.0. The
measures run locally; they do not repeat the in-region measures of #70.

**The arms.**

- `main` (`3580702`), with the mapping filter, for the queries that a mapping can express.
- #70 (`spike/obs-narwhals`), with its typed columns.
- This branch, with the typed selector and with the same selector from `A.obs[...]`.

**Correctness.** The 29 named queries of #70's filter bench ran on a local corpus of 16 test stores
with every `obs` column, 30,800 cells, written in the form of the SDK test fixture. Each arm built
its catalog with its own catalog builder. The SHA-256 of the sorted cell keys agrees:

- across #70 and both forms of this branch, on all 29 queries
- with `main` on the 15 queries that a mapping can express

27 of the queries select cells (160 to 30,800), and 2 select none.

**The plan of a selector**, in microseconds, median over the 28 queries that have a filter (range in
brackets). The build is the typed form. #70's analysis walks the expression; this branch's plan is
the analysis and the two compiles.

| Step | #70 | This branch |
|---|---:|---:|
| Build | 4.0 (1.7–9.6) | 1.8 (0.8–5.7) |
| Analysis | 3.7 (2.0–8.4) | 5.3 (4.2–8.9) |
| Compile, cells | | 5.8 (2.6–12.8) |
| Compile, catalog | | 5.8 (2.6–12.8) |
| Build and plan | 7.7 (3.7–16.2) | 19.9 (11.0–41.3) |

The plan costs this branch about 12 µs more for each query. A store read costs milliseconds, so
the difference does not show in a query.

**The catalog test**, median over the 29 queries, of 5 runs each, in milliseconds. The catalog of
103 rows is that of #70's measures. The larger catalogs repeat its rows, as `bench.catalogs`
makes them. Both arms keep the same rows and prove the same rows whole at each size.

| Catalog rows | #70 | This branch |
|---|---:|---:|
| 103 | 3.2 (2.0–10.4) | 3.4 (0.1–11.1) |
| 1,086 | 24.0 (12.0–98.7) | 23.7 (0.1–99.9) |
| 2,060 | 46.0 (22.3–190.2) | 44.1 (0.1–188.4) |

The test is the same Narwhals evaluation on both arms. This branch skips it for no selector, which
gives the minimum of 0.1 ms.

**Code lines** (no blank line, comment, or docstring; all lines in brackets):

| Module | #70 | This branch | #48 |
|---|---:|---:|---:|
| Plan or selector module: `filter_expr.py`, `selectors.py`, #48's `query.py` | 78 (155) | 424 (722) | 430 (672) |
| `obs_read.py` | 166 (264) | 188 (296) | 186 (288) |
| `value_sets.py` | 106 (173) | 101 (170) | 101 (155) |
| Typed layer: `typed_columns.py`, `acc.py` | 132 (256) | 136 (250) | |

`selectors.py` holds the nodes, the refs, the kind checks, and the compile. Narwhals gave #70 the
nodes and the operators for free, so most of the difference is the cost of owning the tree. Over
`main`, `__init__.py` grows by 77 code lines and `catalog.py` loses 40.

The scripts and the raw records of these measures are kept in the spike's scratch storage, outside
the repository.

## 7. Compared with #70

What went away: the walk of private Narwhals nodes, the unknown plan and its fail-safe path, the
list of null-safe operations, and the version risk of a private API. A selector that `analyze`
accepts always has a known plan.

What stayed: the codes-first reads and the two rounds, the catalog test on the value sets with its
cap, the whole stores, the early stop, the narrowed categories, the single schema, the typed layer,
and Narwhals as the evaluator.

What is new: the selector tree, the checks of `analyze` before any read, a `var` selector on
`get_var`, and refs that are `anndata.acc` refs.

What a selector cannot express, and a Narwhals expression can: arithmetic, a comparison of two
columns, an aggregation, and a window. A selector does not yet take them.

## 8. Open questions

- The `==` ambiguity of section 2. The other choice is a method, such as `.eq("lung")`, which keeps
  `==` as anndata's ref equality.
- A serialized form of a selector, for a client in R. The nodes hold JSON values and anndata refs
  have a JSON form, but the branch does not yet define one.
- Whether the typed layer moves to the accessors of anndata when they gain predicates.
- The kinds of `var` come from its dtypes. A schema of `var`, like `Obs`, would fix them.
- String kernels on dictionary arrays in Narwhals on pyarrow. `evaluate` decodes each text column
  that a string predicate reads.
- Evaluation for each row, as in #70: an `obs`-only query on many cells can be slower than `main`,
  which tests each category once.
- The whole-store null edge of #70: a store that the catalog proves whole keeps its null cells.
- The scanpy 2 preview path with anndata 0.14 (section 5).
