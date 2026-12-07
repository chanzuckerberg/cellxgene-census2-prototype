# Spike: Narwhals expressions as the filter, typed columns as an optional layer

This file records the spike on the branch `spike/obs-narwhals`. The branch is exploratory and is
not intended to merge. No decision in it is final. The draft pull request gives the summary, and
this file holds the details.

The spike asks one question: can a plain Narwhals expression be the whole filter interface of the
SDK, so that Census 2 owns no query class and no filter language? The core of this branch takes
any boolean `narwhals.Expr`. A typed layer on top builds the same plain expressions, and the core
does not need it.

The spike follows #48 (`spike/obs-arrow-native`), which used pyarrow compute expressions inside a
typed `Query` class of the SDK. #59, input from an anndata core maintainer, questioned that class
and proposed typed columns on `anndata.acc` accessors. Accessors name a column but have no
predicates yet, so the predicates must come from an expression library. annsel filters an AnnData
with Narwhals expressions. This branch keeps #48's reads and its catalog test, and replaces the
class with Narwhals expressions.

## 1. Two layers over one schema

- **The schema** (`census2_sdk.schema`) is shared ground. `Obs` is a generic class with one
  annotation for each `obs` column, in store order. Each annotation is a type parameter that names
  the kind of the column: `Category`, `MultiValue`, `String`, `Bool`, `Int64`, or `Float64`. The
  module uses the standard library only. `OBS_COLUMNS`, `KINDS`, and `MULTIVALUED` follow from the
  annotations, and the writer imports them. Thus one definition gives the columns of the writer,
  the catalog test, and the typed layer.
- **The core is untyped and complete.** `get_anndata`, `get_obs`, and `count_cells` take any
  boolean Narwhals expression, or None. `get_anndata` and `get_var` take a var filter of the same
  kind. Each capability works for an expression that a user writes by hand with `nw.col`.
- **The typed layer is optional** (`census2_sdk.typed_columns`). `TypedObs` binds the type
  parameters of `Obs` to column classes, and `obs = TypedObs()` gives one typed column for each
  column. Each operator returns a plain `nw.Expr`.

```python
import narwhals as nw
from census2_sdk.typed_columns import obs

hand = (nw.col("tissue") == "lung") & (nw.col("nnz") >= 500)
typed = (obs.tissue == "lung") & (obs.nnz >= 500)
adata = census.get_anndata("homo_sapiens", typed)  # the same cells as `hand`
```

## 2. The core

**The plan** (`census2_sdk.filter_expr.analyze`). The SDK walks the nodes of the expression once
and gives three facts:

- `columns`: the columns that the filter reads.
- `null_safe`: true when each operation gives null for a null input. The list of such operations
  is `NULL_SAFE`: the comparisons, `&`, `|`, `~`, `is_in`, `is_between`, `cast`, the arithmetic
  operators, and three string operations.
- `text_columns`: the columns that a string operation (`str.*`) reads.

**The fail-safe rule.** A gap in the walk costs speed and never correctness. A node kind that the
walk does not know, such as `nw.all()`, a selector, an aggregation, or `over`, gives an unknown
plan: the SDK reads every `obs` column and skips the catalog test. An operation that is not on the
null-safe list, such as `is_null` or `fill_null`, keeps the columns and skips the catalog test.

**The catalog test** (`census2_sdk.value_sets`). For each catalog row, the SDK makes a table of
every combination of the row's value sets for the filter columns. Narwhals evaluates the filter on
all the tables at once. A column without a value set is a null of its schema type.

- A row where every combination gives false is excluded.
- A row where every combination gives true, with no unknown column, is whole: its store reads no
  filter column.
- The test prunes `|` and `~` as it prunes `&`, because it evaluates the filter itself.
- A row whose table would pass `MAX_COMBINATIONS` (100,000) makes its largest sets unknown until
  the table fits. This only removes information, so the row stays, and it is not whole.

The test is sound for a null-safe filter: a cell that matches makes its combination true or null,
never false. #48 needed a separate hint test, its exact hints, and a wrapper for `isin`. This
branch needs none of them. The value-set test alone decides, and Narwhals' `is_in` gives null for a
null.

**The reads** (`census2_sdk.obs_read`, from #48). Round 1 reads only the filter columns of a store,
a categorical column as its codes, and evaluates the filter on a pyarrow table. A store that keeps
no cell stops there and reads no `X`. Round 2 reads the other result columns, and the cell key at
the kept rows only. A categorical result column has only the categories that the kept cells use.

**Nulls.** The SDK follows Narwhals, which follows SQL's three-valued logic. A cell whose result
is null stays out, so `nw.col("tissue") != "lung"` drops a cell whose tissue is null. The tests
check this on a store with null values.

**`count_cells`** evaluates the filter on the cell counts of each catalog row. Each count entry is
one combination of the counted values, so the count is exact, and it equals the `n_obs` of
`get_anndata` for stores that follow the store format (section 6). A filter on a column that the
catalog does not count raises `ValueError`.

**The var filter.** `get_anndata` and `get_var` take `var_filter`. The SDK evaluates it once for
each query, on the `var` of the first store that the catalog keeps, with the same `evaluate`. A
filter reads the var index as `_index`. Each store reads whole rows of `X` and calculates the
normalized layer from them, and then keeps the columns of the selected genes. A var filter does not
yet make the read of `X` smaller.

**`column_names` of `get_anndata`.** Round 2 reads only the named columns, and also the cell key,
`dataset_id`, and `assay_ontology_term_id` for the normalized layer. The result holds the named
columns only.

**Code lines** (no blank line, comment, or docstring):

| Part | This branch | #48 |
|---|---|---|
| Filter modules: `filter_expr.py` (#48: `query.py`), `obs_read.py`, `value_sets.py` | 78 + 166 + 106 = 350 | 430 + 186 + 101 = 717 |
| Filter functions of `__init__.py`: the plan, the two reads, `count_cells`, `_candidates` | 136 | |
| The var filter and `column_names` in `__init__.py` | 33 | |
| `schema.py` | 63 | 71 |
| `typed_columns.py` | 132 | |

Over `main`, `__init__.py` grows by 55 lines and `catalog.py` loses 40 (the mapping canonicalizer
and the hint test).

## 3. The typed layer

`census2_sdk.typed_columns` adds checks before a filter runs:

- mypy and an editor know the columns and their kinds. A column that the schema does not name is
  an attribute error, and `obs.nnz >= "x"` is an operator error.
- A categorical column takes `==`, `!=`, `isin`, and `.str`, which is the string namespace of
  Narwhals on `cast(nw.String)`. A numeric column takes the comparisons and `between`, with the
  `inclusive` words of pandas. A boolean column is a plain `nw.col`.
- A multi-valued column, such as `disease`, takes `has_any` and `has_all`. They match an anchored
  regular expression of the members (`members_pattern`), which RE2 and Python's `re` both read.
  `==`, `!=`, and `isin` raise `TypeError`, and mypy reports them with the error code
  `deprecated`.
- `obs["name"]` gives `nw.col("name")`, and `.expr` gives the `nw.col` of a typed column.

**The seam rules**, and the tests that enforce them:

- `import census2_sdk` leaves `census2_sdk.typed_columns` out of `sys.modules` (a subprocess
  test).
- Every typed operator returns exactly `nw.Expr`.
- No module of the core, and neither `tests/test_filter.py` nor `tests/test_sdk.py`, imports the
  typed layer. The core tests build each filter from `nw.col`.
- `filter_expr.py` is the only module that imports `narwhals._expression_parsing`.
- Each typed filter selects the same cells as its hand-written form, through `get_obs`.

## 4. What the core needs from Narwhals

- **A public way to inspect an expression.** Narwhals has no public API for this yet. Polars has
  `Expr.meta.root_names()`. `analyze` reads the private node chain `Expr._nodes` and
  `narwhals._expression_parsing.ExprKind`, tested on Narwhals 2.30. A change of these nodes gives
  an unknown plan, which the fail-safe rule covers, so the result stays correct and only the speed
  changes. A public `root_names` and a list of the operation names would replace the walk.
- **String kernels on dictionary arrays.** Narwhals on pyarrow has no string kernel for a
  dictionary array, so `evaluate` decodes each text column first. `==` and `is_in` work on the
  codes.
- **A string bound of `is_between` is a column name.** Narwhals reads `is_between("a", "b")` as
  two columns. The walk follows this rule, so it reads those columns.
- **A filter without a column.** `select(nw.lit(True))` gives one row, so `evaluate` uses
  `with_columns`, which gives one value for each row.

## 5. Compared with #48

What went away: the `Query` class, its `repr`, and its operators; the hints and the hint test; the
`exact` flag; the `isin` wrapper for nulls; the organism that each query carried; and the mapping
form of the filter.

What stayed: the codes-first reads and the two rounds, the catalog test on the value sets with its
cap, the whole stores, the early stop, the narrowed categories, the single schema in the SDK, and
the RE2 pattern of the multi-valued columns.

## 6. Open questions

- A public Narwhals API to inspect an expression (section 4).
- Whether to decode text columns, or to ask for string kernels on dictionary arrays.
- The whole-store null edge: a store that the catalog proves whole keeps its null cells, because
  the proof relies on the store format's rule that an indexed column holds no null. For such a
  store, `count_cells` counts fewer cells than `get_anndata` gives.
- A filter with an aggregation or a window, such as `nw.col("nnz") > nw.col("nnz").mean()` or
  `over`, gets the unknown plan, and the SDK evaluates it on each store alone. Its cells can differ
  from the same filter on the concatenation of the stores. The core does not yet refuse such a
  filter.
- A regular expression or a list column for the multi-valued `disease` columns.
- Evaluation for each row. On `obs`-only queries, this branch is up to 0.2 s slower than `main`,
  which tests each category once (section 7). For a filter on one categorical column, the SDK
  could evaluate the filter on the categories and take the result by code, with no rewrite of
  the expression. A filter on several columns would need the distinct combinations of codes.
- The scverse accessors as a later base for the typed layer.
- A serialized form of a filter, for a client in R.
- A filter on the values of `X`, as annsel's `x=`. It waits for the discussion of a CSC copy of
  `X` next to the CSR: with a row-major `X`, a test of one gene reads the whole matrix.
- A hardening follow-up: the same cells as an in-memory Narwhals filter (`nw.from_native(obs).filter(expr)`) over the
  concatenation of every store. The core tests check this on the test stores. A check on the
  corpus would state the equivalence of "narrow in Census, refine locally with the same
  expression" directly.

## 7. Measures

**Setting.**

- One m6in.4xlarge in us-west-2.
- The 103 datasets of #48, from stores in the current format, with 13,316,710 cells. `main`'s
  catalog builder and this branch's give equal catalogs, so one catalog serves every arm.
- Each figure is the median of 3 runs, with 8 workers and a new process for each run. The arms are
  interleaved, and their order rotates in each repeat.
- Python 3.13, pyarrow 26.0.1, Narwhals 2.30.0, anndata 0.13.5, and zarr 3.4.2.

**The arms.**

- `main`, with the mapping filter.
- This branch, with the Narwhals filter.
- #48, with its mapping form. It reads the current stores unchanged.
- This branch with the plan off: the unknown plan, so no catalog test, and every `obs` column is
  read.

**Correctness.** The SHA-256 of the sorted cell keys agrees:

- across `main`, this branch, and #48, in every repeat of every mapping query (51 groups)
- between plan on and plan off, in every repeat of every compound query (18 groups)

None of the 189 runs failed.

**Table 1. Queries that a mapping can express** (seconds). The catalog keeps the same stores on
every arm. `get_obs` reads no `X`. The requests are those of `main` and of this branch.

| Query | Call | Cells | Stores | `main` | This branch | #48 | Requests |
|---|---|---:|---:|---:|---:|---:|---:|
| Catalog false positive: mesenteric lymph node × megakaryocyte | `get_anndata` | 0 | 4 | 2.00 | 0.31 | 0.25 | 211 → 28 |
| Catalog false positive: 10x 3' v3 × mesenteric lymph node | `get_anndata` | 0 | 6 | 1.83 | 0.31 | 0.30 | 244 → 36 |
| Catalog false positive: liver × mesothelial cell | `get_anndata` | 111 | 4 | 4.00 | 3.65 | 3.54 | 1,091 → 1,023 |
| COVID-19 neutrophils (`has_any`) | `get_anndata` | 1,258 | 6 | 2.77 | 2.42 | 2.41 | 1,027 → 1,027 |
| One dataset | `get_obs` | 3,799 | 1 | 0.19 | 0.20 | 0.19 | 8 → 8 |
| `tissue_general` pancreas | `get_obs` | 12,815 | 3 | 0.31 | 0.33 | 0.33 | 27 → 26 |
| Neutrophils | `get_obs` | 35,795 | 14 | 0.98 | 1.05 | 1.01 | 136 → 136 |
| 10x 3' v1 | `get_obs` | 85,549 | 6 | 0.66 | 0.73 | 0.70 | 59 → 59 |
| Crohn disease (`has_any`) | `get_obs` | 171,271 | 5 | 0.68 | 0.88 | 0.83 | 46 → 46 |
| Lung macrophages (`isin` × `isin`) | `get_obs` | 311,063 | 5 | 0.98 | 1.16 | 1.15 | 55 → 55 |
| Macrophages | `get_obs` | 322,590 | 24 | 1.88 | 1.96 | 1.97 | 222 → 222 |
| Liver | `get_obs` | 397,528 | 12 | 1.26 | 1.29 | 1.38 | 118 → 116 |
| CD4 T cells | `get_obs` | 443,561 | 12 | 1.51 | 1.54 | 1.61 | 112 → 112 |
| Liver | `get_anndata` | 397,528 | 12 | 15.35 | 14.97 | 14.92 | 2,873 → 2,873 |
| CD4 T cells | `get_anndata` | 443,561 | 12 | 28.73 | 28.65 | 28.42 | 2,676 → 2,676 |

- **Few cells: the early stop gains most.** A store that keeps no cell reads only the codes of the
  filter columns. On the first false positive, this branch makes 28 requests and `main` 211, and it
  uses 0.30 s of CPU against 1.12 s.
- **Many cells: `X` decides.** The two large `get_anndata` queries are within 3% on all arms.
- **`obs` only: this branch is 0.03–0.20 s slower than `main` on medium queries,** with the same
  requests. #48 is as slow. A profile puts the difference in the evaluation of the filter for each
  row: `is_in` and `str.contains` over 2.0–2.2 million candidate rows. `main`'s mask tests each
  category once and looks the result up by code, which costs almost nothing. Narwhals itself adds
  about 0.3 ms for each store (see below).

**Table 2. Queries that a mapping cannot express** (this branch, plan on → plan off).

| Query | Call | Cells | Stores opened | Seconds | Requests |
|---|---|---:|---:|---:|---:|
| Neutrophils `\|` pancreas (two columns) | `get_anndata` | 48,610 | 17 → 103 | 10.78 → 17.18 | 4,473 → 7,767 |
| `~sex.isin([...]) & ~is_primary_data` | `get_anndata` | 65,509 | 7 → 103 | 3.68 → 11.44 | 1,126 → 4,862 |
| Lung by `tissue` `\|` `tissue_general`, `&` not macrophages | `get_obs` | 1,885,447 | 17 → 103 | 4.50 → 11.71 | 178 → 3,985 |
| `nnz.between(2000, 3000)` `&` blood | `get_obs` | 655,430 | 15 → 103 | 2.22 → 9.15 | 174 → 3,982 |
| `tissue.str.starts_with("upper lobe")` `&` primary | `get_obs` | 0 | 0 → 103 | 0.01 → 7.79 | 0 → 3,947 |
| `nnz.between(8000, 8100)` only | `get_anndata` | 17,003 | 103 → 103 | 38.59 → 38.90 | 19,359 → 21,313 |

- The plan opens 7–17 of the 103 stores for a filter with labels, and it reads only the filter
  columns of each store. The time falls by a factor of 1.6 to 4.
- The `starts_with` filter keeps no store on these 103 datasets. Its one "upper lobe" dataset has no
  primary cell. On the 1,086 human rows of the full catalog, it keeps 6 stores, 3 of them whole.
- The catalog holds no numeric value, so a filter on `nnz` alone opens every store.

**Narwhals against direct pyarrow**, on the filter tables of the 5 median-size stores (31,468–39,766
cells), median of 50 runs:

| Filter | Narwhals ms | pyarrow ms |
|---|---:|---:|
| `==` | 0.58 | 0.31 |
| `isin` | 0.73 | 0.47 |
| numeric comparison | 0.67 | 0.35 |
| negation | 0.85 | 0.52 |
| `has_any` | 2.60 | 2.32 |

Narwhals adds about 0.3 ms for each call, which is about 7 ms over the 24 stores of the macrophage
query.

**The catalog test**, median over the 29 named queries, of 5 runs each:

| Catalog rows | Median ms | Range ms |
|---|---:|---:|
| 103 | 5.5 | 2.9–16.5 |
| 1,086 (the human rows of the full catalog) | 36 | 17.8–91.5 |
| 2,060 (the 103, 20 times) | 67 | 32.8–284 |

**The tools** are in `census2-sdk/tools/bench`:

- `filters.py` holds the named queries of #48, as Narwhals expressions, and a mapping form for
  `main` where a mapping can express the query. The tag `compound` marks the queries that a mapping
  cannot express.
- `python -m bench.run <catalog> --shape query --query <name>` runs one named query in a new
  process. `--api mapping` gives the mapping to an SDK that takes one, such as `main`'s. `--mode`
  chooses `get_anndata` or `get_obs`. `--plan off` replaces the plan with the unknown plan. The
  record holds the CPU time and a SHA-256 of the sorted cell keys, so that two arms can show the
  same cells.
- `python -m bench.micro evaluate` times Narwhals against a direct pyarrow form of the same filter
  on the same filter tables. `python -m bench.micro catalog-test <catalog>` times the catalog test
  of each named query.

The records are kept in the spike's scratch storage, outside the repository.
