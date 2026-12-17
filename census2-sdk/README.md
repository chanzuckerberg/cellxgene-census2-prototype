# census2-sdk

Query Census 2 stores through a catalog and return one AnnData.

The SDK runs one query end to end over the stores that `census2-dataset-writer` writes. The
catalog excludes the datasets that cannot match. The SDK opens the remaining stores, reads the
selected cells, and concatenates them by gene position. The result is one AnnData. The SDK does
not yet have the per-chunk index or private sources.

## Install

```bash
pip install ./census2-sdk          # local catalog over local stores
pip install './census2-sdk[s3]'    # also read stores and catalogs on S3
```

The SDK defines the store format in `census2_sdk.store_format`, and `census2-dataset-writer` depends
on the SDK for it. The SDK package needs no other package of this repository. The tools and the
tests of the SDK import the writer (see "Develop").

zarr ships no S3 client. The `s3` extra adds `obstore`, and the SDK uses it only for a remote URI.

## Build the catalog

The catalog is a Parquet table with one row for each store. The Census 2 team publishes it, and the
SDK only reads it. `tools/build_catalog.py` is the prototype stand-in for the catalog builder.
It reads a prefix that holds `<dataset_version_id>.zarr` stores. It reads no receipt.

```bash
eval "$(aws configure export-credentials --profile <profile> --format env)"
python census2-sdk/tools/build_catalog.py s3://bucket/prefix/ catalog.parquet
```

Each row holds the identity of the dataset, the organism, the spatial flag, `n_obs`, and the
`gene_reference_version`. It also holds the distinct values of the 18 indexed columns of design 2.2.
Each store's summary record, in the attributes of its root group, gives `dataset_id`,
`dataset_version_id`, and `gene_reference_version`. The `census2-dataset-writer` README describes
the record. The builder reads the other fields from the store's `obs` and `uns`. It refuses a store
that has no summary record.

Each row also holds the cell counts of its store, in the `cell_counts` column. The column has one
entry for each combination of the counted values, with the number of cells in `n_cells`. The counted
values are assay, cell type, disease, sex, tissue, and `tissue_general` (each as the label and the
ontology term), and `is_primary_data`. The builder counts in the same pass that reads the values for the catalog row.
For the 1,258 stores written from Census 1 LTS `2025-11-08`, the column holds
117,712 entries, and the catalog is 1,014 KiB.

## Build a release

A release is a directory that pins the live catalog at one point in time (design 3.3).
`tools/build_release.py` is the prototype stand-in for the release builder. It reads the live
catalog one time, the `var` of each store, and the per-gene nnz file next to each store. It reads
no expression data.

```bash
python census2-sdk/tools/build_release.py catalog.parquet releases/ 2026-09-01
```

```text
releases/2026-09-01/
├── catalog.parquet               the live catalog content, unchanged
├── presence/<organism>.zarr      one AnnData-Zarr store for each organism
└── manifest.json                 the last write
```

- `catalog.parquet` is the content that the builder read. The snapshot keeps the `store_uri`
  column, so a release query opens the stores at the same locations.
- Each presence store is an AnnData, and `anndata.read_zarr` opens it. `obs` has one row for each
  store of the organism, with the `dataset_id` as the index and the `dataset_version_id` as a
  column. `var` has one row for each gene, with the `feature_id` as the index. `X` is a dense
  boolean matrix, and a value is True when the dataset measured the gene.
- The `var` of a presence store has two columns. `nnz` is the number of cells with a nonzero count
  of the gene. `n_measured_obs` is the number of cells of the datasets that measured the gene. For
  `nnz`, the builder adds the per-gene nnz files that the ingest task writes next to the stores
  (design 3.4). A store without its file stops the build.
- `manifest.json` pins the snapshot, each file of the presence stores, and the
  `dataset_version_id` of each store. The section "Query a release" lists its fields.

The caller gives the name of the release. The builder writes the manifest last, so a directory with
a manifest is a complete release. Each release is a new directory, and the builder refuses a
directory that exists. A build that stopped leaves a directory without a manifest. Remove that
directory before the next build. The builder writes the directory to the local file system. The
live catalog and the stores can be remote.

A release holds one gene reference version for each organism (design 1.5). The builder refuses a
catalog in which the rows of one organism record two versions, or in which a row records none.
`open_census` applies the same rule to the snapshot of a release.

The builder adds the nnz arrays by position, and a column of `X` is one position in the `var` of
each store. A position names one gene in each store only when the stores hold the same genes in
the same order. Thus the builder compares the ordered gene identifiers of each store with those of
the first store of the organism. It stops at a store that differs. For this check, the builder
reads the index of `var` of each store, which is one string for each gene (78,894 for a human
store).

The builder checks each nnz file before it adds the array. The array must be `int64` with one value
for each gene of `var`. A gene that the dataset did not measure must have zero, and no value can be
above the `n_obs` of the store.

This version of the release builder makes no dictionary file, compares no store with an inventory,
and adds no entry to a release index. The live catalog has no dictionary, and a store has no
inventory.

## Query

```python
import census2_sdk
from census2_sdk import A

census = census2_sdk.open_census(sources=["catalog.parquet"])
lung = A.obs["tissue"] == "lung"
adata = census.get_anndata("homo_sapiens", lung & (A.obs["nnz"] >= 500))
```

`obs_filter` is a selector on the `obs` columns, or None for every cell. `A` is an
[`anndata.acc`](https://anndata.readthedocs.io/) accessor. It gives a ref for each column, such as
`A.obs["tissue"]`, and a ref has the predicates of its kind of column. `&`, `|`, and `~` combine
the predicates. `census2_sdk.store_format.Obs` names the columns and their kinds:

| Kind | Columns | Predicates |
| --- | --- | --- |
| category, string | `tissue`, `cell_type`, `donor_id`, ... | `==`, `!=`, `is_in`, `.str.starts_with`, `.str.ends_with`, `.str.contains` |
| multi-valued | `disease`, `disease_ontology_term_id` | `has_any`, `has_all` |
| number | `nnz`, `raw_sum`, `n_measured_vars`, ... | `==`, `!=`, `<`, `<=`, `>`, `>=`, `is_between`, `is_in` |
| bool | `is_primary_data` | the ref itself, as in `A.obs["is_primary_data"] & lung` |

Every kind also takes `is_null` and `is_not_null`. `.str.contains` finds a substring and takes no
regular expression. A multi-valued column holds its members joined by `" || "`, and `has_any`
and `has_all` find members:

```python
flu = A.obs["disease"].has_any(["influenza", "COVID-19"])
```

The SDK selects a cell where the selector is true. As in SQL, a comparison with a null gives null,
and a cell whose result is null stays out. Thus `A.obs["tissue"] != "lung"` selects no cell whose
tissue is null.

The SDK checks the selector before it opens a store. A column outside the store format, a
predicate that the kind of its column does not take, and a literal of another type, such as a
string for a number, raise. Combine selectors with `&`, `|`, and `~`, because `and`, `or`, and
`not` raise `TypeError`. The SDK then plans the read:

- The catalog test evaluates the selector on the value sets of each catalog row. It excludes a
  dataset where no cell can match, and it proves a dataset whole where every cell matches. It also
  prunes `|` and `~`. A column without a value set, such as `nnz`, is unknown in this test.
- From each remaining store, the SDK reads only the selector columns first, a categorical column as
  its codes. A store with no selected cell stops there. A whole store reads no selector column. A
  selector column that a store does not hold raises `ValueError`.

The SDK compiles a selector to a [Narwhals](https://narwhals-dev.github.io/narwhals/) expression,
and Narwhals evaluates it on pyarrow tables (`census2_sdk.selectors`).

The result holds:

- `X`, the counts
- `layers["normalized"]`, with `layers=["normalized"]`: the Census 1 normalized values, which the
  SDK calculates from the counts on read. The SDK does not round them to 15 mantissa bits as
  Census 1 does, so they differ from Census 1 by less than 2^-15 relative.
- `var`, the pinned gene reference for the organism (GENCODE v48 for human, 78,894 genes). With
  `var_ids`, `var` holds the selected genes only.
- `obs`, the columns that all selected stores hold, which include `dataset_id` and
  `observation_joinid`, or the columns that `column_names` names. A categorical column has only the
  categories that the selected cells use.
- `obs_names`, `<dataset_id>_<observation_joinid>`. The index has no name, so `write_h5ad` and
  `write_zarr` accept the result.
- `uns["census2"]`, the sources, the releases among them, the count of catalog rows for the
  organism, the count of stores opened, and the count of them that the catalog proved whole

`var_ids` selects genes by `feature_id`, which is the index of `get_var`:

```python
adata = census.get_anndata(
    "homo_sapiens", lung, var_ids=["ENSG00000141510", "ENSG00000012048"]
)
```

The result then holds only these genes in `var`, in `X`, and in each layer. The genes are in
reference order, as in `get_var`, and the SDK ignores the order and the duplicates of `var_ids`. A
`feature_id` that the reference does not hold raises `ValueError`. The normalized values of a gene
are the same with and without `var_ids`, because the SDK calculates them from every gene of a cell.

With `var_ids`, the SDK reads the same data from each store as without it. It removes the other
genes of a store before it concatenates the stores. Thus the memory of the result increases with
the number of selected genes.

A selector on the `var` columns selects genes through `get_var` (see "Read `var`"):

```python
genes = census.get_var("homo_sapiens", A.var["feature_name"].is_in(["CD4", "CD8A"]))
adata = census.get_anndata("homo_sapiens", lung, var_ids=genes.index)
```

`column_names` names the `obs` columns of the result, as in `get_obs`. From each store, the SDK
reads only these columns, the selector columns, `dataset_id`, and `observation_joinid`, and also
`assay_ontology_term_id` for the normalized layer.

When no cell matches, `get_anndata` returns an AnnData with zero rows, as Census 1 does. The result
has the `obs` columns with their types, the `var` above, each layer of `layers`, and
`uns["census2"]`. If the catalog excluded every store, the SDK opens no store for cells. The `obs`
columns then come from the store format (`OBS_COLUMNS` of `census2_sdk.store_format`), and the count
of stores opened is 0.

The sources must hold a store of the organism. If they hold none, `get_anndata` and `get_obs` raise
`ValueError`, as `get_var` does. `count_cells` returns 0 for that organism.

### Typed columns (optional)

`census2_sdk.acc` gives a typed ref for each `obs` column of the store format:

```python
from census2_sdk import acc

lung_t_cells = (acc.obs.tissue == "lung") & acc.obs.cell_type.is_in(["T cell"])
adata = census.get_anndata("homo_sapiens", lung_t_cells & (acc.obs.nnz >= 500))
```

A typed ref builds the same selector as the untyped ref of `A`, so the SDK takes it in the same
way. The types add these checks for a type checker such as mypy:

- An editor can complete the column names, and a type checker reports a column that the store
  format does not name.
- Each typed ref has only the predicates of its kind, so `acc.obs.tissue < 5` and
  `acc.obs.disease.is_in([...])` are type errors.
- `==` and `!=` with a literal on a multi-valued column raise `TypeError`, and mypy reports them
  with the error code `deprecated`. Enable that code with `enable_error_code = ["deprecated"]`.
- A comparison with a literal of another type, such as `acc.obs.tissue == 5`, has the type `bool`
  for mypy, because mypy then uses `==` of the literal. Thus mypy reports it where a call takes the
  selector.

`acc.obs["leiden"]` gives the untyped ref `A.obs["leiden"]`. The store format has no schema for
`var` yet, so `A.var` names the `var` columns. The SDK does not import `census2_sdk.acc`, and the
core works without it.

## Read `obs` only

```python
obs = census.get_obs("homo_sapiens", lung)
obs = census.get_obs("homo_sapiens", lung, column_names=["sex", "donor_id"])
```

`get_obs` returns the `obs` of the selected cells as a DataFrame and reads no `X`. The frame equals
the `obs` of the result of `get_anndata` for the same selector, and the SDK applies the same
checks. When no cell matches, `get_obs` returns a frame with zero rows and the same columns.

`column_names` names the columns of the result, in that order. From each store, the SDK then reads
only these columns, the selector columns, `dataset_id`, and `observation_joinid`. A store without a
named column raises `ValueError`.

## Read `var`

```python
var = census.get_var("homo_sapiens")
var = census.get_var("homo_sapiens", A.var["feature_name"].is_in(["CD4", "CD8A"]))
```

`get_var` returns the `var` of an organism, which is the pinned gene reference as the stores hold
it. The frame is the `var` of a `get_anndata` result without `var_ids`, and the SDK reads it from
one store. Every catalog row of the organism must record the gene reference version that the SDK
pins.

`var_filter` is a selector on the `var` columns, or None for every gene. `A.var.index` is the
`feature_id`. The store format has no schema for `var` yet, so the kind of each column follows from
its dtype: a boolean column is a bool column, another numeric column is a number column, and the
other columns and the index are string columns. A column that `var` does not hold raises
`ValueError`.

## Presence matrix

```python
presence = census.get_presence_matrix("homo_sapiens")
```

`get_presence_matrix` returns the genes that each dataset of an organism measured, as a boolean
DataFrame. The index is the `dataset_id` of each store of the organism, and the columns are the
`feature_id`s of `get_var`. `X` cannot show the difference between an unmeasured gene and a
measured value of zero, and this matrix can.

The call opens every store of the organism and reads only the `measured` column of its `var`. It
reads no `obs` and no `X`. The SDK applies the checks of `get_var`, and it checks that each store
holds one `measured` value for each gene of the reference.

## Query a release

A source is a catalog or the manifest of a release. A release is a directory that holds a snapshot
of the catalog, `catalog.parquet`, and a `manifest.json` (design 3.3). The manifest pins the
snapshot by its SHA-256 and lists the `dataset_version_id` of each store.

```python
census = census2_sdk.open_census(
    sources=["releases/2026-09-01/manifest.json", "my_lab_catalog.parquet"]
)
```

The SDK reads `catalog.parquet` from the directory of the manifest, and then queries that snapshot
as it queries a catalog. Thus each call of `Census` and the checks before concatenation are the same
for a release, a catalog, and a mix of the two. A later write to the live catalog does not
change the snapshot. `uns["census2"]["releases"]` maps the name of each release among the sources
to the SHA-256 of its manifest. The SDK refuses two sources that name the same release.

The manifest is UTF-8 JSON with five fields, and `census2_sdk.release` defines them:

| Field | Content |
| --- | --- |
| `version` | `1`, the format of the manifest |
| `release` | the name of the release, which is the name of its directory |
| `gene_reference_version` | the gene reference version of each organism |
| `stores` | one `{"dataset_version_id": ...}` for each store |
| `files` | the SHA-256 of each other file of the release, by its path in the directory |

The manifest pins the identity of each store and not its content. It holds no `writer_version` and
no content digest of a store, because no store and no catalog row records either value. The design
record reserves the format of the manifest, so these fields are the format of version 1.

The SDK compares three parts of the snapshot with the manifest. The parts are the SHA-256 of the
file, the `dataset_version_id` of the rows, and the gene reference version of each organism. The
rows of an organism must record the one version that the manifest gives for it, and the manifest
must name no other organism. A row that records no version fails this comparison.

`open_census` raises `release.ReleaseError`, a `ValueError`, in three cases: a malformed manifest,
an absent snapshot, and a snapshot that differs from the manifest. A source that does not exist
raises `FileNotFoundError`. `open_census` opens no store. A store that does not exist fails the
query that reads it, and the error names the store, the dataset, and the source.

## Count

```python
n = census.count_cells("homo_sapiens", A.obs["cell_type"] == "neutrophil")
n = census.count_cells(
    "homo_sapiens", (A.obs["tissue"] == "blood") & A.obs["is_primary_data"]
)
```

`count_cells` counts the selected cells from the catalog and opens no store. Each catalog row holds
the cell counts of its store, one for each combination of the counted columns and
`is_primary_data`. The SDK evaluates the selector on these combinations and sums the counts that it
selects. A cell matches by the rule of `get_anndata`, so the count equals the `n_obs` of the result
of `get_anndata`. A count joins no matrices, so it does not apply the checks before concatenation.
The selector takes the columns of `catalog.COUNTED`, `dataset_id`, and `is_primary_data`, and a
selector on another column raises `ValueError`.

On the 1,258 stores, the call counts 374,463 human neutrophils, and Census 1 gives the same count.
On a laptop, `open_census` and the first count take about 40 ms together, and a later count takes
15 ms.

The writer projects each store onto the gene reference of its organism. Thus every store of one
organism has the same genes in `var`, in the same order. The SDK takes `var` from the stores and
downloads no reference. A store's `var` also marks the dataset's assayed genes in `measured`, and
the result leaves that column out.

## Checks before concatenation

The SDK applies the checks of design 4.3 to the selected catalog rows and reports the conflicting
values when a check fails:

- one organism, given by the query
- every row records a `gene_reference_version`, and it equals the version the SDK pins for the
  organism
- every opened store has the same genes in `var`; the SDK checks this when it reads the stores
- no spatial store together with a non-spatial store
- a `dataset_id` in one source only, checked when the sources open

## Compare with Census 1

`tools/compare_census1.py` runs one query through the SDK and through Census 1 release 2025-11-08.
It compares the cell sets, the gene sets, and the values on the intersection. A store written from a
re-curated dataset version can hold other cells, so a cell-set difference is a finding to record.

```bash
uv run --python 3.12 --with cellxgene-census==1.18.0 \
    --with ./census2-dataset-writer --with './census2-sdk[s3]' \
    census2-sdk/tools/compare_census1.py --catalog catalog.parquet --dataset-id <dataset_id> \
    --out census2-sdk/tools/results/compare_<dataset_id>.json
```

`--out` writes the figures as JSON. `tools/results/` holds the runs that a pull request cites.

## Validation harness

`tools/harness/` holds the pieces of the validation harness that the SDK's
differential run needs. They are the fixed query corpus, the canonical result form, the
comparator, and the oracle runner that records Census 1's answers.
`tools/harness/README.md` has the pins and the steps. `tools/harness/sdk_adapter.py` is the
SDK's adapter to the harness.

## Develop

```bash
cd census2-sdk
pip install -e ../census2-dataset-writer -e '.[dev,s3]'
pytest
mypy
```

The tools and the tests need the writer, so the command names its directory. The catalog builder in
`tools/` imports the writer to read the summary record of a store and to check its fields, and the
tests write their stores with the writer.

Run both from this directory. `pytest` and `mypy` read their settings from `pyproject.toml` here. The tests write
small stores to a temporary directory and need no network and no credentials. Lint and format with the ruff commands of the root `AGENTS.md`
("Python style"), from the repository root. CI runs `ruff check` and `ruff format --check` on this directory, with the same version range. See `AGENTS.md` here for the anndata and zarr
behavior that shaped this code.
