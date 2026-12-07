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
import narwhals as nw

census = census2_sdk.open_census(sources=["catalog.parquet"])
lung = nw.col("tissue") == "lung"
adata = census.get_anndata("homo_sapiens", lung & (nw.col("nnz") >= 500))
```

`obs_filter` is any boolean [Narwhals](https://narwhals-dev.github.io/narwhals/) expression on the
`obs` columns, or None for every cell. `census2_sdk.schema` names the columns. The SDK selects a
cell where the expression is true. As in SQL, a comparison with a null gives null, and a cell whose
result is null stays out. Thus `nw.col("tissue") != "lung"` selects no cell whose tissue is null.

The SDK plans the filter before it opens a store:

- The catalog test evaluates the filter on the value sets of each catalog row. It excludes a
  dataset where no cell can match, and it proves a dataset whole where every cell matches. It also
  prunes `|` and `~`.
- From each remaining store, the SDK reads only the filter columns first, a categorical column as
  its codes. A store with no selected cell stops there. A whole store reads no filter column.

The plan reads the nodes of the expression. A filter that the plan cannot fully read, such as one
with `nw.all()` or `is_null`, gives the same result more slowly: the SDK reads every `obs` column,
or it keeps every dataset without the catalog test. A filter column that a store does not hold
raises `ValueError`.

A multi-valued column, such as `disease`, holds its members joined by `" || "`. A filter on one
member uses a string operation on the column, or `has_any` of the typed columns below:

```python
member = r"(?:^|\|\|)\s*flu\s*(?:\|\||$)"
flu = nw.col("disease").cast(nw.String).str.contains(member)
```

The result holds:

- `X`, the counts
- `layers["normalized"]`, with `layers=["normalized"]`: the Census 1 normalized values, which the
  SDK calculates from the counts on read. The SDK does not round them to 15 mantissa bits as
  Census 1 does, so they differ from Census 1 by less than 2^-15 relative.
- `var`, the pinned gene reference for the organism (GENCODE v48 for human, 78,894 rows), or
  the genes that `var_filter` selects
- `obs`, the columns that all selected stores hold, which include `dataset_id` and
  `observation_joinid`, or the columns that `column_names` names
- `obs_names`, `<dataset_id>_<observation_joinid>`. The index has no name, so `write_h5ad` and
  `write_zarr` accept the result.
- `uns["census2"]`, the sources, the releases among them, the count of catalog rows for the
  organism, the count of stores opened, and the count of stores that the catalog proved whole

When no cell matches, `get_anndata` returns None.

### Typed columns (optional)

`census2_sdk.typed_columns` gives a typed column for each `obs` column of the schema. Each operator
builds the same plain Narwhals expression that you can write with `nw.col`, so the two forms mix
freely, and the SDK treats them the same.

```python
from census2_sdk.typed_columns import obs

flu = obs.disease.has_any(["flu"])
adata = census.get_anndata(
    "homo_sapiens", (obs.tissue == "lung") & flu & obs.nnz.between(500, 5000)
)
```

The types let mypy and an editor check a filter before it runs:

- A column that the schema does not name is an attribute error.
- A categorical column takes `==`, `!=`, `isin`, and the string operations of `.str`. A numeric
  column takes comparisons with a number and `between`. A boolean column, such as
  `is_primary_data`, is a plain `nw.col`.
- A multi-valued column, such as `disease`, takes `has_any` and `has_all`, which find a member of
  the joined value. `==`, `!=`, and `isin` on it raise `TypeError`, and mypy reports them with the
  error code `deprecated`.

`obs["name"]` gives `nw.col("name")` for a column that the schema does not name, and `.expr` gives
the `nw.col` of a typed column for the rest of the Narwhals API. mypy does not report `==` of a
column with a value of the wrong type, such as `obs.tissue == 3`, because it accepts the reflected
`int.__eq__`.

The core of the SDK does not import this module, and tests check that rule.

### Select genes and `obs` columns

```python
genes = nw.col("feature_name").is_in(["CD4", "CD8A"])
adata = census.get_anndata(
    "homo_sapiens", lung, var_filter=genes, column_names=["cell_type", "donor_id"]
)
```

`var_filter` is a boolean Narwhals expression on the `var` columns, or None for every gene. The
SDK evaluates it once for each query, on the `var` of the first store that the catalog keeps, so
the stores give the same genes. A filter can read the index of `var` (the `feature_id`s) as the
column `_index`. A filter column that `var` does not hold raises `ValueError` before the SDK reads
a store.

The SDK reads the whole rows of `X` and calculates the normalized layer from all the genes of each
cell. It then keeps the columns of the selected genes. Thus a var filter does not yet make the read
of `X` smaller, and it makes the result smaller.

`column_names` names the `obs` columns of the result, as in `get_obs`. From each store, the SDK
reads only these columns, the filter columns, `dataset_id`, and `observation_joinid`, and also
`assay_ontology_term_id` for the normalized layer.

## Read `obs` only

```python
obs = census.get_obs("homo_sapiens", lung)
obs = census.get_obs("homo_sapiens", lung, column_names=["sex", "donor_id"])
```

`get_obs` returns the `obs` of the selected cells as a DataFrame and reads no `X`. The frame equals
the `obs` of the result of `get_anndata` for the same filter, and the SDK applies the same checks.
When no cell matches, `get_obs` returns None.

`column_names` names the columns of the result, in that order. From each store, the SDK then reads
only these columns, the filter columns, `dataset_id`, and `observation_joinid`. A store without a
named column raises `ValueError`.

## Read `var`

```python
var = census.get_var("homo_sapiens")
var = census.get_var("homo_sapiens", nw.col("feature_name").is_in(["CD4", "CD8A"]))
```

`get_var` returns the `var` of an organism, which is the pinned gene reference as the stores hold
it. The frame is the `var` of a `get_anndata` result, and the SDK reads it from one store. Every
catalog row of the organism must record the gene reference version that the SDK pins. A
`var_filter` selects genes, as in `get_anndata`.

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
n = census.count_cells("homo_sapiens", nw.col("cell_type") == "neutrophil")
n = census.count_cells(
    "homo_sapiens", (nw.col("tissue") == "blood") & nw.col("is_primary_data")
)
```

`count_cells` counts the selected cells from the catalog and opens no store. Each catalog row holds
the cell counts of its store, one for each combination of the counted columns. The SDK evaluates
the filter on these combinations and sums the counts that it selects. A cell matches by the rule of
`get_anndata`, so the count equals the `n_obs` of the result of `get_anndata` when there is one.
A store that holds a null in an indexed column breaks the store format, and the two can differ for
it (see `AGENTS.md`, "The catalog test"). A count joins no matrices, so it does not apply the checks before concatenation. The filter takes the
columns of `catalog.COUNTED`, `dataset_id`, and `is_primary_data`. A filter on another column, or
one whose columns the plan cannot name, raises `ValueError`.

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
- every store with a selected cell has the same genes in `var`; the SDK checks this when it reads
  the stores
- no spatial store together with a non-spatial store
- a `dataset_id` in one source only, checked when the sources open

## Compare with Census 1

`tools/compare_census1.py` runs one query through the SDK and through Census 1 release 2025-11-08.
It compares the cell sets, the gene sets, and the values on the intersection. A store written from a
re-curated dataset version can hold other cells, so a cell-set difference is a finding to record.

```bash
uv run --python 3.12 --with cellxgene-census==1.18.0 --with './census2-sdk[s3]' \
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

The catalog builder in `tools/` imports `census2-dataset-writer` for the summary record: its type,
its location in the store, and the check of its fields. The release builder imports it for the name
of the per-gene nnz file. Thus the tests and mypy need the writer installed. The SDK package itself
does not depend on it. The writer depends on the SDK, which defines the `obs` schema
(`census2_sdk.schema`).

Run both from this directory. `pytest` and `mypy` read their settings from `pyproject.toml` here. The tests write
small stores to a temporary directory and need no network and no credentials. Lint and format with `pipx run ruff check --fix .` and `pipx run ruff format .` from the
repository root. CI runs the unpinned `ruff check` and `ruff format --check` on this directory. See `AGENTS.md` here for the anndata and zarr
behavior that shaped this code.
