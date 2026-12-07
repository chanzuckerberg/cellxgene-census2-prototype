# census2-sdk

The SDK skeleton: catalog exclusion, a read of the remaining stores, concatenation by gene position,
one AnnData out. `README.md` covers installing and using it. The module docstring in
`src/census2_sdk/__init__.py` states the result contract.

This file records the sharp edges of the code, and the scaffolding that the writer replaces.

## Prototype scaffolding

- The catalog holds the distinct values of each indexed column as a list of strings. The bitmaps of
  design 2.2 replace the lists when the catalog size matters.
- The catalog holds no numeric ranges. The catalog test treats a numeric column, such as `nnz`, as
  unknown, so a filter on it keeps each dataset that its other columns do not exclude.

## The catalog builder

`tools/build_catalog.py` imports `census2-dataset-writer`, which defines the summary record, reads
it, and checks its fields with `read_summary`. The builder thus shares one definition of the record
with the writer. The writer depends on the SDK, which defines the `obs` schema
(`census2_sdk.schema`). The SDK package does not depend on the writer, so a user of the SDK does not
install it. The SDK's tools, tests, and mypy need the writer, and CI installs both.

## The cell counts

`tools/build_catalog.py` writes the cell counts of each store into its catalog row, in the
`cell_counts` column, and `Census.count_cells` sums them. The catalog stays one file,
and the counts and `n_obs` of a store come from the same build. `catalog.COUNTED` names the counted
columns, and the builder and the SDK both read that tuple. A null is a group of its own, so the
entries of a store add up to its `n_obs`. A null matches no filter, as in `get_anndata`. A store
without a counted column holds a null in that column. For a store without `is_primary_data`, every
entry has `is_primary_data` false. The builder groups on categorical keys, because on object columns
a store of millions of cells takes much longer.

The builder writes the column with pyarrow and the declared type `build_catalog.COUNT_ENTRY`.
Type inference gives a null type to a counted column that no store holds. The counts of two
catalogs from different builds then differ in type. `catalog.load` reads the catalog without the
column, because pandas turns the column into Python dicts. For the 1,258 stores, that read takes
135 ms instead of 5 ms. `catalog.load_counts` flattens the column with the Arrow list and struct
accessors of pandas in about 20 ms. pyarrow ships no type information, so its imports carry
`type: ignore[import-untyped]`.

`open_census` reads the content of each catalog once and keeps it. The rows and the counts come
from that content, so they agree also when the catalog changes later. The live catalog of design
3.3 changes with each update of the catalog builder.

## The release builder

`tools/build_release.py` imports the SDK and `census2-dataset-writer`. The SDK defines the manifest
in `census2_sdk.release` and the name of the `measured` column in `census2_sdk.schema`. The writer
defines the name of the per-gene nnz file. The SDK does not import the writer, and neither imports
the release builder.

The snapshot is the content that the builder read with `catalog.read`, and not a frame that pandas
writes again. Thus the snapshot equals the live catalog, and the presence stores and the manifest
come from the same catalog version. The builder writes the manifest last, under another name, and
then renames it. Thus `manifest.json` is complete when it exists. A build that stops leaves a
directory without a manifest, which `open_census` does not open. The builder refuses a directory
that exists, so a release holds no file of a previous build.

`open_census` finds a manifest by the content of the source. A Parquet file starts with `PAR1`, and
other content must be a manifest. The name of the file has no effect.

The manifest pins the identity of each store. It records no `writer_version` and no content digest
of a store, because no store and no catalog row records either value. A store that changes at its
location after the build changes the result of a release query.

The builder makes one presence store for each organism, and the `var` of that store holds the gene
totals. The catalog also holds the `spatial` column, and the builder does not use it. Thus the
presence store of an organism covers its spatial and its non-spatial stores.

A presence store is an AnnData-Zarr store, so it is many files. The manifest lists the SHA-256 of
each file. `X` is a dense boolean matrix, because about half of the values of the human datasets
are True, and a sparse matrix is then larger.

The builder adds the nnz arrays of an organism by position and reads the `feature_id` values from
the first store. One gene reference version does not prove that the stores hold their genes in one
order. Thus the builder compares the ordered gene identifiers of each store with those of the first
store, and it stops at a store that differs. It reads the index of `var` in the open that reads
`measured`, so each store opens one time. It keeps the identifiers of the first store only, so the
memory of the check does not increase with the number of stores.

The builder writes to the local file system only. To publish a release to object storage, copy
`manifest.json` last.

## The gene reference

The writer projects each store onto the pinned gene reference of its organism: `X` holds the
counts, and `var` is the reference in reference order. The store's summary record holds
`gene_reference_version`, and the catalog builder copies it into the catalog row. The SDK holds
only the version names, in `gene_reference.py`. These names must agree with the writer's pin in
`census2_dataset_writer.genes`. The SDK refuses a row that records another version or no version.
It also refuses a store whose `var` differs from the `var` of the first store that it opened. It
does not remap genes.

## Sharp edges: anndata and zarr

`anndata.io.sparse_dataset` over a CSR group reads the full `indptr`. It then reads only the `data`
and `indices` of the selected rows, so a query does not load the whole `X`. `var` is read whole,
and a var filter selects the columns of `X` after the row read.
`read_lazy` is not used because it does not round-trip in anndata 0.13 (see the writer's
`AGENTS.md`).

## The filter

The filter has two layers over one schema (`census2_sdk.schema`):

- **The core is untyped and complete.** `get_anndata`, `get_obs`, and `count_cells` take any
  boolean `narwhals.Expr`, or None, and `get_anndata` and `get_var` take a var filter of the same
  kind. Each capability works for an expression that a user writes by hand with `nw.col`, so the
  core has no query class and no expression helpers. Its tests (`tests/test_filter.py`) build
  their filters from `nw.col` only.
- **The typed layer is optional.** `census2_sdk.typed_columns` builds plain `nw.Expr` values from
  typed columns. The core does not import it, and a typed operator returns exactly `nw.Expr`.
  `tests/test_typed_columns.py` checks both rules, and checks each typed filter against its
  hand-written form.

Add a capability to the core first, for any expression. A typed column can then add a
convenience for it, but never a capability that a hand-written expression lacks.

`census2_sdk.filter_expr` plans and evaluates a filter. The plan reads the private nodes of a
Narwhals expression (`narwhals._expression_parsing`). This module is the only one that imports
them, so a change in Narwhals touches one file. A node that the plan does not know gives an
unknown plan, and the SDK then reads every column and skips the catalog test. The result stays
correct, and only the speed changes.

## The catalog test

`census2_sdk.value_sets` tests a filter against the catalog with the filter itself. For each row
of the organism, it makes a table of every combination of the row's value sets, for the columns
of the filter, and Narwhals evaluates the filter on all the tables at once. A column without a
value set is a null of its schema type. A row where every combination is false is excluded, and a
row where every combination is true and no column is unknown is whole: the SDK reads no filter
column of its store. The test also prunes `|` and `~`.

The test needs a filter whose columns the plan names and whose every operation gives null for a
null input. For another filter, or when the evaluation raises, every row of the organism stays
and none is whole. A row whose table would pass `MAX_COMBINATIONS` rows makes its largest sets
unknown until the table fits, so the row stays sound and is not whole.

A whole store keeps its null cells, because the proof relies on the store format's rule that an
indexed column holds no null. A store that the writer did not write can break that rule.

## The obs read

`census2_sdk.obs_read` reads `obs` columns with zarr directly, by anndata's on-disk format, and not
with `read_elem`. A store read has two rounds:

1. The SDK reads the columns of the filter and evaluates it. A categorical column gives only its
   codes when the store has as many categories as the catalog row lists: the store format gives a
   categorical column its observed values, sorted, as its categories, so the row's sorted list is
   the categories. `dataset_id` is not in the catalog's value sets, so it reads its own categories.
2. For the kept cells only, the SDK reads the other columns of the result, `dataset_id` for its
   check, and the cell key. A categorical column of the result holds only the categories that the
   kept cells use.

A store that keeps no cell stops after round 1. It reads no other column and no `X`, and the checks
of its `dataset_id` and its cell key do not run, because it adds nothing to the result. The number
of cells of a store comes from the metadata of the `obs` index, so a store that the filter does not
read needs no column read for it. A filter column that a store does not hold raises `ValueError`.

zarr has no S3 client. A remote URI goes through `zarr.storage.ObjectStore` over `obstore`, as in
the writer. `obstore` reads credentials from the environment and not from an AWS profile, so export
them first with `aws configure export-credentials --format env`. Set `AWS_REGION` when the bucket
region is not the default.

## Sharp edges: types

`AnnData.X` is typed as a wide union that includes `None`. The tests wrap it with a helper that
casts to `scipy.sparse.csr_matrix`. `AnnData.obs` is `DataFrame | Dataset2D`; narrow with `cast`
where a frame method is called.

`DataFrame.to_dict("records")` is typed `dict[Hashable, Any]`. Cast to `dict[str, Any]` at the call
site.
