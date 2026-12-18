# census2-sdk

The SDK skeleton: catalog exclusion, a read of the remaining stores, concatenation by gene position,
one AnnData out. `README.md` covers installing and using it. The module docstring in
`src/census2_sdk/__init__.py` states the result contract.

This file records the sharp edges of the code, and the scaffolding that the writer replaces.

## Prototype scaffolding

- The catalog holds the distinct values of each indexed column as a list of strings. The bitmaps of
  design 2.2 replace the lists when the catalog size matters.
- The catalog holds no numeric ranges and the filter accepts no numeric column. The stores hold no
  `raw_sum`, `nnz`, or the other three columns of design 2.1.

## The store format and the writer

`census2_sdk.store_format` defines the store format: the `obs` columns, the `measured` column, the
summary record, and the name of the per-gene nnz file. The module imports only the standard library.
`census2-dataset-writer` depends on the SDK and imports this module. The SDK package does not import
the writer, so an SDK install takes neither the writer nor its additional requirements, such as
dask and the pinned `cellxgene-ontology-guide`.

The tools and the tests of the SDK import the writer. No package index holds the two packages, so
an install for development names both directories.

## The catalog builder

`tools/build_catalog.py` imports `census2-dataset-writer`. It reads the summary record of each store
with the writer's `read_summary`, which also checks the fields of the record.
`census2_sdk.store_format` defines the record, so the builder, the writer, and the SDK share one
definition.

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

`tools/build_release.py` imports the SDK only. The SDK defines the manifest and the parts of the
organism stores in `census2_sdk.release`. It defines the name of the `measured` column and the name
of the per-gene nnz file in `census2_sdk.store_format`. The SDK package and the writer do not import
the release builder.

The builder reads the live catalog once, with `catalog.read`. The catalog and the cell counts in the
organism stores, and the manifest, are derived from that content, so they describe one catalog
version. The catalog itself goes into the organism stores, which replace the Parquet file in a
release.

The builder writes the manifest last, under another name, and then renames it. So `manifest.json` is
complete whenever it exists. A build that stops leaves a directory without a manifest, and
`open_census` opens only a directory with one. The builder expects a new directory for every
release, so every file in a release comes from one build.

`open_census` finds a manifest by the content of the source. A Parquet file starts with `PAR1`, and
other content must be a manifest. The name of the file has no effect.

The manifest pins the identity of each store. It records no `writer_version` and no content digest
of a store, because no store and no catalog row records either value. A store that changes at its
location after the build changes the result of a release query.

The builder makes one store per organism. `X` is the presence matrix, and `var` holds the gene
totals. Spatial and non-spatial datasets of an organism share that store, because the builder groups
by organism only.

The store of an organism is an AnnData-Zarr store, so it is many files. The manifest lists the
SHA-256 of each file. `X` is a dense boolean matrix, because about half of the values of the human
datasets are True, which makes a sparse matrix larger.

The store also carries the catalog of the organism, in `obs`, `obsm`, and `uns`. An `obs` cell in
AnnData takes a single value, so `obs` holds the catalog fields with one value per dataset. The
value sets of the 18 indexed columns are one boolean matrix in `obsm`. The cell counts are one
integer matrix in `uns`. A counted value is stored as the position of its label, and -1 stands for a
null.

The value set matrix has one column per value and one flag column per indexed column. The flag is
True when the dataset's values for that column are known. The flag lets the catalog tell unknown
values from a known empty set. A filter on that column keeps a dataset with unknown values and
excludes a dataset with a known empty set (design 2.2).

The store is also the home of the cell-level `obs` schema. `uns["cell_obs_schema"]` lists the name
and type of each `obs` column of a dataset store, in column order. The types are the values of
`census2_sdk.store_format.ColType`, the column types of the store format. The SDK reads the table for
the `obs` columns of a result when the catalog excludes every store.

The SDK reads `X`, `var`, and the schema from the organism store when one release holds every
dataset of the organism. The totals in `var` and the rows of `X` describe the datasets of that
release alone. When a catalog or a second release also holds a dataset of the organism, `get_var`
and `get_presence_matrix` read the dataset stores. `var` then holds the reference columns only.

The builder takes the schema from the anndata encoding of each column, which is in the store
metadata, so the cell values stay unread. It compares each store's schema with the first store's,
the same way it compares the genes. A store with consolidated metadata hands over this metadata when
the builder opens it, so the check costs no extra request.

On object storage, the number of requests sets the time of a read. So the builder writes each array
of `obs`, `obsm`, and `uns` as a single chunk. It does this through
`anndata.experimental.write_dispatched`, because `write_zarr` sets the chunks of `X` only. A string
column stays one string array, where `write_zarr` makes it a categorical with two arrays.

The SDK reads a release through `catalog.read_files`, in threads. It reads the root `zarr.json` of
each organism store and one file per array that it needs. It verifies the SHA-256 of each file
against the manifest and then opens the content from a zarr `MemoryStore`. The consolidated metadata
in the root `zarr.json` describes every array, so the root is the only `zarr.json` that the SDK
requests.

zarr writes a chunk file only when the chunk holds something other than the fill value. The mask of
a column that is all non-null gets no file, for example, and the manifest lists the files that
exist. The SDK reads a chunk that is absent from the manifest as the fill value, as zarr does for a
missing chunk.

For the 1,258 stores of the two organisms, `open_census` reads 22 files (344 KiB), and the first
`count_cells` reads 2 more. On a local disk, this read is slower than the read of the Parquet
catalog. `open_census` takes 63 ms against 6 ms, and with the first count it takes 144 ms against 45
ms. The stores in this measurement hold the real catalog and a synthetic presence matrix at corpus
dimensions. The read on object storage is still to be timed with this code.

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
and `indices` of the selected rows, so a query does not load the whole `X`. `obs` and `var` are read
whole. `read_lazy` is not used because it does not round-trip in
anndata 0.13 (see the writer's `AGENTS.md`).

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
