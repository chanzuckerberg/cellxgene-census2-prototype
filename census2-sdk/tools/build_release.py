#!/usr/bin/env python3
"""Build a release from the live catalog: one directory that pins the catalog rows.

The release builder is not part of the SDK. The SDK reads a release; the Census 2 team
publishes one (design 3.3). This script is the prototype stand-in for that builder.

    python census2-sdk/tools/build_release.py catalog.parquet releases/ 2026-09-01

The builder writes the directory `<releases>/<name>/`, on the local file system:

    census/<organism>.zarr        one AnnData-Zarr store for each organism
    manifest.json                 the last write

The builder reads the live catalog once and derives every file of the release from that
content. The catalog itself goes into the organism stores, so they replace the Parquet
file in a release. The live catalog and the dataset stores can be remote. A remote
location needs the `s3` extra and credentials in the environment.

The store of an organism is an AnnData that `anndata.read_zarr` opens. `obs` has one row
per dataset of the organism, indexed by `dataset_id`. `var` has one row per gene of the
organism, indexed by `feature_id`.

`X` is a dense boolean matrix. A value is True when the dataset measured the gene, from
the `measured` column of the store's `var`. The builder reads `var` and no expression
data.

The store also carries the catalog for the organism, in `obs`, `obsm`, and `uns`.
`census2_sdk.release` describes the layout. Fields with one value per dataset are
columns of `obs`. The value sets of the 18 indexed columns are one boolean matrix, and
the cell counts are one integer matrix. The builder writes each of these arrays as a
single chunk, because the number of requests sets the read time on object storage.

`var` has two columns. `nnz` is the number of cells with a nonzero count of the gene.
The builder adds the per-gene nnz files that the writer makes next to the stores
(design 3.4). `n_measured_obs` is the number of cells of the datasets that measured
the gene. A store without its file stops the build.

The store also records the schema of the cell-level `obs`. The schema lists the name and
type of each `obs` column of a dataset store, in column order. The builder reads the
schema from each dataset store's metadata, in the same pass that reads `var`. The
metadata is all it needs, so the `obs` values stay unread.

The builder expects every dataset store of an organism to have the same `obs` columns,
with the same types, in the same order. It compares each store with the first one and
stops the build at a mismatch. It also expects every column to be one of the store
format's types.

A column of `X` names one gene in each store only when the stores hold the same genes
in the same order. The builder also adds the nnz arrays by position. Thus the builder
compares the ordered gene identifiers of each store with those of the first store of
the organism. It stops at a store that differs. For this check, the builder reads the
index of `var` of each store, which is one string for each gene (78,894 for a human
store). It reads the index in the same open that reads `measured`.

The builder writes `manifest.json` last, so a directory with a manifest is a complete
release. `census2_sdk.release` defines the manifest. Each release is a new directory,
and the builder refuses a directory that exists. A build that stopped leaves a
directory without a manifest. Remove that directory before the next build. A store is
many files, and the manifest holds the SHA-256 of each of them.

This version makes no dictionary file, no check of a store against its inventory, and
no entry in the release index. The live catalog has no dictionary, and a store has no
inventory.
"""

import hashlib
import io
import json
import os
import pathlib
import posixpath
import sys
import warnings
from collections.abc import Callable, Mapping
from typing import Any, cast

import anndata
import census2_dataset_writer
import numpy as np
import pandas as pd
import pyarrow.parquet as pq  # type: ignore[import-untyped]  # pyarrow has no types
import zarr
from anndata.experimental import write_dispatched
from anndata.io import read_elem

from census2_sdk import catalog, release

MEASURED = census2_dataset_writer.MEASURED_COLUMN
ColType = census2_dataset_writer.ColType
# The anndata encodings of a column of strings.
_STRING_ENCODINGS = ("string-array", "nullable-string-array")
# The schema of the cell `obs`: the name and the type of each column, in order.
ObsSchema = list[tuple[str, str]]


def _require_name(value: str, kind: str) -> None:
    """Refuse a value that cannot be the name of a file or a directory."""
    if not value or "/" in value or value in (".", ".."):
        raise ValueError(f"the {kind} {value!r} is not a file name")


def _one_chunk(
    write: Callable[..., None],
    group: Any,  # noqa: ANN401  # anndata types the group as a zarr or an h5py node
    name: str,
    elem: object,
    *,
    dataset_kwargs: Mapping[str, Any],
    iospec: object,
) -> None:
    """Write one element of the store. An array of the catalog parts is one chunk.

    The parts are `obs`, `obsm`, and `uns`. anndata splits a large array into chunks,
    and each chunk is one more request for the SDK.
    """
    # anndata gives the name of the element in `group`, and not its path in the store.
    path = f"{group.path}/{name}".lstrip("/")
    if isinstance(elem, np.ndarray) and elem.size and path.startswith(("obs", "uns")):
        dataset_kwargs = {**dataset_kwargs, "chunks": elem.shape}
    write(group, name, elem, dataset_kwargs=dataset_kwargs)


def _write_store(
    directory: pathlib.Path, path: str, adata: anndata.AnnData
) -> dict[str, str]:
    """Write one AnnData-Zarr store of the release, with consolidated metadata.

    Return the SHA-256 of each file of the store for the manifest, by its path in
    the release directory.
    """
    target = directory / path
    target.parent.mkdir(parents=True, exist_ok=True)
    # `write_zarr` sets the chunks of `X` only, so the builder writes the elements
    # through the callback that anndata supplies for this purpose. A string column stays
    # a string column, which is one array and can hold a null. `write_zarr` makes it a
    # categorical, which is two arrays. With pandas 2, anndata writes a nullable string
    # column only with this setting.
    root = zarr.open_group(target, mode="w", zarr_format=catalog.ZARR_FORMAT)
    with anndata.settings.override(allow_write_nullable_strings=True):
        write_dispatched(root, "/", adata, callback=_one_chunk)
    with warnings.catch_warnings():
        # zarr warns that consolidated metadata is not in the Zarr format 3 yet.
        warnings.filterwarnings("ignore", message=r".*[Cc]onsolidated metadata.*")
        zarr.consolidate_metadata(root.store)
    return {
        file.relative_to(directory).as_posix(): hashlib.sha256(
            file.read_bytes()
        ).hexdigest()
        for file in sorted(target.rglob("*"))
        if file.is_file()
    }


def reference_versions(frame: pd.DataFrame) -> dict[str, str]:
    """The gene reference version of each organism of the catalog (design 1.5).

    A release uses one version per organism. The builder expects every dataset of an
    organism to carry the same version. A dataset with another version, or with none,
    stops the build. `open_manifest` of the SDK applies the same check when it opens a
    release.
    """
    versions: dict[str, str] = {}
    for organism, rows in frame.groupby("organism", sort=True):
        recorded = catalog.recorded(rows, "gene_reference_version")
        found = sorted({str(v) for v in recorded if v is not None})
        if None in recorded or len(found) != 1:
            raise ValueError(
                f"{organism}: a release holds one gene reference version for each "
                f"organism, and the catalog rows record {found}"
            )
        versions[str(organism)] = found[0]
    return versions


def obs_schema(store_uri: str, obs: zarr.Group) -> ObsSchema:
    """The columns of the `obs` of one dataset store, in order, each with its type.

    The type is a value of `census2_dataset_writer.ColType`, which the store format
    defines. The function reads the metadata of each column and leaves the cell values
    unread. It expects every column to be one of these types, and any other form stops
    the build.
    """
    schema: ObsSchema = []
    for name in cast("list[str]", obs.attrs["column-order"]):
        node = obs[name]
        encoding = node.attrs.get("encoding-type")
        dtype = str(node.dtype) if isinstance(node, zarr.Array) else None
        if encoding == "categorical":
            col_type = ColType.CATEGORY
        elif encoding in _STRING_ENCODINGS:
            col_type = ColType.STRING
        elif encoding == "array" and dtype in ("bool", "int64", "float64"):
            col_type = ColType(dtype)
        else:
            form = f"{encoding} of {dtype}" if dtype else str(encoding)
            raise ValueError(
                f"{store_uri}: the obs column {name} is {form}, which is no column "
                "type of the store format"
            )
        schema.append((name, col_type.value))
    return schema


def read_store(
    store_uri: str, bucket_clients: catalog.Clients
) -> tuple[np.ndarray, np.ndarray, ObsSchema]:
    """The gene identifiers of one store, its `measured` flags, and its `obs` schema.

    The function opens the store one time. It reads the index of `var`, which is one
    string for each gene, and the `measured` column, which is one flag for each gene.
    The schema comes from the metadata of `obs` (`obs_schema`).
    """
    group = catalog.open_store(store_uri, bucket_clients)
    var, obs = group["var"], group["obs"]
    if not isinstance(var, zarr.Group) or not isinstance(obs, zarr.Group):
        raise TypeError(f"{store_uri}: var and obs must be encoded dataframes")
    if MEASURED not in var:
        raise ValueError(f"{store_uri}: var holds no {MEASURED} column")
    feature_ids = np.asarray(read_elem(var[str(var.attrs["_index"])])).astype(str)
    measured = np.asarray(read_elem(var[MEASURED]), dtype=bool)
    return feature_ids, measured, obs_schema(store_uri, obs)


def organism_stores(
    organism: str, uris: list[str], bucket_clients: catalog.Clients
) -> tuple[np.ndarray, list[np.ndarray], ObsSchema]:
    """The gene identifiers, the `measured` flags, and the `obs` schema of one organism.

    The dataset stores of one organism are expected to hold the same genes in the same
    order. A position in `var` then names one gene in each store (design 1.5). One gene
    reference version does not prove that order. So the function compares each store's
    identifiers with the first store's, and a mismatch stops the build. It keeps the
    identifiers of the first store only.

    The stores are also expected to share one `obs` schema: the same columns, with the
    same types, in the same order. The first store's schema becomes the schema of the
    organism, and a store with a different schema stops the build.
    """
    feature_ids, flags, schema = read_store(uris[0], bucket_clients)
    measured = [flags]
    for uri in uris[1:]:
        other, flags, other_schema = read_store(uri, bucket_clients)
        if not np.array_equal(other, feature_ids):
            raise ValueError(
                f"{uri}: the genes of var differ from {uris[0]}, the first store of "
                f"{organism}, in identifier or in order"
            )
        if other_schema != schema:
            differ = sorted(set(other_schema) ^ set(schema)) or "the order"
            raise ValueError(
                f"{uri}: the obs columns differ from {uris[0]}, the first store of "
                f"{organism}: {differ}"
            )
        measured.append(flags)
    return feature_ids, measured, schema


def gene_nnz(
    store_uri: str, dataset_version_id: str, measured: np.ndarray, n_obs: int
) -> np.ndarray:
    """The array of the per-gene nnz file next to one store (design 3.4).

    The array must be `int64` with one value for each gene of `var`. A gene that the
    dataset did not measure must have zero, and no value can be above `n_obs`.
    """
    name = census2_dataset_writer.gene_nnz_name(dataset_version_id)
    uri = posixpath.join(posixpath.dirname(store_uri.rstrip("/")), name)
    try:
        content = catalog.read(uri)
    except FileNotFoundError as e:
        raise FileNotFoundError(
            f"{uri}: the store {store_uri} has no per-gene nnz file"
        ) from e
    try:
        # This call reads the `.npy` format only, and no pickle and no archive.
        nnz = np.lib.format.read_array(content, allow_pickle=False)
    except (ValueError, EOFError) as e:
        raise ValueError(f"{uri} is not a .npy array: {e}") from e
    if nnz.dtype != np.int64 or nnz.shape != measured.shape:
        raise ValueError(
            f"{uri} holds {nnz.dtype} of shape {nnz.shape}, and the file must hold "
            f"int64 for the {len(measured)} genes of var"
        )
    if nnz[~measured].any():
        raise ValueError(f"{uri} counts a gene that the dataset did not measure")
    if nnz.min(initial=0) < 0 or nnz.max(initial=0) > n_obs:
        raise ValueError(f"{uri} holds a count outside 0 to {n_obs}, the n_obs")
    return nnz


# The pandas type of an `obs` column, by the kind of its values. The first three types
# can hold a null, and a float column holds NaN for a null.
_OBS_DTYPES = {
    "string": "string",
    "integer": "Int64",
    "boolean": "boolean",
    "floating": "float64",
}


def obs_columns(rows: pd.DataFrame) -> pd.DataFrame:
    """The catalog columns that hold one value for each dataset, as the `obs` of a store.

    The index is the `dataset_id`. Each column gets the nullable pandas type that fits
    its values, so a missing value stays null. A column that is empty for every dataset
    is left out, and the SDK treats a missing column as empty. The function expects one
    scalar type per column. A column with mixed types or with list values stops the
    build.
    """
    obs = pd.DataFrame(
        index=pd.Index(rows["dataset_id"].astype(str), name="dataset_id")
    )
    for column in rows.columns:
        if column in ("dataset_id", catalog.COUNTS, *catalog.INDEXED):
            continue
        values = catalog.recorded(rows, column)
        if all(value is None for value in values):
            continue
        dtype = _OBS_DTYPES.get(pd.api.types.infer_dtype(values, skipna=True))
        if dtype is None:
            raise TypeError(
                f"the catalog column {column} does not hold one scalar type, and "
                "obs holds one value of one type for each dataset"
            )
        obs[column] = pd.Series(values, index=obs.index, dtype=dtype)
    return obs


def catalog_parts(
    rows: pd.DataFrame, counts: pd.DataFrame | None
) -> tuple[pd.DataFrame, np.ndarray, dict[str, np.ndarray]]:
    """The catalog of one organism, split into the parts of its store.

    Return the `obs`, the value set matrix for `obsm`, and the entries of `uns`.
    `census2_sdk.release` defines the parts. `counts` holds the cell count entries of
    the catalog, from `catalog.load_counts`, or None for a catalog without cell counts.
    The store holds each value as a string, because the SDK compares the values as
    strings. The labels of one column are in sorted order.
    """
    recorded = {c: catalog.recorded(rows, c) for c in catalog.INDEXED}
    values = {
        column: {str(v) for cell in cells if cell is not None for v in cell}
        for column, cells in recorded.items()
    }
    entries = None
    if counts is not None:
        version_ids = pd.Index(rows["dataset_version_id"].astype(str))
        owners = counts["dataset_version_id"].astype(str)
        entries = counts[owners.isin(version_ids).to_numpy()]
        unknown = sorted(
            set(entries.columns) - {"dataset_version_id", *release.COUNT_COLUMNS}
        )
        if unknown:
            raise ValueError(f"the cell count entries hold the fields {unknown}")
        if entries[["is_primary_data", "n_cells"]].isna().to_numpy().any():
            raise ValueError(
                "a cell count entry records no is_primary_data or no n_cells"
            )
        for column in catalog.COUNTED:
            if column in entries:
                # Every counted value gets a label, including a value that is absent
                # from the value sets.
                values[column] |= {str(v) for v in entries[column].dropna().unique()}

    labels = [
        *catalog.INDEXED,
        *(release.label(c, v) for c in catalog.INDEXED for v in sorted(values[c])),
    ]
    position = {name: i for i, name in enumerate(labels)}
    sets = np.zeros((len(rows), len(labels)), dtype=bool)
    for column, cells in recorded.items():
        for i, cell in enumerate(cells):
            if cell is not None:
                held = [position[release.label(column, str(v))] for v in cell]
                sets[i, [position[column], *held]] = True
    uns = {release.VALUE_SET_LABELS: np.array(labels, dtype=object)}

    if entries is not None:
        table = np.full((len(entries), len(release.COUNT_COLUMNS)), -1, dtype=np.int64)
        named = pd.Index(entries["dataset_version_id"].astype(str))
        table[:, 0] = version_ids.get_indexer(named)
        for j, column in enumerate(catalog.COUNTED, start=1):
            if column in entries:
                # A null has the code -1, which indexes the -1 at the end.
                codes, found = pd.factorize(entries[column])
                held = [position[release.label(column, str(v))] for v in found]
                table[:, j] = np.array([*held, -1], dtype=np.int64)[codes]
        table[:, -2] = entries["is_primary_data"].to_numpy(dtype=bool)
        table[:, -1] = entries["n_cells"].to_numpy(dtype=np.int64)
        uns[release.CELL_COUNTS] = table
    return obs_columns(rows), sets, uns


def organism_store(
    organism: str,
    rows: pd.DataFrame,
    counts: pd.DataFrame | None,
    feature_ids: np.ndarray,
    measured: list[np.ndarray],
    schema: ObsSchema,
) -> anndata.AnnData:
    """The store of one organism: a row for each store, a column for each gene.

    `X` is True where the dataset measured the gene. `var` holds two totals. `nnz` is
    the sum of the per-gene nnz files of the stores. `n_measured_obs` is the sum of
    `n_obs` over the datasets that measured the gene. `feature_ids` and `measured`
    come from `organism_stores`, and `measured` holds the flags of each row of `rows`.
    The stores hold the same genes in the same order, so a column names one gene in
    each store. `obs`, `obsm`, and `uns` hold the catalog rows, from `catalog_parts`.
    `uns` also holds `schema`, the schema of the cell `obs`, as a table.
    """
    # Each sum is at most the cells of the organism, so this limit excludes an overflow.
    if sum(int(n) for n in rows["n_obs"]) > np.iinfo(np.int64).max:
        raise ValueError(f"{organism}: the n_obs of the catalog rows exceed int64")
    nnz = np.zeros(len(feature_ids), dtype=np.int64)
    n_measured_obs = np.zeros(len(feature_ids), dtype=np.int64)
    for uri, version_id, n_obs, flags in zip(
        rows["store_uri"],
        rows["dataset_version_id"],
        rows["n_obs"],
        measured,
        strict=True,
    ):
        nnz += gene_nnz(str(uri), str(version_id), flags, int(n_obs))
        n_measured_obs += flags * int(n_obs)
    obs, sets, parts = catalog_parts(rows, counts)
    uns: dict[str, Any] = dict(parts)
    uns[release.CELL_OBS_SCHEMA] = pd.DataFrame(
        {"type": [col_type for _, col_type in schema]},
        index=pd.Index([name for name, _ in schema], name="column"),
    )
    var = pd.DataFrame(
        {"nnz": nnz, "n_measured_obs": n_measured_obs},
        index=pd.Index(feature_ids, name="feature_id"),
    )
    store = anndata.AnnData(X=np.stack(measured), obs=obs, var=var, uns=uns)
    store.obsm[release.VALUE_SETS] = sets
    return store


def build(
    live_catalog: str | os.PathLike[str], releases: str | os.PathLike[str], name: str
) -> release.Manifest:
    """Write the release `name` of the live catalog under `releases`.

    Return the manifest. The builder writes the store of each organism, with the
    catalog rows of the organism, and then the manifest (design 3.3).
    """
    _require_name(name, "release name")
    directory = pathlib.Path(releases) / name
    if directory.exists():
        raise FileExistsError(f"{directory} exists, and a release is a new directory")

    # One read, so that each file of the release comes from one catalog version.
    content = catalog.read(live_catalog).getvalue()
    frame = catalog.load(io.BytesIO(content))
    if frame.empty:
        raise ValueError(f"{live_catalog}: the live catalog has no rows")
    unnamed = int(frame["organism"].isna().sum())
    if unnamed:
        # A group step drops these datasets, and they then go missing from the organism
        # stores.
        raise ValueError(f"{live_catalog}: {unnamed} rows record no organism")
    for column in ("dataset_id", "dataset_version_id"):
        repeated = sorted({str(d) for d in frame[column][frame[column].duplicated()]})
        if repeated:
            # Each dataset is expected once. The SDK requires unique datasets in a
            # source, and a cell count entry finds its dataset by `dataset_version_id`.
            raise ValueError(f"{live_catalog}: more than one row names {repeated}")
    counts = None
    if catalog.COUNTS in pq.read_schema(io.BytesIO(content)).names:
        counts = catalog.load_counts(io.BytesIO(content))
    versions = reference_versions(frame)
    for name_of_organism in versions:
        _require_name(name_of_organism, "organism")

    # Two builds of one name cannot both make the directory.
    directory.mkdir(parents=True)
    files: dict[str, str] = {}
    bucket_clients = catalog.clients(frame["store_uri"].astype(str))
    for organism, rows in frame.groupby("organism", sort=True):
        uris = [str(uri) for uri in rows["store_uri"]]
        feature_ids, measured, schema = organism_stores(
            str(organism), uris, bucket_clients
        )
        store = organism_store(
            str(organism), rows, counts, feature_ids, measured, schema
        )
        files |= _write_store(directory, release.store_name(str(organism)), store)

    manifest = release.validate_manifest(
        {
            "version": release.MANIFEST_VERSION,
            "release": name,
            "gene_reference_version": versions,
            "stores": [
                {"dataset_version_id": str(v)} for v in frame["dataset_version_id"]
            ],
            "files": files,
        }
    )
    # A rename is atomic, so `manifest.json` is complete when it exists.
    partial = directory / f"{release.MANIFEST_NAME}.partial"
    partial.write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    partial.replace(directory / release.MANIFEST_NAME)
    return manifest


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    manifest = build(argv[0], argv[1], argv[2])
    directory = pathlib.Path(argv[1]) / argv[2]
    print(f"{len(manifest['stores'])} stores -> {directory}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
