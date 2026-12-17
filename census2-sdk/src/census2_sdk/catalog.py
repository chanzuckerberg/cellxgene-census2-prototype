"""The SDK's side of the catalog: load it, and exclude the datasets that cannot match.

The catalog is a Parquet table with one row for each store (design section 2). The
Census 2 team publishes it; `tools/build_catalog.py` is the prototype stand-in for
that builder. `exclude` applies the one correctness rule of design 2.2. A query
excludes a dataset only when the catalog proves that no cell of the dataset can match.
An absent column or an unknown value keeps the dataset.

Each catalog row holds the cell counts of its store in the `cell_counts` column. The
column has one entry for each combination of the `COUNTED` values and `is_primary_data`,
with the number of cells in `n_cells`. `load` reads the catalog without this column, and
`load_counts` reads only the entries.
"""

import io
import os
import pathlib
import re
import urllib.parse
from collections.abc import Iterable, Mapping
from typing import Any, Final, cast

import numpy as np
import pandas as pd
import pyarrow.parquet as pq  # type: ignore[import-untyped]  # pyarrow has no types
import zarr
from zarr.abc.store import Store

# obstore is the optional `s3` extra. It is imported here, at module level, when it
# is installed, so that a local catalog over local stores installs and runs
# without it. Each remote path calls `_require_obstore` first.
try:
    import obstore
    import obstore.store
except ImportError:  # pragma: no cover
    # mypy strict; this repository does not use ty, so the directive is mypy's.
    obstore = None  # type: ignore[assignment]


def _require_obstore() -> None:
    if obstore is None:
        raise ImportError("a remote URI needs obstore: pip install 'census2-sdk[s3]'")


Filter = Mapping[str, str | Iterable[str]]
# A filter after `canonicalize`: one set of accepted values for each column.
CanonicalFilter = dict[str, frozenset[str]]

# Design 2.2: the 18 indexed columns.
PAIRS = (
    "assay",
    "cell_type",
    "development_stage",
    "disease",
    "self_reported_ethnicity",
    "sex",
    "tissue",
    "tissue_general",
)
INDEXED = tuple(c for p in PAIRS for c in (p, f"{p}_ontology_term_id")) + (
    "suspension_type",
    "tissue_type",
)
# The catalog column of cell counts and the columns that it counts.
COUNTS = "cell_counts"
COUNTED = tuple(
    c
    for p in ("assay", "cell_type", "disease", "sex", "tissue", "tissue_general")
    for c in (p, f"{p}_ontology_term_id")
)
# Schema 2.4.0 made these two columns multi-valued. Equality is membership.
MULTIVALUED = frozenset({"disease", "disease_ontology_term_id"})
MULTIVALUE_SEP = " || "

# The Zarr format of each dataset store. The census dataset writer writes Zarr v3.
ZARR_FORMAT: Final = 3

REMOTE_SCHEMES = ("s3://", "gs://", "az://", "abfs://", "http://", "https://")


def is_remote(uri: str | os.PathLike[str]) -> bool:
    return str(uri).startswith(REMOTE_SCHEMES)


# The obstore client of each bucket that a query reads, from `clients`.
# One client serves one bucket: obstore makes a client for one bucket URL, with the
# region, the endpoint, and the credentials of that bucket, and the client addresses
# each object by its path in the bucket. Thus the stores of one bucket are the
# largest set of stores that can use the connections of one client.
Clients = Mapping[str, Store]
# The schemes whose host part is the bucket (or the container).
BUCKET_SCHEMES = frozenset({"s3", "gs", "az"})
# A bucket name, and a path of plain names with one slash before each name.
_PLAIN_BUCKET = re.compile(r"[A-Za-z0-9._-]+")
_PLAIN_PATH = re.compile(r"(/[A-Za-z0-9._~-]+)*/?")


def split_remote(uri: str) -> tuple[str, str] | None:
    """The bucket URL of a remote URI, and the path of the store in it.

    Return None unless the URI is `s3`, `gs`, or `az` with plain names and no query
    or fragment. A store with another URI opens with a client of its own, so obstore
    reads that URI itself.
    """
    parts = urllib.parse.urlsplit(uri)
    if (
        parts.scheme not in BUCKET_SCHEMES
        or parts.query
        or parts.fragment
        or not _PLAIN_BUCKET.fullmatch(parts.netloc)
        or not _PLAIN_PATH.fullmatch(parts.path)
    ):
        return None
    names = [name for name in parts.path.split("/") if name]
    if any(name in (".", "..") for name in names):
        return None
    return f"{parts.scheme}://{parts.netloc}", "/".join(names)


# The obstore options of each bucket. The key is the URL of the bucket, such as
# "s3://bucket", and the value holds keyword arguments of `obstore.store.from_url`.
# The options belong to a bucket, so one query can read a public bucket without a
# signature and a private bucket with credentials.
StorageOptions = Mapping[str, Mapping[str, Any]]


def bucket_url(uri: str) -> str:
    """The scheme and the host part of a remote URI, the key of `StorageOptions`."""
    parts = urllib.parse.urlsplit(uri)
    return f"{parts.scheme}://{parts.netloc}"


def check_storage_options(storage_options: StorageOptions | None) -> StorageOptions:
    """Return `storage_options`, or no options for None. Each key must be a bucket URL.

    A key with a path or a final slash matches no bucket, so it raises ValueError. A
    bucket URL that matches no source and no store has no effect.
    """
    options = storage_options or {}
    for key in options:
        if not is_remote(key) or key != bucket_url(key):
            raise ValueError(
                f"storage_options key {key!r} is not a bucket URL such as 's3://bucket'"
            )
    return options


def remote_store(
    url: str, storage_options: StorageOptions | None = None
) -> "obstore.store.ObjectStore":
    """The obstore client for `url`, with the options of its bucket.

    Every remote read of the SDK and of the catalog builder makes its client here. A
    bucket without options reads its credentials and its region from the environment.
    """
    _require_obstore()
    options = (storage_options or {}).get(bucket_url(url), {})
    return obstore.store.from_url(url, **options)


def client(url: str, storage_options: StorageOptions | None = None) -> Store:
    """A read-only obstore client for `url`, as a zarr store."""
    return zarr.storage.ObjectStore(remote_store(url, storage_options), read_only=True)


def clients(
    uris: Iterable[str], storage_options: StorageOptions | None = None
) -> dict[str, Store]:
    """One obstore client for each bucket of the remote `uris`, for `open_store`.

    The stores in one bucket use the connections of one client. Each query makes its
    own clients, so a query reads the credentials from the environment again. A
    remote URI that `split_remote` does not split has a client of its own, and its
    key is the URI.
    """
    urls = {(split_remote(uri) or (uri, ""))[0] for uri in uris if is_remote(uri)}
    return {url: client(url, storage_options) for url in urls}


def open_store(
    uri: str | os.PathLike[str], bucket_clients: Clients | None = None
) -> zarr.Group:
    """Open a store for reading. A remote URI goes through obstore.

    The store opens at its path in the client of its bucket from `bucket_clients`. A
    remote URI whose bucket is not in `bucket_clients` gets a client of its own,
    without storage options.

    The open names Zarr v3, the format of each dataset store. zarr then reads
    `zarr.json` only. With no format named, zarr also asks for the three metadata
    files of Zarr v2. Each of them is one more request to the bucket.
    """
    if is_remote(uri):
        bucket, path = split_remote(str(uri)) or (str(uri), "")
        store = (bucket_clients or {}).get(bucket) or client(bucket)
        return zarr.open_group(store, path=path, mode="r", zarr_format=ZARR_FORMAT)
    return zarr.open_group(str(uri), mode="r", zarr_format=ZARR_FORMAT)


def members(value: str, column: str) -> list[str]:
    """The values that one cell holds in `column`, one for a single-valued column."""
    if column in MULTIVALUED:
        return [m.strip() for m in value.split(MULTIVALUE_SEP)]
    return [value]


def canonicalize(obs_filter: Filter | None) -> CanonicalFilter:
    """One set of accepted values for each column. Refuse a column that is not indexed."""
    canonical: CanonicalFilter = {}
    for column, value in (obs_filter or {}).items():
        if column != "dataset_id" and column not in INDEXED:
            raise ValueError(
                f"{column!r} is not a catalog column; use one of {INDEXED}"
            )
        wanted = {value} if isinstance(value, str) else {str(v) for v in value}
        canonical[column] = frozenset(wanted)
    return canonical


Source = str | os.PathLike[str] | io.BytesIO


def read(
    uri: str | os.PathLike[str], storage_options: StorageOptions | None = None
) -> io.BytesIO:
    """The content of a catalog. `load` and `load_counts` of it see one version."""
    if is_remote(uri):
        base, _, name = str(uri).rpartition("/")
        store = remote_store(base, storage_options)
        return io.BytesIO(bytes(obstore.get(store, name).bytes()))
    return io.BytesIO(pathlib.Path(uri).read_bytes())


def _parquet(source: Source) -> tuple[io.BytesIO, list[str]]:
    """The content of `source`, at its start, and its column names."""
    content = source if isinstance(source, io.BytesIO) else read(source)
    content.seek(0)
    names = [str(n) for n in pq.read_schema(content).names]
    content.seek(0)
    return content, names


def load(source: Source) -> pd.DataFrame:
    """Read a catalog without its `cell_counts` column.

    pandas turns that column into Python dicts, which multiplies the read time of a
    catalog by about 30. Only `count_cells` needs it, through `load_counts`.
    """
    content, names = _parquet(source)
    return pd.read_parquet(content, columns=[c for c in names if c != COUNTS])


def load_counts(source: Source) -> pd.DataFrame:
    """The cell count entries of a catalog, one row each, with `dataset_version_id`.

    A catalog without the `cell_counts` column raises ValueError.
    """
    content, names = _parquet(source)
    if COUNTS not in names:
        raise ValueError(
            f"the catalog has no {COUNTS} column; "
            "build it again with tools/build_catalog.py"
        )
    frame = pd.read_parquet(
        content, columns=["dataset_version_id", COUNTS], dtype_backend="pyarrow"
    )
    # The Arrow accessors flatten the column without one Python object per entry.
    entries = frame[COUNTS]
    counts = cast("pd.DataFrame", entries.list.flatten().struct.explode())
    owners = frame["dataset_version_id"].to_numpy()
    lengths = entries.list.len().to_numpy()
    counts.insert(0, "dataset_version_id", np.repeat(owners, lengths))
    return counts.reset_index(drop=True)


def unrecorded(value: Any) -> bool:  # noqa: ANN401  # a row entry is a list, an array, None, or a scalar null
    """True when a row records no value: the column is absent, None, or a scalar null.

    A value set (a list or an array) is recorded even when it is empty. A catalog
    without the column gives `None` through `row.get`; two sources where only one
    has the column give a float `NaN` through `pd.concat`.
    """
    return value is None or (np.ndim(value) == 0 and bool(pd.isna(value)))


def recorded(rows: pd.DataFrame, column: str) -> list[Any]:
    """One entry per row: the recorded value, or None when the row records none.

    A catalog without the column records none. `unrecorded` gives the rule.
    """
    if column not in rows.columns:
        return [None] * len(rows)
    return [None if unrecorded(v) else v for v in rows[column]]


def excludes(row: Mapping[str, Any], obs_filter: CanonicalFilter) -> bool:
    """True when the row proves that no cell of the dataset matches `obs_filter`.

    The proof is the design 2.2 rule. The row records the value set of each
    indexed column. The row excludes the dataset only when the set for some
    filtered indexed column is present and disjoint from the filter values. A
    column that the row does not record proves nothing, so the dataset stays
    in. For `dataset_id`, an identity and not a value set, the row excludes the
    dataset when its identity is not among the filter values. An unproven case
    costs one extra store opened; a wrong exclusion drops cells.
    """
    for column, wanted in obs_filter.items():
        if column == "dataset_id":
            if str(row["dataset_id"]) not in wanted:
                return True
            continue
        values = row.get(column)
        if unrecorded(values):
            continue  # the row records no value set; unproven keeps the dataset
        value_set = cast("Iterable[Any]", values)  # unrecorded() rules out None
        present = {m for v in value_set for m in members(str(v), column)}
        if not (present & wanted):
            return True
    return False


def exclude(
    catalog: pd.DataFrame, organism: str, obs_filter: Filter | None
) -> pd.DataFrame:
    """The catalog rows that can hold a matching cell."""
    scoped = catalog[catalog["organism"] == organism]
    canonical = canonicalize(obs_filter)
    if not canonical:
        return scoped
    records = cast("list[dict[str, Any]]", scoped.to_dict("records"))
    keep = [not excludes(row, canonical) for row in records]
    # pandas reads an empty Python list as a column selection.
    return scoped[np.array(keep, dtype=bool)]
