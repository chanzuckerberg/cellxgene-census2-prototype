"""A release: the manifest and the stores that pin the catalog rows of one release.

A release is a directory that the release builder writes (design 3.3). The directory
holds one AnnData-Zarr store for each organism, at `store_name`, and the manifest in
`MANIFEST_NAME`. The release builder writes the manifest last, so a directory with a
manifest is a complete release.

`open_census` accepts a manifest as a source (design 4.1). `open_manifest` reads the
catalog rows of the release from the stores of its organisms and checks them against
the manifest. The SDK then uses the rows as it uses the rows of a catalog.

A release holds one gene reference version for each organism (design 1.5). Thus each
row must record the version that the manifest gives for its organism. The SDK refuses
a release with a row that records no version, and the release builder refuses a
catalog with such a row.

The store of an organism holds the catalog rows of the organism in three parts:

- `obs` has one row for each dataset, and its index is the `dataset_id`. Each catalog
  column that holds one value for each dataset is a column of `obs`. A column that no
  row records is absent.
- `obsm[VALUE_SETS]` is a boolean matrix with one row for each dataset. It holds the
  value sets of the columns of `catalog.INDEXED`, and `uns[VALUE_SET_LABELS]` names its
  columns. The label `<column>\\t<value>` marks the datasets that hold the value, and
  the label `<column>` marks the datasets that record a value set. The catalog cannot
  exclude a dataset that records no value set (design 2.2). This dataset thus differs
  from a dataset with an empty set.
- `uns[CELL_COUNTS]` is an integer matrix with one row for each cell count entry, and
  its columns are `COUNT_COLUMNS`. `dataset` is the row of the dataset in `obs`. The
  column of a counted value holds the position of the label of the value in
  `uns[VALUE_SET_LABELS]`, or -1 for a null. A catalog without cell counts gives a
  store without this matrix.

The store also holds the schema of the `obs` of the dataset stores of the organism.
`uns[CELL_OBS_SCHEMA]` is a table with one row for each column of that `obs`, in the
order of the columns. Its index is the name of the column. Its `type` column is the
type of the column in the store format: `category`, `bool`, `string`, `int64`, or
`float64`. The SDK does not read this table.

Each array of `obs`, `obsm`, and `uns` is one chunk, which is at most one file of the
release. zarr writes no file for a chunk that holds only the fill value. The store has
consolidated metadata, so its root `zarr.json` describes each array. Thus the SDK reads
the root `zarr.json` and one file for each array that it needs. It reads these files at
the same time.

`open_manifest` reads `obs` and the value sets. The SDK reads the cell counts when the
first call of `count_cells` needs them. The SDK does not read `X` or `var`.

The manifest is UTF-8 JSON, and `Manifest` declares its fields. `validate_manifest`
checks them. The design record reserves the format of the manifest (design section 8),
so these fields are the format of `MANIFEST_VERSION`.

The manifest holds the SHA-256 of each file of the stores, and the SDK checks the
digest of each file that it reads. The manifest pins the identity of each dataset
store and not its content. It holds no content digest for a dataset store and no
`writer_version`, because no store and no catalog row records either value.
"""

import functools
import hashlib
import json
import pathlib
import re
from collections.abc import Callable, Mapping, Sequence
from typing import Any, TypedDict, cast

import numpy as np
import pandas as pd
import zarr
import zarr.buffer.cpu
import zarr.storage
from anndata.io import read_elem

from census2_sdk import catalog

# The format of the manifest. Raise it when a field changes meaning or goes away.
# The SDK refuses a version that it does not know.
MANIFEST_VERSION = 2
MANIFEST_NAME = "manifest.json"
# The directory of the release that holds one AnnData-Zarr store for each organism.
STORE_DIRECTORY = "census"
# The names of the parts that hold the catalog rows of an organism, next to `obs`. The
# matrix of the value sets is in `obsm`. Its labels and the cell counts are in `uns`.
VALUE_SETS = "value_sets"
VALUE_SET_LABELS = "value_set_labels"
CELL_COUNTS = catalog.COUNTS
# The table in `uns` with the columns of the `obs` of the dataset stores.
CELL_OBS_SCHEMA = "cell_obs_schema"
# The columns of the cell count matrix.
COUNT_COLUMNS = ("dataset", *catalog.COUNTED, "is_primary_data", "n_cells")

_SHA256 = re.compile(r"[0-9a-f]{64}")
# The root metadata file of the store of an organism, as a path in the release.
_STORE_ROOT = re.compile(rf"{STORE_DIRECTORY}/[^/]+\.zarr/zarr\.json")
# The parts of a store that hold the catalog rows without the cell counts.
_ROW_PARTS = ("obs", f"obsm/{VALUE_SETS}", f"uns/{VALUE_SET_LABELS}")


class StoreEntry(TypedDict):
    """One store of a release."""

    dataset_version_id: str


class Manifest(TypedDict):
    """The fields of a release manifest."""

    version: int
    # The name of the release, which is the name of its directory.
    release: str
    # The gene reference version of each organism, such as "GENCODE v48" (design 1.5).
    gene_reference_version: dict[str, str]
    # One entry for each catalog row of the release.
    stores: list[StoreEntry]
    # The SHA-256 of each other file of the release, in hex. The key is the path of
    # the file in the release directory.
    files: dict[str, str]


class ReleaseError(ValueError):
    """A release that the SDK cannot use.

    The manifest is malformed, or a file of the release is absent or differs from
    the manifest.
    """


def store_name(organism: str) -> str:
    """The path of the store of `organism` in the release directory."""
    return f"{STORE_DIRECTORY}/{organism}.zarr"


def label(column: str, value: str | None = None) -> str:
    """The label of one column of the value set matrix.

    With a value, the column marks the datasets that hold `value` in `column`. With
    no value, it marks the datasets that record a value set for `column`. No column
    name holds a tab, so the first tab of a label ends the column name.
    """
    return column if value is None else f"{column}\t{value}"


def _name(value: object) -> bool:
    return isinstance(value, str) and bool(value)


def validate_manifest(obj: object) -> Manifest:
    """Return `obj` as a manifest, or raise `ReleaseError` with the cause.

    A manifest comes from a file, which is external input, so this function checks
    its type at run time. The manifest must have exactly the fields of `Manifest`,
    and `version` must be `MANIFEST_VERSION`.
    """
    if not isinstance(obj, dict):
        raise ReleaseError(
            f"a release manifest is a JSON object, not {type(obj).__name__}"
        )
    fields = set(Manifest.__annotations__)
    if set(obj) != fields:
        missing, extra = sorted(fields - set(obj)), sorted(set(obj) - fields)
        raise ReleaseError(f"manifest fields: missing {missing}, unknown {extra}")
    version = obj["version"]
    if type(version) is not int or version != MANIFEST_VERSION:
        raise ReleaseError(
            f"manifest version {version!r}; this SDK reads {MANIFEST_VERSION}"
        )
    if not _name(obj["release"]):
        raise ReleaseError(f"manifest release is {obj['release']!r}, not a name")
    versions = obj["gene_reference_version"]
    if not isinstance(versions, dict) or not all(
        _name(organism) and _name(reference) for organism, reference in versions.items()
    ):
        raise ReleaseError(
            "manifest gene_reference_version must map each organism to a version"
        )
    stores = obj["stores"]
    if not isinstance(stores, list) or not all(
        isinstance(store, dict)
        and set(store) == {"dataset_version_id"}
        and _name(store["dataset_version_id"])
        for store in stores
    ):
        raise ReleaseError(
            "manifest stores must be a list of objects with one dataset_version_id each"
        )
    files = obj["files"]
    if not isinstance(files, dict) or not all(
        _name(path) and isinstance(digest, str) and _SHA256.fullmatch(digest)
        for path, digest in files.items()
    ):
        raise ReleaseError("manifest files must map each path to a SHA-256 in hex")
    return cast("Manifest", obj)


def _directory(source: str) -> str:
    """The directory of the manifest `source`."""
    if catalog.is_remote(source):
        return source.rpartition("/")[0]
    return str(pathlib.Path(source).parent)


def _strings(values: list[Any]) -> list[str | None]:
    return [None if value is None else str(value) for value in values]


def _part_files(manifest: Manifest, organism: str, parts: Sequence[str]) -> list[str]:
    """The files of the arrays under `parts` of the store of `organism`.

    The manifest lists each file of the store. The root `zarr.json` describes each
    array, so the SDK reads no other `zarr.json`.
    """
    prefixes = tuple(f"{store_name(organism)}/{part}/" for part in parts)
    return [
        name
        for name in manifest["files"]
        if name.startswith(prefixes) and not name.endswith("/zarr.json")
    ]


def _verified(
    source: str, manifest: Manifest, names: Sequence[str]
) -> dict[str, bytes]:
    """The content of the files `names` of the release, each checked against the manifest.

    The SHA-256 of each file must be the digest that the manifest pins for it.
    """
    try:
        contents = catalog.read_files(_directory(source), names)
    except FileNotFoundError as e:
        raise ReleaseError(
            f"{source}: the release lacks a file that the manifest pins: {e}"
        ) from e
    for name, content in contents.items():
        digest = hashlib.sha256(content).hexdigest()
        pinned = manifest["files"][name]
        if digest != pinned:
            raise ReleaseError(
                f"{source}: {name} has the SHA-256 {digest}, "
                f"and the manifest pins {pinned}"
            )
    return contents


def _group(organism: str, root: bytes, files: Mapping[str, bytes]) -> zarr.Group:
    """The store of `organism` as a group that reads the checked content in memory.

    `root` is the content of the root `zarr.json` of the store. `files` holds the
    content of the other files that a read needs, by their paths in the release. A
    store without consolidated metadata raises ValueError.
    """
    prefix = f"{store_name(organism)}/"
    buffers: dict[str, zarr.buffer.cpu.Buffer] = {
        name.removeprefix(prefix): zarr.buffer.cpu.Buffer.from_bytes(content)
        for name, content in files.items()
        if name.startswith(prefix)
    }
    buffers["zarr.json"] = zarr.buffer.cpu.Buffer.from_bytes(root)
    store = zarr.storage.MemoryStore(cast("Any", buffers), read_only=True)
    return zarr.open_group(store, mode="r", use_consolidated=True)


def _rows(group: zarr.Group) -> tuple[pd.DataFrame, list[str]]:
    """The catalog rows of one store, as `catalog.load` gives them, and the labels.

    `obs` supplies the columns with one value for each dataset. The value set
    matrix supplies each column of `catalog.INDEXED`. A cell is an array of the values
    that the dataset holds, in sorted order. A cell is None for a dataset that records
    no value set.
    """
    obs = read_elem(group["obs"])
    if not isinstance(obs, pd.DataFrame):
        raise TypeError(f"obs is {type(obs).__name__}, and not an encoded dataframe")
    sets = np.asarray(read_elem(group[f"obsm/{VALUE_SETS}"]))
    names = np.asarray(read_elem(group[f"uns/{VALUE_SET_LABELS}"]))
    labels = [str(name) for name in names]
    if sets.dtype != np.bool_ or sets.shape != (len(obs), len(labels)):
        raise ValueError(
            f"the value set matrix is {sets.dtype} of shape {sets.shape}, and the "
            f"store holds {len(obs)} datasets and {len(labels)} labels"
        )
    flags: dict[str, int] = {}
    held: dict[str, list[int]] = {column: [] for column in catalog.INDEXED}
    for position, name in enumerate(labels):
        column, tab, _ = name.partition("\t")
        if column not in held:
            raise ValueError(f"the label {name!r} names no indexed column")
        if tab:
            held[column].append(position)
        else:
            flags[column] = position
    frame = obs.reset_index(names="dataset_id")
    for column, positions in held.items():
        values = np.array(
            [labels[p].partition("\t")[2] for p in positions], dtype=object
        )
        datasets, picked = np.nonzero(sets[:, positions])
        ends = np.cumsum(np.bincount(datasets, minlength=len(obs)))
        cells = np.split(values[picked], ends[:-1])
        # A store without the flag column of `column` records no value set for it.
        recorded = sets[:, flags[column]] if column in flags else [False] * len(obs)
        frame[column] = pd.Series(
            [cell if has else None for cell, has in zip(cells, recorded, strict=True)],
            dtype=object,
        )
    return frame, labels


def _counts(
    group: zarr.Group, labels: Sequence[str], version_ids: np.ndarray
) -> pd.DataFrame:
    """The cell count entries of one store, as `catalog.load_counts` gives them.

    A store without the cell count matrix raises ValueError, as a catalog without
    the `cell_counts` column does.
    """
    path = f"uns/{CELL_COUNTS}"
    if path not in group:
        raise ValueError(
            "the release has no cell counts; build it again from a catalog that "
            f"has the {catalog.COUNTS} column"
        )
    table = np.asarray(read_elem(group[path]))
    if (
        table.ndim != 2
        or table.shape[1] != len(COUNT_COLUMNS)
        or table.dtype.kind != "i"
    ):
        raise ReleaseError(
            f"the cell count matrix is {table.dtype} of shape {table.shape}, and "
            f"its columns are {COUNT_COLUMNS}"
        )
    datasets, codes = table[:, 0], table[:, 1:-2]
    if len(table) and (
        datasets.min() < 0
        or datasets.max() >= len(version_ids)
        or codes.min() < -1
        or codes.max() >= len(labels)
    ):
        raise ReleaseError(
            "the cell count matrix names a dataset or a label that the store "
            "does not hold"
        )
    # The code -1 of a null indexes the None at the end.
    values = np.array(
        [name.partition("\t")[2] for name in labels] + [None], dtype=object
    )
    frame = pd.DataFrame({"dataset_version_id": version_ids[datasets]})
    for position, column in enumerate(catalog.COUNTED, start=1):
        frame[column] = values[table[:, position]]
    frame["is_primary_data"] = table[:, -2].astype(bool)
    frame["n_cells"] = table[:, -1]
    return frame


# `open_manifest` keeps three values of the store of each organism for the read of the
# cell counts. The values are the content of the root `zarr.json`, the labels, and the
# `dataset_version_id` values.
_Kept = dict[str, tuple[bytes, list[str], np.ndarray]]


def _read_counts(source: str, manifest: Manifest, kept: _Kept) -> pd.DataFrame:
    """The cell count entries of the release, from the store of each organism."""
    part = (f"uns/{CELL_COUNTS}",)
    names = [
        name for organism in kept for name in _part_files(manifest, organism, part)
    ]
    contents = _verified(source, manifest, names)
    frames = []
    for organism, (root, labels, version_ids) in kept.items():
        try:
            group = _group(organism, root, contents)
            frames.append(_counts(group, labels, version_ids))
        except ReleaseError as e:
            raise ReleaseError(f"{source}: {store_name(organism)}: {e}") from e
    return pd.concat(frames, ignore_index=True)


def open_manifest(
    source: str, raw: bytes
) -> tuple[Manifest, pd.DataFrame, Callable[[], pd.DataFrame]]:
    """The manifest in `raw`, the catalog rows that it pins, and a read of the cell counts.

    `raw` is the content of `source`. The rows come from the store of each organism
    in the directory of `source`, as `catalog.load` gives the rows of a catalog. The
    third value is a function that reads the cell count entries, as
    `catalog.load_counts` gives them.

    The manifest must pin one store for each organism that it names, and no other
    store. The SHA-256 of each file that the SDK reads must be the digest in the
    manifest. Each store must hold the catalog rows of its organism, and the rows
    must name the stores of the manifest. The rows of each organism must record the
    one gene reference version that the manifest gives for that organism. Each
    failure raises `ReleaseError`, and the message names `source`.
    """
    try:
        manifest = validate_manifest(json.loads(raw))
    except ValueError as e:
        raise ReleaseError(
            f"{source} is not a catalog and not a release manifest: {e}"
        ) from e
    versions = manifest["gene_reference_version"]
    roots = {organism: f"{store_name(organism)}/zarr.json" for organism in versions}
    pinned = sorted(name for name in manifest["files"] if _STORE_ROOT.fullmatch(name))
    if not roots or pinned != sorted(roots.values()):
        raise ReleaseError(
            f"{source}: the manifest gives the gene reference versions {versions}, "
            f"and it pins the stores {pinned}"
        )
    names = list(roots.values())
    for organism in versions:
        names += _part_files(manifest, organism, _ROW_PARTS)
    contents = _verified(source, manifest, names)

    frames = []
    kept: _Kept = {}
    for organism, root in roots.items():
        try:
            rows, labels = _rows(_group(organism, contents[root], contents))
            version_ids = rows["dataset_version_id"].astype(str).to_numpy()
            if set(rows["organism"].astype(str)) != {organism}:
                raise ValueError(f"a row records another organism than {organism}")
        except (KeyError, ValueError, TypeError, OSError) as e:
            # zarr and anndata raise these errors for content that is not a store.
            raise ReleaseError(
                f"{source}: {store_name(organism)} does not hold the catalog rows "
                f"of {organism}: {e!r}"
            ) from e
        frames.append(rows)
        kept[organism] = (contents[root], labels, version_ids)
    frame = pd.concat(frames, ignore_index=True)

    stored = sorted(str(v) for v in frame["dataset_version_id"])
    if stored != sorted(store["dataset_version_id"] for store in manifest["stores"]):
        raise ReleaseError(
            f"{source}: the rows of the release are not the stores of the manifest"
        )
    # A row that records no version gives None, which no manifest holds. The SDK
    # compares each other value as a string, because the release builder writes it as a
    # string into the manifest.
    found: dict[str | None, set[str | None]] = {}
    for organism_of_row, version in zip(
        _strings(catalog.recorded(frame, "organism")),
        _strings(catalog.recorded(frame, "gene_reference_version")),
        strict=True,
    ):
        found.setdefault(organism_of_row, set()).add(version)
    if found != {organism: {version} for organism, version in versions.items()}:
        listing = {o: sorted(found[o], key=str) for o in sorted(found, key=str)}
        raise ReleaseError(
            f"{source}: the rows of the release record the gene reference versions "
            f"{listing}, and the manifest gives {versions}"
        )
    return manifest, frame, functools.partial(_read_counts, source, manifest, kept)
