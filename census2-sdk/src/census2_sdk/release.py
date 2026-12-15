"""A release: one directory that fixes the catalog of the Census at one point in time.

The release builder writes the directory (design 3.3). It contains one AnnData-Zarr
store per organism, at `store_name`, and a manifest, `MANIFEST_NAME`. The manifest is
the last file written, so a directory with a manifest is a complete release.

`open_census` accepts a manifest as a source (design 4.1). `open_manifest` reads the
catalog of the release from the organism stores and checks it against the manifest. From
there the SDK queries a release the same way it queries a catalog.

A release uses one gene reference version per organism, and the manifest lists it
(design 1.5). Every dataset in the release is expected to carry that version. The SDK
checks this when it opens a release, and the release builder checks it when it builds
one.

Each organism store describes the datasets of that organism in three places:

- `obs` has one row per dataset, indexed by `dataset_id`. Every catalog field with a
  single value per dataset is a column here. A field that is empty for every dataset
  is left out.
- `obsm[VALUE_SETS]` is a boolean matrix with one row per dataset. It records which
  values each dataset contains for the columns of `catalog.INDEXED`, and
  `uns[VALUE_SET_LABELS]` names the matrix columns. A `<column>\\t<value>` label marks
  the datasets that contain that value. A bare `<column>` label marks the datasets
  whose values for that column are known. A filter on that column keeps a dataset with
  unknown values and excludes a dataset with a known empty set (design 2.2).
- `uns[CELL_COUNTS]` is an integer matrix with one row per cell count entry and the
  columns `COUNT_COLUMNS`. `dataset` is the dataset's row number in `obs`. Each counted
  column stores the position of the value's label in `uns[VALUE_SET_LABELS]`, and -1
  stands for a null. The matrix is present when the catalog has cell counts.

`uns[CELL_OBS_SCHEMA]` describes the cell-level `obs` of the dataset stores. It is a
table with one row per `obs` column, in column order. The index is the column name, and
`type` is the column type in the store format: `category`, `bool`, `string`, `int64`, or
`float64`. The SDK reads the table for a result without a cell.

`X` is the presence matrix: one row per dataset, one column per gene, and True where
the dataset measured the gene. `var` is indexed by `feature_id` and holds the columns
`GENE_TOTALS`, which are totals over the datasets of the organism.

Each array in `obs`, `obsm`, and `uns` is a single chunk, so it is a single file. zarr
writes that file only when the chunk contains something other than the fill value. The
store has consolidated metadata, which means the root `zarr.json` describes every array.
So the SDK reads the root `zarr.json` plus one file per array it needs, all at the same
time.

`open_manifest` reads `obs` and the value sets, and it returns a `Release`. The SDK
reads each other part through the `Release`, when a call needs it: the cell counts,
`var`, `X`, and the schema of the cell `obs`.

The manifest is UTF-8 JSON, and `Manifest` declares its fields. `validate_manifest`
checks them. The design record reserves the manifest format (design section 8), so these
fields are the format of `MANIFEST_VERSION`.

The manifest lists the SHA-256 of every file in the organism stores, and the SDK
verifies each file it reads. For a dataset store, the manifest fixes the identity only,
which is the `dataset_version_id`. A content digest and a `writer_version` can join the
manifest when the stores or the catalog start to record them.
"""

import hashlib
import json
import pathlib
import re
from collections.abc import Callable, Mapping, Sequence
from typing import Any, NamedTuple, TypedDict, TypeVar, cast

import numpy as np
import pandas as pd
import zarr
import zarr.buffer.cpu
import zarr.storage
from anndata.io import read_elem

from census2_sdk import catalog
from census2_sdk.store_format import ColType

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
# The columns of `var`. `nnz` is the number of cells with a nonzero count of the gene.
# `n_measured_obs` is the number of cells of the datasets that measured the gene.
GENE_TOTALS = ("nnz", "n_measured_obs")
# The columns of the cell count matrix.
COUNT_COLUMNS = ("dataset", *catalog.COUNTED, "is_primary_data", "n_cells")

_SHA256 = re.compile(r"[0-9a-f]{64}")
# The root metadata file of the store of an organism, as a path in the release.
_STORE_ROOT = re.compile(rf"{STORE_DIRECTORY}/[^/]+\.zarr/zarr\.json")
# The parts of an organism store that `open_manifest` reads: the catalog without the
# cell counts.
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
    # One entry for each dataset of the release.
    stores: list[StoreEntry]
    # The SHA-256 of each other file of the release, in hex. The key is the path of
    # the file in the release directory.
    files: dict[str, str]


class ReleaseError(ValueError):
    """A release that fails the checks of the SDK.

    Either the manifest is malformed, or a file of the release is missing or differs
    from the manifest.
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


def _path_in_release(value: object) -> bool:
    """True for a relative path of plain names, which stays inside the release directory."""
    return (
        isinstance(value, str)
        and "\\" not in value
        and all(part not in ("", ".", "..") for part in value.split("/"))
    )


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
        _path_in_release(path) and isinstance(digest, str) and _SHA256.fullmatch(digest)
        for path, digest in files.items()
    ):
        raise ReleaseError(
            "manifest files must map each path in the release directory to a SHA-256 "
            "in hex"
        )
    return cast("Manifest", obj)


def _directory(source: str) -> str:
    """The directory of the manifest `source`.

    A local directory comes back as an absolute path, so a later read finds the
    release from any working directory.
    """
    if catalog.is_remote(source):
        return source.rpartition("/")[0]
    return str(pathlib.Path(source).absolute().parent)


def _strings(values: list[Any]) -> list[str | None]:
    return [None if value is None else str(value) for value in values]


def _part_files(manifest: Manifest, organism: str, parts: Sequence[str]) -> list[str]:
    """The files that hold the arrays under `parts` in the `organism` store.

    The manifest lists every file of the store. The root `zarr.json` already describes
    each array, so this function returns the chunk files and leaves the other
    `zarr.json` files out.
    """
    prefixes = tuple(f"{store_name(organism)}/{part}/" for part in parts)
    return [
        name
        for name in manifest["files"]
        if name.startswith(prefixes) and not name.endswith("/zarr.json")
    ]


def _verified(
    source: str, directory: str, manifest: Manifest, names: Sequence[str]
) -> dict[str, bytes]:
    """Read the files `names` of the release and verify each one.

    A file passes when its SHA-256 equals the digest that the manifest lists for it.
    """
    try:
        contents = catalog.read_files(directory, names)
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
    """The `organism` store as a zarr group that reads the verified content from memory.

    `root` is the content of the store's root `zarr.json`. `files` holds the content of
    the other files that a read needs, keyed by their paths in the release. The store is
    expected to have consolidated metadata, and zarr raises ValueError when it is
    absent.
    """
    prefix = f"{store_name(organism)}/"
    buffers: dict[str, zarr.buffer.cpu.Buffer] = {
        name.removeprefix(prefix): zarr.buffer.cpu.Buffer.from_bytes(content)
        for name, content in files.items()
        if name.startswith(prefix)
    }
    buffers["zarr.json"] = zarr.buffer.cpu.Buffer.from_bytes(root)
    store = zarr.storage.MemoryStore(cast("Any", buffers), read_only=True)
    return zarr.open_group(
        store, mode="r", use_consolidated=True, zarr_format=catalog.ZARR_FORMAT
    )


def _rows(group: zarr.Group) -> tuple[pd.DataFrame, list[str]]:
    """The catalog of one organism store, as `catalog.load` returns it, and the labels.

    `obs` supplies the columns with a single value per dataset. The value set matrix
    supplies each column of `catalog.INDEXED`. For each dataset, the cell is the sorted
    array of its values, or None when the values are unknown.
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
        # Without a flag column for `column`, its values count as unknown for every
        # dataset.
        recorded = sets[:, flags[column]] if column in flags else [False] * len(obs)
        frame[column] = pd.Series(
            [cell if has else None for cell, has in zip(cells, recorded, strict=True)],
            dtype=object,
        )
    return frame, labels


def _counts(
    group: zarr.Group, labels: Sequence[str], version_ids: np.ndarray
) -> pd.DataFrame:
    """The cell count entries of one organism store, as `catalog.load_counts` returns them.

    The function expects the cell count matrix in the store. When the matrix is absent
    it raises ValueError, the same error that `catalog.load_counts` raises for a catalog
    with no `cell_counts` column.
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
    # A code is a position in the labels of every column, so the range check passes a
    # label of another column. The `None` is the column of the code -1.
    owners = np.array(
        [name.partition("\t")[0] if "\t" in name else None for name in labels] + [None]
    )
    for position, column in enumerate(catalog.COUNTED, start=1):
        named = owners[table[:, position]]
        if ((named != column) & (table[:, position] >= 0)).any():
            raise ReleaseError(
                f"the cell count matrix gives the column {column} a label of "
                "another column"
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


class _Kept(NamedTuple):
    """What `open_manifest` keeps of one organism store for the later reads."""

    # The content of the root `zarr.json`.
    root: bytes
    # The labels of the value set matrix.
    labels: list[str]
    # The `dataset_version_id` and the `dataset_id` of each dataset, in `obs` order.
    version_ids: np.ndarray
    dataset_ids: np.ndarray


def _read_counts(
    source: str, directory: str, manifest: Manifest, kept: Mapping[str, _Kept]
) -> pd.DataFrame:
    """The cell count entries of the release, from the store of each organism."""
    part = (f"uns/{CELL_COUNTS}",)
    names = [
        name for organism in kept for name in _part_files(manifest, organism, part)
    ]
    contents = _verified(source, directory, manifest, names)
    frames = []
    for organism, store in kept.items():
        try:
            group = _group(organism, store.root, contents)
            frames.append(_counts(group, store.labels, store.version_ids))
        except ReleaseError as e:
            raise ReleaseError(f"{source}: {store_name(organism)}: {e}") from e
    return pd.concat(frames, ignore_index=True)


def _gene_totals(group: zarr.Group) -> pd.DataFrame:
    """The `var` of one organism store: the columns `GENE_TOTALS`, indexed by `feature_id`."""
    var = read_elem(group["var"])
    if not isinstance(var, pd.DataFrame):
        raise TypeError(f"var is {type(var).__name__}, and not an encoded dataframe")
    dtypes = {name: str(dtype) for name, dtype in var.dtypes.items()}
    if dtypes != dict.fromkeys(GENE_TOTALS, "int64"):
        raise ValueError(
            f"var has the columns {dtypes}, and the store format gives it the int64 "
            f"columns {GENE_TOTALS}"
        )
    return var


def _presence(group: zarr.Group, dataset_ids: np.ndarray) -> pd.DataFrame:
    """The presence matrix of one organism store, with a row for each of `dataset_ids`."""
    genes = _gene_totals(group).index
    flags = np.asarray(read_elem(group["X"]))
    if flags.dtype != np.bool_ or flags.shape != (len(dataset_ids), len(genes)):
        raise ValueError(
            f"X is {flags.dtype} of shape {flags.shape}, and the store holds "
            f"{len(dataset_ids)} datasets and {len(genes)} genes"
        )
    return pd.DataFrame(flags, index=dataset_ids, columns=genes.rename(None))


def _cell_obs_schema(group: zarr.Group) -> tuple[tuple[str, ColType], ...]:
    """The columns of the `obs` of the dataset stores, in order, each with its type."""
    table = read_elem(group[f"uns/{CELL_OBS_SCHEMA}"])
    if not isinstance(table, pd.DataFrame) or list(table.columns) != ["type"]:
        raise TypeError(
            "the schema of the cell obs is not a table with one type column"
        )
    # `ColType` raises ValueError for a type outside the store format.
    return tuple(
        (str(name), ColType(str(kind))) for name, kind in table["type"].items()
    )


_T = TypeVar("_T")


class Release:
    """An opened release: the reads that the SDK makes after `open_manifest`.

    Each read gets the files of one part of an organism store and verifies them
    against the manifest. A file that is absent or changed raises `ReleaseError`, and
    so does a part that does not have the form of the store format. The message names
    the source and the store.
    """

    def __init__(
        self, source: str, directory: str, manifest: Manifest, kept: Mapping[str, _Kept]
    ) -> None:
        self._source = source
        self._directory = directory
        self._manifest = manifest
        self._kept = kept
        self._totals: dict[str, pd.DataFrame] = {}

    def counts(self) -> pd.DataFrame:
        """The cell count entries of the release, as `catalog.load_counts` returns them."""
        return _read_counts(self._source, self._directory, self._manifest, self._kept)

    def _read(
        self, organism: str, parts: Sequence[str], read: Callable[[zarr.Group], _T]
    ) -> _T:
        """Apply `read` to the `organism` store, with the verified files of `parts`."""
        names = _part_files(self._manifest, organism, parts)
        contents = _verified(self._source, self._directory, self._manifest, names)
        try:
            return read(_group(organism, self._kept[organism].root, contents))
        except (KeyError, ValueError, TypeError, OSError) as e:
            # zarr and anndata raise these errors for content that is not a store.
            raise ReleaseError(
                f"{self._source}: {store_name(organism)} does not hold {parts} in "
                f"the form of the store format: {e!r}"
            ) from e

    def gene_totals(self, organism: str) -> pd.DataFrame:
        """The totals of each gene of `organism` over the datasets of the release.

        The frame is indexed by `feature_id`, in the gene order of the dataset stores,
        and it has the columns `GENE_TOTALS`. The release keeps the frame after the
        first read, and each call returns a copy.
        """
        if organism not in self._totals:
            self._totals[organism] = self._read(organism, ("var",), _gene_totals)
        return self._totals[organism].copy()

    def presence(self, organism: str) -> pd.DataFrame:
        """The genes that each dataset of `organism` measured, as a boolean frame.

        The frame has one row per dataset, in the order of the catalog of the release,
        and the index is the `dataset_id`. It has one column per gene, in the order of
        `gene_totals`, and the column labels are the `feature_id`s.
        """
        dataset_ids = self._kept[organism].dataset_ids
        return self._read(
            organism, ("X", "var"), lambda group: _presence(group, dataset_ids)
        )

    def cell_obs_schema(self, organism: str) -> tuple[tuple[str, ColType], ...]:
        """The `obs` columns of the dataset stores of `organism`, each with its type.

        The columns are in the order of the stores, in the form of
        `store_format.OBS_COLUMNS`.
        """
        return self._read(organism, (f"uns/{CELL_OBS_SCHEMA}",), _cell_obs_schema)


def open_manifest(source: str, raw: bytes) -> tuple[Manifest, pd.DataFrame, Release]:
    """Open the release that the manifest in `raw` describes.

    Return three things: the manifest, the catalog of the release as a frame, and the
    `Release` that makes the later reads. `raw` is the content of `source`. The frame
    has the form that `catalog.load` returns, and it comes from the organism stores in
    the directory of `source`.

    The function expects a consistent release:

    - The manifest lists exactly one store for each organism that it names.
    - Every file that the SDK reads has the SHA-256 that the manifest lists.
    - Each organism store describes the datasets of its own organism.
    - The datasets in the stores are the datasets that the manifest lists.
    - Every dataset carries the gene reference version that the manifest lists for its
      organism.

    A release that breaks one of these expectations raises `ReleaseError`, and the
    message names `source`.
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
    # The directory is fixed here, so the later read of the cell counts uses it too.
    directory = _directory(source)
    names = list(roots.values())
    for organism in versions:
        names += _part_files(manifest, organism, _ROW_PARTS)
    contents = _verified(source, directory, manifest, names)

    frames = []
    kept: dict[str, _Kept] = {}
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
        dataset_ids = rows["dataset_id"].astype(str).to_numpy()
        kept[organism] = _Kept(contents[root], labels, version_ids, dataset_ids)
    frame = pd.concat(frames, ignore_index=True)

    stored = sorted(str(v) for v in frame["dataset_version_id"])
    if stored != sorted(store["dataset_version_id"] for store in manifest["stores"]):
        raise ReleaseError(
            f"{source}: the rows of the release are not the stores of the manifest"
        )
    # The versions are compared as strings, because the release builder writes them into
    # the manifest as strings. A dataset with a missing version shows up as None and
    # fails the comparison.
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
    return manifest, frame, Release(source, directory, manifest, kept)
