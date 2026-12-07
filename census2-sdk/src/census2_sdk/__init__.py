"""Query Census 2 stores through a catalog and return one AnnData.

The SDK runs on the user's machine. It reads the catalog and excludes the datasets that
cannot match. It then opens the remaining stores and concatenates the selected cells by
gene position (design 4.1 to 4.4).

    import census2_sdk
    import narwhals as nw

    census = census2_sdk.open_census(sources=["catalog.parquet"])
    lung = nw.col("tissue") == "lung"
    adata = census.get_anndata("homo_sapiens", lung & (nw.col("nnz") >= 500))

A source is a catalog or the manifest of a release. A manifest pins a snapshot of the
catalog, and the SDK queries that snapshot as it queries a catalog. Thus a release and
a catalog compose in one call. `census2_sdk.release` defines the manifest.

The filter
----------
`obs_filter` is any boolean Narwhals expression on the `obs` columns, or None for
every cell. `census2_sdk.schema` names the columns. The SDK keeps a cell where the
expression is true. Narwhals follows SQL's three-valued logic: a comparison with a
null gives null, `~` of a null is null, and a cell whose result is null stays out.

The core of the SDK is untyped and complete. It has no query class and no expression
helpers, and each capability below works for an expression that a user writes by hand
with `nw.col`. Before it reads a store, the SDK plans the filter
(`census2_sdk.filter_expr`):

- It finds the columns that the filter reads. From each store, it reads only these
  columns first, a categorical column as its codes (`census2_sdk.obs_read`). A store
  that keeps no cell stops there, and reads no other column and no `X`.
- It evaluates the filter on the value sets of each catalog row
  (`census2_sdk.value_sets`). This test excludes a dataset where no cell can match, and
  proves a dataset whole where every cell matches. A whole store reads no filter
  column. The test also prunes `|` and `~`.

A filter that the plan cannot fully read, such as one with `nw.all()` or `is_null`,
gives the same result, but slower: the SDK reads every `obs` column, or it keeps every
dataset without the catalog test. A filter column that a store does not hold raises
ValueError. A filter that is not a `narwhals.Expr` raises TypeError.

The result
----------
The result carries the counts in `X` and the pinned gene reference as `var`. Its `obs`
has the columns that all stores with a selected cell hold. A categorical column has
only the categories that the selected cells use. `uns["census2"]` has the sources, the
releases among them, the number of catalog rows for the organism, the number of
stores opened, and the number of them that the catalog proved whole. The cell key
`(dataset_id, observation_joinid)` is in `obs`, and `obs_names` is
`<dataset_id>_<observation_joinid>`. When no cell matches, `get_anndata` returns None.

The stores hold only the counts. `layers=["normalized"]` adds the Census 1
normalized values in `layers["normalized"]`, calculated on read.

The writer projects each store onto the reference. Thus every selected store has
the same genes in `var`. The SDK checks that every store has the same gene identifiers
in the same order, and concatenates by position. A store's `var` also marks the
dataset's assayed genes in a `measured` column, and the result leaves that column out,
because the result spans datasets.

Genes and columns
-----------------
`var_filter` selects genes with a boolean Narwhals expression on the `var` columns.
The SDK evaluates it once for each query. `column_names` names the `obs` columns of
the result, and the SDK reads only these columns and the columns that the read
needs.

    genes = nw.col("feature_name").is_in(["CD4", "CD8A"])
    adata = census.get_anndata(
        "homo_sapiens", lung, var_filter=genes, column_names=["cell_type"]
    )

Other calls
-----------
`get_obs` returns the `obs` of the selected cells as a DataFrame. It reads no `X`,
and `column_names` limits the columns that it reads.

    obs = census.get_obs("homo_sapiens", lung, column_names=["sex"])

`get_var` returns the `var` of an organism, which is the pinned gene reference as the
stores hold it. It reads one store, and it takes the same `var_filter`.

    var = census.get_var("homo_sapiens", genes)

`get_presence_matrix` returns the genes that each dataset of an organism measured, as
a boolean DataFrame of `dataset_id` by `feature_id`. It opens every store of the
organism.

    presence = census.get_presence_matrix("homo_sapiens")

`count_cells` counts the selected cells and opens no store. It evaluates the filter
on the cell counts that each catalog row holds. Its filter takes the columns of
`catalog.COUNTED`, `dataset_id`, and `is_primary_data`.

    n = census.count_cells("homo_sapiens", nw.col("cell_type") == "neutrophil")

Each store's `obs` holds `dataset_id`, which the writer adds. The SDK refuses a
store whose `dataset_id` differs from the dataset of its catalog row.
"""

import hashlib
import io
import os
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any, cast

import anndata
import narwhals as nw
import numpy as np
import pandas as pd
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import scipy.sparse as sp
import zarr
from anndata.io import read_elem, sparse_dataset

from census2_sdk import catalog as _catalog
from census2_sdk import filter_expr, obs_read
from census2_sdk import normalize as _normalize
from census2_sdk import release as _release
from census2_sdk import value_sets as _value_sets
from census2_sdk.catalog import open_store, unrecorded
from census2_sdk.filter_expr import Analysis
from census2_sdk.gene_reference import ORGANISMS
from census2_sdk.schema import MEASURED_COLUMN

__all__ = [
    "Census",
    "SourceConflict",
    "open_census",
]

PathLike = str | os.PathLike[str]


class SourceConflict(ValueError):
    """The sources or the selected stores do not compose (design 4.3, 4.4)."""


class Census:
    """`Census` holds a set of opened sources.

    Each call to `get_anndata`, `get_obs`, `get_var`, `get_presence_matrix`, or
    `count_cells` runs one query over them.
    """

    def __init__(self, sources: Sequence[PathLike]) -> None:
        self.sources = [str(s) for s in sources]
        self._counts: pd.DataFrame | None = None
        # The name of each release among the sources, and the SHA-256 of its manifest.
        self.releases: dict[str, str] = {}
        # One read per catalog, so that the rows and the counts come from one version.
        self._contents: list[io.BytesIO] = []
        for source in self.sources:
            content = _catalog.read(source)
            # A Parquet file starts with this magic number. Other content must be
            # a release manifest, and the catalog is then the snapshot that it pins.
            if not content.getvalue().startswith(b"PAR1"):
                raw = content.getvalue()
                manifest, content = _release.open_manifest(source, raw)
                name = manifest["release"]
                if name in self.releases:
                    raise SourceConflict(
                        f"the release {name!r} occurs in more than one source"
                    )
                self.releases[name] = hashlib.sha256(raw).hexdigest()
            self._contents.append(content)
        frames = []
        for source, content in zip(self.sources, self._contents, strict=True):
            frame = _catalog.load(content)
            frame["source"] = source
            frames.append(frame)
        self.catalog = pd.concat(frames, ignore_index=True)
        dupes = self.catalog[self.catalog.duplicated("dataset_id", keep=False)]
        if len(dupes):
            listing = dupes.groupby("dataset_id")["source"].agg(sorted).to_dict()
            raise SourceConflict(
                f"a dataset_id occurs in more than one source: {listing}"
            )

    def get_anndata(
        self,
        organism: str,
        obs_filter: nw.Expr | None = None,
        *,
        var_filter: nw.Expr | None = None,
        column_names: Sequence[str] | None = None,
        layers: Sequence[str] = (),
        max_workers: int = 1,
    ) -> anndata.AnnData | None:
        """Return the cells of `organism` where `obs_filter` is true, as one AnnData.

        `obs_filter` is a boolean Narwhals expression, or None for every cell.
        Return None when no cell matches, whether or not the catalog excluded
        every store.

        `var_filter` is a boolean Narwhals expression on the `var` columns, or None
        for every gene. The result holds the genes where it is true, in reference
        order. The SDK evaluates it once, on the `var` of the first store that the
        catalog keeps (see `get_var`). It reads the whole rows of `X` from each store, calculates
        the layers, and then keeps the columns of the selected genes.

        `column_names` names the `obs` columns of the result, as in `get_obs`.

        `layers` names the layers to add next to the counts. The one layer is
        `normalized`, which the SDK calculates from the counts with the Census 1
        algorithm, without its rounding (`census2_sdk.normalize`). It reads
        `assay_ontology_term_id`, whether or not `column_names` names it.

        `max_workers` is the largest number of stores that the SDK reads at the
        same time, and it must be a positive integer. The result is the same for
        every allowed value: the stores keep their catalog order.
        """
        unknown = sorted(set(layers) - {"normalized"})
        if unknown:
            raise ValueError(f"no layer {unknown}; the one layer is 'normalized'")
        expr, analysis = obs_filter, _plan(obs_filter)
        rows = self._candidates(organism, expr, analysis)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        bucket_clients = _catalog.clients(rows["store_uri"].astype(str))
        var, genes = None, None
        if var_filter is not None and records:
            # A var filter column that var does not hold raises before a store read.
            var = _read_var(records[0], bucket_clients)
            genes = _select_var(var, var_filter)
            var = var.iloc[genes]
        # The default is one store at a time. Raise it after the store-count benchmark.
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            parts = list(
                pool.map(
                    lambda row: _read_store(
                        row, expr, analysis, layers, bucket_clients, genes, column_names
                    ),
                    records,
                )
            )
        kept = [(p, r) for p, r in zip(parts, records, strict=True) if p is not None]
        if not kept:
            return None
        names = [p.var_names for p, _ in kept]
        uris = [str(r["store_uri"]) for _, r in kept]
        if var is not None:
            names, uris = [var.index, *names], [str(records[0]["store_uri"]), *uris]
        _check_var(names, uris)
        result = anndata.concat([p for p, _ in kept], join="inner")
        if not result.obs_names.is_unique:
            raise SourceConflict("the cell key is not unique across the result")
        # Each part carries only the var index. The stores record one reference
        # version and one index, so one store supplies the var columns.
        result.var = _read_var(kept[0][1], bucket_clients) if var is None else var
        result.uns["census2"] = {
            "sources": self.sources,
            "releases": dict(self.releases),
            "stores_in_catalog": int((self.catalog["organism"] == organism).sum()),
            "stores_opened": len(rows),
            "stores_whole": int(rows["whole"].sum()),
        }
        return result

    def get_obs(
        self,
        organism: str,
        obs_filter: nw.Expr | None = None,
        *,
        column_names: Sequence[str] | None = None,
        max_workers: int = 1,
    ) -> pd.DataFrame | None:
        """Return the `obs` of the selected cells of `organism`, without a read of `X`.

        The frame equals the `obs` of the result of `get_anndata` for the same
        filter. It has the same cells and the same index, and the SDK applies the
        same checks. Return None when no cell matches.

        `column_names` names the columns of the result, in that order. From each
        store, the SDK then reads only these columns, the filter columns,
        `dataset_id`, and `observation_joinid`. A store without a named column
        raises ValueError. Without `column_names`, the result has the columns that
        all stores with a selected cell hold.

        `max_workers` has the same function as in `get_anndata`.
        """
        expr, analysis = obs_filter, _plan(obs_filter)
        rows = self._candidates(organism, expr, analysis)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        bucket_clients = _catalog.clients(rows["store_uri"].astype(str))

        def read(row: dict[str, Any]) -> anndata.AnnData | None:
            group = _open_row_store(row, bucket_clients)
            read = _read_obs(group, row, expr, analysis, column_names)
            return None if read is None else anndata.AnnData(obs=read[0])

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            parts = [part for part in pool.map(read, records) if part is not None]
        if not parts:
            return None
        # `anndata.concat` gives the frame the dtypes of the `get_anndata` result.
        result = cast("pd.DataFrame", anndata.concat(parts, join="inner").obs)
        if not result.index.is_unique:
            raise SourceConflict("the cell key is not unique across the result")
        return result

    def get_var(self, organism: str, var_filter: nw.Expr | None = None) -> pd.DataFrame:
        """Return the `var` of `organism`: the pinned gene reference, as the stores hold it.

        The frame is the `var` of a `get_anndata` result. Every store of one organism
        holds the same reference (design 1.5), so the SDK reads the `var` of one
        store. The frame leaves out the `measured` column, which describes one dataset.

        `var_filter` is a boolean Narwhals expression on the `var` columns, or None
        for every gene. The frame then holds the genes where it is true. The filter
        can also read the index of `var` (the `feature_id`s), as the column `_index`.
        A filter column that `var` does not hold raises ValueError.

        Every catalog row of the organism must record the gene reference version
        that the SDK pins. Sources that hold no store of the organism raise
        ValueError.
        """
        rows = _catalog.organism_rows(self.catalog, organism)
        if not len(rows):
            raise ValueError(f"the sources hold no store of {organism}")
        _check_reference(rows, ORGANISMS[organism]["version"])
        row = cast("dict[str, Any]", rows.iloc[0].to_dict())
        var = _read_var(row, _catalog.clients([str(row["store_uri"])]))
        return var if var_filter is None else var.iloc[_select_var(var, var_filter)]

    def get_presence_matrix(
        self, organism: str, *, max_workers: int = 1
    ) -> pd.DataFrame:
        """Return the genes that each dataset of `organism` measured.

        The result is a boolean DataFrame. It has one row for each store of the
        organism, in catalog order, and the index is the `dataset_id`. It has one
        column for each gene of `get_var`, in reference order, and the column
        labels are the `feature_id`s. A value is True when the dataset measured
        the gene.

        The call opens every store of the organism, and it reads only the
        `measured` column of `var` from each. `get_var` supplies the genes, so the
        first store opens one more time. `max_workers` is the largest number of
        stores that the SDK reads at the same time.

        The SDK applies the checks of `get_var`. It also checks that each store
        holds one `measured` value for each gene of the reference. It does not
        compare the gene identifiers of each store.
        """
        genes = self.get_var(organism).index
        rows = _catalog.organism_rows(self.catalog, organism)
        uris = list(rows["store_uri"].astype(str))
        bucket_clients = _catalog.clients(uris)
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            measured = list(
                pool.map(
                    lambda row: _read_measured(row, len(genes), bucket_clients),
                    cast("list[dict[str, Any]]", rows.to_dict("records")),
                )
            )
        datasets = list(rows["dataset_id"].astype(str))
        return pd.DataFrame(np.stack(measured), index=datasets, columns=genes)

    def count_cells(self, organism: str, obs_filter: nw.Expr | None = None) -> int:
        """Return the number of cells of `organism` where `obs_filter` is true.

        The SDK opens no store. Each catalog row holds the number of cells of each
        combination of the counted values in its store, and the SDK evaluates the
        filter once for each combination. A cell matches by the rule of
        `get_anndata`, so the count equals the `n_obs` of the result of
        `get_anndata` when there is one. The count does not apply the checks of
        design 4.3, because a count joins no matrices.

        The filter takes the columns of `catalog.COUNTED`, `dataset_id`, and
        `is_primary_data`. A filter on another column, or one whose columns the
        plan cannot name, raises ValueError. A catalog without the `cell_counts`
        column raises ValueError.
        """
        expr, analysis = obs_filter, _plan(obs_filter)
        counted = {"dataset_id", "is_primary_data", *_catalog.COUNTED}
        if analysis.columns is None:
            raise ValueError(
                "count_cells cannot name the columns of the filter; use get_anndata"
            )
        uncounted = sorted(analysis.columns - counted)
        if uncounted:
            raise ValueError(f"the catalog counts no {uncounted}; use get_anndata")
        counts = self._cell_counts()
        scoped = _catalog.organism_rows(self.catalog, organism)
        rows = counts[counts["dataset_version_id"].isin(scoped["dataset_version_id"])]
        n_cells = rows["n_cells"].to_numpy()
        if expr is None:
            return int(n_cells.sum())
        # Each entry is one group of cells that share the counted values, so the
        # filter evaluates once for each entry. A null is a group of its own.
        dataset_ids = dict(
            zip(scoped["dataset_version_id"], scoped["dataset_id"], strict=True)
        )
        names = sorted(analysis.columns - {"dataset_id"})
        dataset_id = rows["dataset_version_id"].map(dataset_ids)
        entries = pa.table(
            {
                "dataset_id": pa.array(dataset_id, type=pa.string()),
                **{name: pa.array(rows[name]) for name in names},
            }
        )
        values, _ = filter_expr.evaluate(entries, expr, analysis)
        return int(n_cells[values].sum())

    def _candidates(
        self, organism: str, expr: nw.Expr | None, analysis: Analysis
    ) -> pd.DataFrame:
        """The catalog rows of `organism` that can hold a selected cell.

        The value sets of each row decide (`census2_sdk.value_sets`). The `whole`
        column is true for a row whose every cell matches. The SDK reads no filter
        column of its store.
        """
        rows = _catalog.organism_rows(self.catalog, organism)
        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        keep, whole = _value_sets.test(records, expr, analysis)
        return rows[keep].assign(whole=whole[keep])

    def _cell_counts(self) -> pd.DataFrame:
        """The cell count entries of all sources, from the catalog content."""
        if self._counts is None:
            frames = []
            for source, content in zip(self.sources, self._contents, strict=True):
                try:
                    frames.append(_catalog.load_counts(content))
                except ValueError as e:
                    raise ValueError(f"{source}: {e}") from e
            self._counts = pd.concat(frames, ignore_index=True)
        return self._counts


def open_census(sources: Sequence[PathLike]) -> Census:
    """Open catalogs and release manifests.

    Each source is a catalog or the manifest of a release (design 4.1). For a
    manifest, the SDK reads the catalog snapshot of the release and checks it against
    the manifest. A release that fails this check raises `release.ReleaseError`. A
    source that does not exist raises `FileNotFoundError`. `open_census` opens no
    store, so a store that does not exist fails the query that reads it.
    """
    return Census(sources)


def _check_composition(rows: pd.DataFrame, pinned: str) -> None:
    """Design 4.3: the checks before concatenation. Name the conflicting values.

    Every row must record the pinned gene reference (`_check_reference`).

    Spatial and non-spatial stores do not compose. A row that records no
    `spatial` value cannot prove that its store composes with another, so a
    result of two or more stores refuses it. One store always composes with
    itself. A catalog without the column records no value.
    """
    _check_reference(rows, pinned)
    if len(rows) < 2:
        return
    spatial = _catalog.recorded(rows, "spatial")
    unknown = [d for d, v in zip(rows["dataset_id"], spatial, strict=True) if v is None]
    if unknown:
        raise SourceConflict(f"no spatial value is recorded for {sorted(unknown)}")
    if len({bool(v) for v in spatial}) > 1:
        raise SourceConflict("spatial and non-spatial stores in one result")


def _check_reference(rows: pd.DataFrame, pinned: str) -> None:
    """Every row records the `gene_reference_version` that this SDK pins for the organism.

    The SDK does not remap a store onto another reference. A row that records
    none has no summary record that names the reference of its store. A catalog
    without the column records none.
    """
    recorded = _catalog.recorded(rows, "gene_reference_version")
    missing = sorted(
        str(d) for d, v in zip(rows["dataset_id"], recorded, strict=True) if v is None
    )
    if missing:
        raise SourceConflict(f"no gene_reference_version recorded for {missing}")
    versions = sorted({str(v) for v in recorded})
    if versions and versions != [pinned]:
        raise SourceConflict(
            f"gene_reference_version {versions} differs from the pinned {pinned!r}"
        )


# Every cell, without a filter.
_EVERY = Analysis(frozenset(), True, frozenset())


def _plan(obs_filter: nw.Expr | None) -> Analysis:
    """The plan of a filter. A filter that is not an expression raises TypeError."""
    return _EVERY if obs_filter is None else filter_expr.analyze(obs_filter)


def _n_obs(obs: zarr.Group) -> int:
    """The number of cells of a store, from the metadata of the index of its `obs`."""
    node = obs[str(obs.attrs["_index"])]
    while isinstance(node, zarr.Group):  # an encoded array, such as nullable strings
        node = node["values" if "values" in node else "codes"]
    return int(node.shape[0])


def _listed(row: dict[str, Any]) -> dict[str, list[str]]:
    """The catalog's sorted value set of each indexed column that the row records."""
    return {
        name: sorted(str(v) for v in row[name])
        for name in _catalog.INDEXED
        if not unrecorded(row.get(name))
    }


def _select(
    obs: zarr.Group,
    row: dict[str, Any],
    expr: nw.Expr | None,
    analysis: Analysis,
) -> tuple[np.ndarray, dict[str, obs_read.ColumnData]] | None:
    """Round 1: the positions of the selected cells of one store, or None for none.

    A row that the catalog proved whole keeps every cell and reads no column. For
    the other rows, the SDK reads the filter's columns, or every column when the
    plan cannot name them, and evaluates the filter. A filter column that the store
    does not hold raises `ValueError`. The columns that it read go back with the
    positions, so that round 2 does not read them again.
    """
    store_uri = str(row["store_uri"])
    if expr is None or row["whole"]:
        n = _n_obs(obs)
        return (np.arange(n), {}) if n else None
    held = cast("list[str]", obs.attrs["column-order"])
    names = held if analysis.columns is None else sorted(analysis.columns)
    missing = sorted(set(names) - set(held))
    if missing:
        raise ValueError(
            f"{store_uri}: obs has no column {missing}, which the obs filter reads"
        )
    data = obs_read.read_columns(obs, names, _listed(row))
    n = _n_obs(obs) if not data else len(next(iter(data.values())).arrow())
    try:
        values, _ = filter_expr.evaluate(obs_read.table(data, n), expr, analysis)
    except Exception as error:
        error.add_note(f"in the obs filter of {store_uri}")
        raise
    keep = np.flatnonzero(values)
    return (keep, data) if keep.size else None


def _obs_frame(
    obs: zarr.Group,
    row: dict[str, Any],
    keep: np.ndarray,
    data: dict[str, obs_read.ColumnData],
    column_names: Sequence[str] | None,
) -> pd.DataFrame:
    """Round 2: the `obs` of the kept cells of one store.

    `column_names` names the columns of the frame. Without it, the frame has every
    column of the store. The SDK reads each column that round 1 did not read, a
    categorical column as its codes. It reads `dataset_id` for its check, and the
    cell key at the kept rows only. It does not read the index (the source cell
    names), because the result replaces the index with the cell key.
    """
    store_uri = str(row["store_uri"])
    columns = cast("list[str]", obs.attrs["column-order"])
    key = "observation_joinid"
    named = columns if column_names is None else list(dict.fromkeys(column_names))
    absent = sorted(set(named) - set(columns))
    if absent:
        raise ValueError(f"{store_uri}: obs has no column {absent}")
    if "dataset_id" not in columns:
        raise ValueError(f"{store_uri}: obs has no dataset_id column")
    if key not in columns:
        raise ValueError(f"{store_uri}: obs has no observation_joinid column")
    names = [c for c in columns if c != key and (c in named or c == "dataset_id")]
    unread = [c for c in names if c not in data]
    data = {**data, **obs_read.read_columns(obs, unread, _listed(row))}
    dataset_id = str(row["dataset_id"])
    _check_dataset_id(data["dataset_id"], dataset_id, store_uri)
    frame = pd.DataFrame({c: data[c].take(keep) for c in names})
    frame[key] = obs_read.take_rows(obs[key], keep)
    _check_cell_key(frame, store_uri)
    # pandas gives the index the name of the key column. `write_h5ad` refuses an
    # index name that is also a column with other values, so the index has no name.
    frame.index = pd.Index(dataset_id + "_" + frame[key].astype(str)).rename(None)
    return frame[named]


def _read_obs(
    group: zarr.Group,
    row: dict[str, Any],
    expr: nw.Expr | None,
    analysis: Analysis,
    column_names: Sequence[str] | None = None,
) -> tuple[pd.DataFrame, np.ndarray] | None:
    """The `obs` of the selected cells of one store, and their row positions.

    Return None when the store selects no cell. Such a store reads no other `obs`
    column and no `X`, so the checks of its `dataset_id` and its cell key do not
    run. The index is the cell key, `<dataset_id>_<observation_joinid>`.
    """
    obs = group["obs"]
    if not isinstance(obs, zarr.Group):
        raise TypeError(f"{row['store_uri']}: obs must be an encoded dataframe")
    selected = _select(obs, row, expr, analysis)
    if selected is None:
        return None
    keep, data = selected
    return _obs_frame(obs, row, keep, data, column_names), keep


def _open_row_store(
    row: dict[str, Any], bucket_clients: _catalog.Clients | None
) -> zarr.Group:
    """Open the store of a catalog row. A store that does not exist fails the query (design 4.4)."""
    try:
        return open_store(row["store_uri"], bucket_clients)
    except FileNotFoundError as e:
        # zarr names only the path, so this error adds the dataset and the source.
        raise FileNotFoundError(
            f"{row['store_uri']}: no store for the dataset {row['dataset_id']} "
            f"of the source {row['source']}"
        ) from e


def _read_store(
    row: dict[str, Any],
    expr: nw.Expr | None,
    analysis: Analysis,
    layers: Sequence[str] = (),
    bucket_clients: _catalog.Clients | None = None,
    genes: np.ndarray | None = None,
    column_names: Sequence[str] | None = None,
) -> anndata.AnnData | None:
    """The selected cells of one store, or None when it selects none.

    `X` holds the counts on the reference genes. `var` holds only the index, the
    `feature_id`s, which is all that `_check_var` compares. `get_anndata` reads the
    var columns from one store. `layers` names the layers to calculate from the
    counts. `bucket_clients` holds the obstore clients of the query
    (`catalog.clients`).

    `genes` gives the positions of the selected genes, or None for every gene. The
    SDK reads whole rows of `X` and calculates the layers first, because the
    normalized values of a cell use all of its counts. It then keeps the columns
    of `genes`. `column_names` names the `obs` columns, as in `_obs_frame`.
    """
    group = _open_row_store(row, bucket_clients)
    named = None if column_names is None else list(dict.fromkeys(column_names))
    needed = named
    if named is not None and "normalized" in layers:
        needed = list(dict.fromkeys([*named, "assay_ontology_term_id"]))
    read = _read_obs(group, row, expr, analysis, needed)
    if read is None:
        return None
    obs, keep = read
    var_group = group["var"]
    if not isinstance(var_group, zarr.Group):
        raise TypeError(f"{row['store_uri']}: var must be an encoded dataframe")
    index = read_elem(var_group[str(var_group.attrs["_index"])])
    var = pd.DataFrame(index=pd.Index(np.asarray(index).astype(str)))
    x = _rows(group["X"], keep)
    computed = {}
    if "normalized" in layers:
        assay = obs["assay_ontology_term_id"].astype(str)
        full_gene = assay.isin(_normalize.FULL_GENE_ASSAYS).to_numpy()
        length = None
        if full_gene.any():
            length = np.asarray(read_elem(var_group["feature_length"]), dtype=np.int64)
        computed["normalized"] = _normalize.normalized(x, full_gene, length)
    if genes is not None:
        x, var = x[:, genes], var.iloc[genes]
        computed = {name: layer[:, genes] for name, layer in computed.items()}
    if named is not None:
        obs = obs[named]
    return anndata.AnnData(X=x, obs=obs, var=var, layers=computed)


def _select_var(var: pd.DataFrame, var_filter: nw.Expr) -> np.ndarray:
    """The positions of the genes of `var` where `var_filter` is true.

    The filter reads the columns of `var`. It reads the index under its name, or as
    `_index` when it has none, as anndata stores it. A filter column that `var` does
    not hold raises ValueError.
    """
    analysis = filter_expr.analyze(var_filter)
    name = str(var.index.name or "_index")
    frame = var if name in var.columns else var.rename_axis(name).reset_index()
    missing = sorted((analysis.columns or set()) - set(frame.columns))
    if missing:
        raise ValueError(f"var has no column {missing}, which the var filter reads")
    table = pa.Table.from_pandas(frame, preserve_index=False)
    values, _ = filter_expr.evaluate(table, var_filter, analysis)
    return np.flatnonzero(values)


def _read_var(row: dict[str, Any], bucket_clients: _catalog.Clients) -> pd.DataFrame:
    """The `var` of the store of a catalog row, without the assayed genes of its own dataset."""
    var = cast("pd.DataFrame", read_elem(_open_row_store(row, bucket_clients)["var"]))
    return var.drop(columns=MEASURED_COLUMN, errors="ignore")


def _read_measured(
    row: dict[str, Any], n_genes: int, bucket_clients: _catalog.Clients
) -> np.ndarray:
    """The `measured` column of the store of a catalog row: True for each assayed gene."""
    store_uri = str(row["store_uri"])
    var_group = _open_row_store(row, bucket_clients)["var"]
    if not isinstance(var_group, zarr.Group):
        raise TypeError(f"{store_uri}: var must be an encoded dataframe")
    if MEASURED_COLUMN not in var_group:
        raise ValueError(f"{store_uri}: var has no {MEASURED_COLUMN} column")
    node = var_group[MEASURED_COLUMN]
    if not isinstance(node, zarr.Array) or node.dtype != np.bool_:
        raise TypeError(f"{store_uri}: var {MEASURED_COLUMN} must be a boolean array")
    if node.shape != (n_genes,):
        raise ValueError(
            f"{store_uri}: var {MEASURED_COLUMN} holds {node.size} values, and "
            f"the reference has {n_genes} genes"
        )
    return np.asarray(node[:])


def _check_dataset_id(
    column: obs_read.ColumnData, dataset_id: str, store_uri: str
) -> None:
    """The store's `dataset_id` column names the dataset of its catalog row."""
    if isinstance(column, obs_read.Codes):
        # One count for each category, so that no string is made for each cell.
        codes = column.codes
        used = np.bincount(codes[codes >= 0], minlength=len(column.categories))
        found = {str(column.categories[int(i)]) for i in np.flatnonzero(used)}
        if (codes < 0).any():
            found.add("nan")
    else:
        n = len(column.values)
        found = {str(v) for v in pd.Series(column.take(np.arange(n))).unique()}
    if found != {dataset_id}:
        raise ValueError(
            f"{store_uri}: obs dataset_id holds {sorted(found)}, and the catalog row "
            f"names {dataset_id}"
        )


def _check_cell_key(obs: pd.DataFrame, store_uri: str) -> None:
    """Design 1.6: the kept cells' `observation_joinid` is present, non-null, and unique.

    The writer checks every cell of the store.
    """
    if "observation_joinid" not in obs.columns:
        raise ValueError(f"{store_uri}: obs has no observation_joinid column")
    joinid = obs["observation_joinid"]
    if bool(joinid.isna().any()) or not joinid.astype(str).is_unique:
        raise ValueError(f"{store_uri}: observation_joinid is null or not unique")


def _check_var(var_names: list[pd.Index], store_uris: list[str]) -> None:
    """Concatenation by position needs one `var`: every store's genes, in one order.

    With a var filter, `var_names` holds the selected genes of each store, which
    are the genes of the result.
    """
    if not var_names:
        return
    first = var_names[0]
    for names, store_uri in zip(var_names[1:], store_uris[1:], strict=True):
        if not names.equals(first):
            raise SourceConflict(
                f"{store_uri}: var differs from {store_uris[0]}; the stores are not "
                "on one gene reference"
            )


# These limits are fixed. Tune them when stores change their row order or chunk size.
MAX_RUNS = 256
RUN_THREADS = 16  # range reads in flight for one store


def _rows(node: zarr.Array[Any] | zarr.Group, keep: np.ndarray) -> sp.csr_matrix:
    """The rows `keep` of a CSR matrix, read without the other rows.

    The plain call is `sparse_dataset(node)[keep]`. For row positions, anndata makes one
    array position for each stored value of each kept row. zarr then selects the values
    by position. The CPU time and the memory of that read increase with the stored values.

    The stored values of adjacent kept rows are one span of `data` and of `indices`.
    Thus this function reads one slice of each array for each run of adjacent kept rows.
    Above `MAX_RUNS` runs, the SDK uses the plain call, which makes fewer requests. A
    matrix in another encoding, such as CSC, also uses the plain call.
    """
    if not isinstance(node, zarr.Group):
        raise TypeError(f"{node.store_path} must be an encoded sparse matrix")
    arrays = [node[name] for name in ("data", "indices", "indptr")]
    if not all(isinstance(a, zarr.Array) for a in arrays):
        raise TypeError(f"{node.store_path} must hold data, indices, and indptr arrays")
    data, indices, indptr_node = cast("list[zarr.Array[Any]]", arrays)
    n_vars = int(cast("list[int]", node.attrs["shape"])[1])
    if not len(keep):
        return sp.csr_matrix((0, n_vars), dtype=data.dtype)
    if node.attrs.get("encoding-type") != "csr_matrix":
        return sp.csr_matrix(cast("sp.csr_matrix", sparse_dataset(node)[keep]))

    # A new run starts at each kept row that does not follow the kept row before it.
    breaks = np.flatnonzero(np.diff(keep) != 1) + 1
    if len(breaks) + 1 > MAX_RUNS:
        return sp.csr_matrix(cast("sp.csr_matrix", sparse_dataset(node)[keep]))
    runs = np.split(keep, breaks)

    indptr = np.asarray(indptr_node[:], dtype=np.int64)
    spans = [slice(int(indptr[run[0]]), int(indptr[run[-1] + 1])) for run in runs]

    # A zarr slice read blocks the thread that calls it, so one thread reads one span at
    # a time. This pool keeps as many as RUN_THREADS spans of the store in flight.
    # `get_anndata` calls this function from one thread for each store that it reads.
    # Thus a query has no more than max_workers * RUN_THREADS span reads in flight.
    # On 103 stores, the pool decreases the wall time of a query by 5 to 60 percent.
    # It adds as much as 10 percent of CPU time.
    with ThreadPoolExecutor(min(RUN_THREADS, 2 * len(spans))) as pool:
        # `map` submits each read at once, so both arrays are in flight before the wait.
        pending = [pool.map(array.__getitem__, spans) for array in (data, indices)]
        kept_data, kept_indices = (
            np.concatenate([np.asarray(part) for part in parts]) for parts in pending
        )

    row_nnz = np.diff(indptr)[keep]
    return sp.csr_matrix(
        (kept_data, kept_indices, np.r_[0, np.cumsum(row_nnz)]),
        shape=(len(keep), n_vars),
    )
