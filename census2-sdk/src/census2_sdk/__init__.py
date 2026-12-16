"""Query Census 2 stores through a catalog and return one AnnData.

The SDK runs on the user's machine. It reads the catalog and excludes the datasets that
cannot match. It then opens the remaining stores and concatenates the selected cells by
gene position (design 4.1 to 4.4).

    import census2_sdk

    census = census2_sdk.open_census(sources=["catalog.parquet"])
    adata = census.get_anndata("homo_sapiens", obs_filter={"tissue": "lung"})

A source is a catalog or the manifest of a release. A release carries its own catalog,
and the SDK queries it the same way it queries a catalog. So a release and a catalog
compose in one call. `census2_sdk.release` describes a release.

`obs_filter` maps a catalog column to one value or to a list of values. The SDK selects
a cell when every column holds one of its values. The columns are the 18 indexed
columns of design 2.2 and `dataset_id`. A filter grammar is open (design section 8).

The result carries the counts in `X` and the pinned gene reference as `var`. Its `obs`
has the columns that all selected stores hold. `uns["census2"]` has the sources, the
releases among them, the number of catalog rows for the organism, and the number of
stores opened. The cell
key `(dataset_id, observation_joinid)` is in `obs`, and `obs_names` is
`<dataset_id>_<observation_joinid>`.

When no cell matches, `get_anndata` returns an AnnData with zero rows, and `get_obs`
returns a DataFrame with zero rows. Both have the `obs` columns with their types. The
AnnData also has `var` and `uns["census2"]`.

The stores hold only the counts. `layers=["normalized"]` adds the Census 1
normalized values in `layers["normalized"]`, calculated on read.

`var_ids` selects genes by `feature_id`. The result then holds only these genes in
`var`, in `X`, and in each layer, in reference order.

    adata = census.get_anndata("homo_sapiens", var_ids=["ENSG00000141510"])

The writer projects each store onto the reference. Thus every selected store has
the same genes in `var`. The SDK checks that every store has the same gene identifiers
in the same order, and concatenates by position. A store's `var` also marks the
dataset's assayed genes in a `measured` column, and the result leaves that column out,
because the result spans datasets.

`get_obs` returns the `obs` of the selected cells as a DataFrame. It reads no `X`,
and `column_names` limits the columns that it reads.

    obs = census.get_obs("homo_sapiens", {"tissue": "lung"}, column_names=["sex"])

`get_var` returns the `var` of an organism, which is the pinned gene reference as the
stores hold it. It reads one store.

    var = census.get_var("homo_sapiens")

`get_presence_matrix` returns the genes that each dataset of an organism measured, as
a boolean DataFrame of `dataset_id` by `feature_id`. It opens every store of the
organism.

    presence = census.get_presence_matrix("homo_sapiens")

`count_cells` counts the selected cells and opens no store. It sums the cell counts
that each catalog row holds. Its filter takes the columns of
`catalog.COUNTED` and `dataset_id`.

    n = census.count_cells("homo_sapiens", {"cell_type": "neutrophil"})

Each store's `obs` holds `dataset_id`, which the writer adds. The SDK refuses a
store whose `dataset_id` differs from the dataset of its catalog row.
"""

import functools
import hashlib
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any, cast

import anndata
import numpy as np
import pandas as pd
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import scipy.sparse as sp
import zarr
from anndata.io import read_elem, sparse_dataset

from census2_sdk import catalog as _catalog
from census2_sdk import normalize as _normalize
from census2_sdk import release as _release
from census2_sdk.catalog import CanonicalFilter, Filter, members, open_store, unrecorded
from census2_sdk.gene_reference import ORGANISMS
from census2_sdk.store_format import MEASURED_COLUMN, OBS_COLUMNS, ColType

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
        # The read of the cell count entries of each source, for `count_cells`.
        self._count_reads: list[Callable[[], pd.DataFrame]] = []
        # The opened release of each source that is a manifest.
        self._opened: dict[str, _release.Release] = {}
        frames = []
        for source in self.sources:
            content = _catalog.read(source)
            count_read: Callable[[], pd.DataFrame]
            # A Parquet file starts with this magic number. Other content is expected to
            # be a release manifest, and the catalog then comes from the release.
            if content.getvalue().startswith(b"PAR1"):
                # The SDK reads a catalog once, so the datasets and the counts come from
                # one version. For a release, the manifest fixes every file that the SDK
                # reads.
                frame = _catalog.load(content)
                count_read = functools.partial(_catalog.load_counts, content)
            else:
                raw = content.getvalue()
                manifest, frame, opened = _release.open_manifest(source, raw)
                count_read = opened.counts
                self._opened[source] = opened
                name = manifest["release"]
                if name in self.releases:
                    raise SourceConflict(
                        f"the release {name!r} occurs in more than one source"
                    )
                self.releases[name] = hashlib.sha256(raw).hexdigest()
            frame["source"] = source
            frames.append(frame)
            self._count_reads.append(count_read)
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
        obs_filter: Filter | None = None,
        *,
        var_ids: Sequence[str] | None = None,
        layers: Sequence[str] = (),
        max_workers: int = 1,
    ) -> anndata.AnnData:
        """Return the selected cells of `organism` as one AnnData.

        When no cell matches, the result has zero rows. It has the `obs` columns,
        `var`, each layer of `layers`, and `uns["census2"]`. If the SDK opened
        stores, `obs` has the columns that all of them hold. If the catalog
        excluded every store, `obs` has the columns that the release records for
        its dataset stores. That applies when one release holds every dataset of
        the organism. With other sources, `obs` has the columns of the store
        format, which `store_format.OBS_COLUMNS` lists. `var` then comes from a
        call to `get_var`.

        The sources must hold a store of the organism. If they hold none, the call
        raises ValueError, as `get_var` and `get_obs` do.

        `var_ids` names the genes of the result by `feature_id`, which is the index
        of `get_var`. The result holds these genes in `var`, in `X`, and in each
        layer. Without `var_ids`, the result holds every gene of the reference.

        The genes are in reference order, and the SDK ignores the order and the
        duplicates of `var_ids`. A `feature_id` that the reference does not hold
        raises ValueError.

        With `var_ids`, the SDK reads the same data from each store as without
        it. It removes the other genes of a store before it concatenates the
        stores, so the result with every gene does not exist in memory.

        `layers` names the layers to add next to the counts. The one layer is
        `normalized`, which the SDK calculates from the counts with the Census 1
        algorithm, without its rounding (`census2_sdk.normalize`). The SDK
        calculates it from every gene of a cell, also with `var_ids`.

        `max_workers` is the largest number of stores that the SDK reads at the
        same time, and it must be a positive integer. The result is the same for
        every allowed value: the stores keep their catalog order.
        """
        unknown = sorted(set(layers) - {"normalized"})
        if unknown:
            raise ValueError(f"no layer {unknown}; the one layer is 'normalized'")
        # The read of the reference comes before the pool, which makes the same check.
        if max_workers < 1:
            raise ValueError("max_workers must be greater than 0")
        if isinstance(var_ids, str):
            raise TypeError("var_ids must be a sequence of feature_id strings")
        canonical = _catalog.canonicalize(obs_filter)
        rows = _catalog.exclude(self.catalog, organism, canonical)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        uris = list(rows["store_uri"].astype(str))
        bucket_clients = _catalog.clients(uris)
        # Each part carries only the var index. The stores record one reference
        # version and one index, so the first store supplies the var columns. If
        # the catalog excluded every store, `get_var` supplies them.
        if records:
            var = self._var(organism, records[0], bucket_clients)
        else:
            var = self.get_var(organism)
        genes = var.index
        kept = None if var_ids is None else _gene_positions(genes, var_ids)
        if kept is not None and len(kept) == len(genes):
            kept = None  # `var_ids` names every gene, so no store needs a copy

        def read(row: dict[str, Any]) -> anndata.AnnData:
            part = _read_store(row, canonical, layers, bucket_clients)
            # Concatenation by position needs one `var`: every store's genes, in
            # one order. The check compares every gene, also with `var_ids`.
            if not part.var_names.equals(genes):
                raise SourceConflict(
                    f"{row['store_uri']}: var differs from {uris[0]}; the stores "
                    "are not on one gene reference"
                )
            if kept is None:
                return part
            # The other genes of this store leave memory before the concatenation.
            # A new AnnData keeps `obs` as read. A copy of a view changes the
            # dtype of the categories in `obs`.
            return anndata.AnnData(
                X=cast("sp.csr_matrix", part.X)[:, kept],
                obs=cast("pd.DataFrame", part.obs),
                var=cast("pd.DataFrame", part.var).iloc[kept],
                layers={
                    name: cast("sp.csr_matrix", part.layers[name])[:, kept]
                    for name in layers
                },
            )

        # The default is one store at a time. Raise it after the store-count benchmark.
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            parts = list(pool.map(read, records))
        if kept is not None:
            var = var.iloc[kept]
        if parts:
            # Zero-row parts stay in, so the obs schema is the columns that all
            # opened stores hold, also when no cell matches.
            result = anndata.concat(parts, join="inner")
            if not result.obs_names.is_unique:
                raise SourceConflict("the cell key is not unique across the result")
            result.var = var
        else:
            # The catalog excluded every store. The counts are float32, as in the
            # CxG schema and in an empty result of Census 1.
            no_counts = sp.csr_matrix((0, len(var)), dtype=np.float32)
            result = anndata.AnnData(
                X=no_counts,
                obs=_empty_obs(self._obs_schema(organism)),
                var=var,
                layers={name: no_counts.copy() for name in layers},
            )
        result.uns["census2"] = {
            "sources": self.sources,
            "releases": dict(self.releases),
            "stores_in_catalog": int((self.catalog["organism"] == organism).sum()),
            "stores_opened": len(rows),
        }
        return result

    def get_obs(
        self,
        organism: str,
        obs_filter: Filter | None = None,
        *,
        column_names: Sequence[str] | None = None,
        max_workers: int = 1,
    ) -> pd.DataFrame:
        """Return the `obs` of the selected cells of `organism`, without a read of `X`.

        The frame equals the `obs` of the result of `get_anndata` for the same
        filter. It has the same cells and the same index, and the SDK applies the
        same checks. When no cell matches, the frame has zero rows and the same
        columns.

        The sources must hold a store of the organism. If they hold none, the call
        raises ValueError, as `get_anndata` does.

        `column_names` names the columns of the result, in that order. From each
        store, the SDK then reads only these columns, the filter columns,
        `dataset_id`, and `observation_joinid`. A store without a named column
        raises ValueError. Without `column_names`, the result has the columns that
        all opened stores hold. If the catalog excluded every store, the columns
        are those of `get_anndata` for that case, and a name outside them raises
        ValueError.

        `max_workers` has the same function as in `get_anndata`.
        """
        canonical = _catalog.canonicalize(obs_filter)
        rows = _catalog.exclude(self.catalog, organism, canonical)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        bucket_clients = _catalog.clients(rows["store_uri"].astype(str))

        def read(row: dict[str, Any]) -> anndata.AnnData:
            group = _open_row_store(row, bucket_clients)
            return anndata.AnnData(
                obs=_read_obs(group, row, canonical, column_names)[0]
            )

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            parts = list(pool.map(read, records))
        if not parts:
            if not (self.catalog["organism"] == organism).any():
                raise ValueError(f"the sources hold no store of {organism}")
            return _empty_obs(self._obs_schema(organism), column_names)
        # `anndata.concat` gives the frame the dtypes of the `get_anndata` result.
        result = cast("pd.DataFrame", anndata.concat(parts, join="inner").obs)
        if not result.index.is_unique:
            raise SourceConflict("the cell key is not unique across the result")
        return result

    def get_var(self, organism: str) -> pd.DataFrame:
        """Return the `var` of `organism`: the pinned gene reference, as the stores hold it.

        The frame is the `var` of a `get_anndata` result without `var_ids`. Every
        store of one organism holds the same reference (design 1.5), so the SDK
        reads the `var` of one store. The frame leaves out the `measured` column,
        which describes one dataset.

        When one release holds every dataset of the organism, the frame also has
        the columns `nnz` and `n_measured_obs`. They are totals over the datasets
        of the release, and the SDK reads them from the organism store of the
        release. `nnz` is the number of cells with a nonzero count of the gene.
        `n_measured_obs` is the number of cells of the datasets that measured the
        gene. The organism store and the dataset store must hold the same genes in
        the same order, and a difference raises `SourceConflict`. When a catalog or
        a second release also holds a dataset of the organism, the frame holds the
        reference columns only.

        Every catalog row of the organism must record the gene reference version
        that the SDK pins. Sources that hold no store of the organism raise
        ValueError.
        """
        rows = _catalog.exclude(self.catalog, organism, None)
        if not len(rows):
            raise ValueError(f"the sources hold no store of {organism}")
        _check_reference(rows, ORGANISMS[organism]["version"])
        row = cast("dict[str, Any]", rows.iloc[0].to_dict())
        return self._var(organism, row, _catalog.clients([str(row["store_uri"])]))

    def get_presence_matrix(
        self, organism: str, *, max_workers: int = 1
    ) -> pd.DataFrame:
        """Return the genes that each dataset of `organism` measured.

        The result is a boolean DataFrame. It has one row for each store of the
        organism, in catalog order, and the index is the `dataset_id`. It has one
        column for each gene of `get_var`, in reference order, and the column
        labels are the `feature_id`s. A value is True when the dataset measured
        the gene.

        When one release holds every dataset of the organism, the SDK reads the
        matrix from the organism store of the release. That read opens no dataset
        store, and `max_workers` has no effect. The release builder compared the
        gene identifiers of the dataset stores when it made the matrix.

        With other sources, the call opens every store of the organism, and it
        reads only the `measured` column of `var` from each. `get_var` supplies the
        genes, so the first store opens one more time. `max_workers` is the largest
        number of stores that the SDK reads at the same time. The SDK checks that
        each store holds one `measured` value for each gene of the reference. It
        does not compare the gene identifiers of each store.

        In both cases the SDK applies the reference check of `get_var`.
        """
        rows = _catalog.exclude(self.catalog, organism, None)
        opened = self._release_of(organism)
        if opened is not None:
            _check_reference(rows, ORGANISMS[organism]["version"])
            return opened.presence(organism).loc[list(rows["dataset_id"].astype(str))]
        genes = self.get_var(organism).index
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

    def count_cells(
        self,
        organism: str,
        obs_filter: Filter | None = None,
        *,
        primary_only: bool = False,
    ) -> int:
        """Return the number of cells of `organism` that match `obs_filter`.

        The SDK sums the cell counts in the catalog rows and opens no store. A
        cell matches by the rule of `get_anndata`, and the catalog excludes the
        same datasets. Thus, without `primary_only`, the count equals the `n_obs`
        of the result of `get_anndata` when there is one. The count does not
        apply the checks of design 4.3, because a count joins no matrices.

        The filter takes the columns of `catalog.COUNTED` and `dataset_id`, and a
        filter on another column raises ValueError. With `primary_only`, the count
        includes only the cells whose `is_primary_data` is true. A catalog without
        the `cell_counts` column raises ValueError.
        """
        canonical = _catalog.canonicalize(obs_filter)
        uncounted = sorted(set(canonical) - {"dataset_id", *_catalog.COUNTED})
        if uncounted:
            raise ValueError(f"the catalog counts no {uncounted}; use get_anndata")
        counts = self._cell_counts()
        candidates = _catalog.exclude(self.catalog, organism, canonical)
        rows = counts[
            counts["dataset_version_id"].isin(candidates["dataset_version_id"])
        ]
        if primary_only:
            rows = rows[rows["is_primary_data"].astype(bool)]
        keep = np.ones(len(rows), dtype=bool)
        for column, wanted in canonical.items():
            if column == "dataset_id":
                continue  # the catalog answered it
            # Test each distinct value once; a null's code -1 indexes the last False.
            codes, values = pd.factorize(rows[column])
            by_value = [_hit(v, column, wanted) for v in values]
            keep &= np.array(by_value + [False], dtype=bool)[codes]
        return int(rows["n_cells"].to_numpy()[keep].sum())

    def _release_of(self, organism: str) -> _release.Release | None:
        """The release that holds every dataset of `organism` among the sources.

        The organism store of a release describes the datasets of that release only.
        When a second source also holds a dataset of the organism, or when the one
        source is a catalog, the function returns None.
        """
        sources = self.catalog.loc[self.catalog["organism"] == organism, "source"]
        names = sources.unique()
        return self._opened.get(str(names[0])) if len(names) == 1 else None

    def _var(
        self, organism: str, row: dict[str, Any], bucket_clients: _catalog.Clients
    ) -> pd.DataFrame:
        """The `var` of `organism`, from the store of `row` and from the release.

        The store of `row` gives the columns of the gene reference. When one release
        holds every dataset of the organism, its organism store gives the columns
        `release.GENE_TOTALS`. The two stores must hold the same genes in the same
        order.
        """
        var = _read_var(row, bucket_clients)
        opened = self._release_of(organism)
        if opened is None:
            return var
        totals = opened.gene_totals(organism)
        if not np.array_equal(totals.index.astype(str), var.index.astype(str)):
            raise SourceConflict(
                f"{row['store_uri']}: the genes of var differ from the genes of the "
                f"release {row['source']}, in identifier or in order"
            )
        for name in totals.columns:
            var[name] = totals[name].to_numpy()
        return var

    def _obs_schema(self, organism: str) -> Sequence[tuple[str, ColType]]:
        """The `obs` columns of a result of `organism` that opened no store.

        When one release holds every dataset of the organism, the columns are those
        that the release records for its dataset stores. Otherwise they are the
        columns of the store format, `store_format.OBS_COLUMNS`.
        """
        opened = self._release_of(organism)
        return OBS_COLUMNS if opened is None else opened.cell_obs_schema(organism)

    def _cell_counts(self) -> pd.DataFrame:
        """The cell count entries of all sources."""
        if self._counts is None:
            frames = []
            for source, read in zip(self.sources, self._count_reads, strict=True):
                try:
                    frames.append(read())
                except _release.ReleaseError:
                    raise  # the message names the source
                except ValueError as e:
                    raise ValueError(f"{source}: {e}") from e
            self._counts = pd.concat(frames, ignore_index=True)
        return self._counts


def open_census(sources: Sequence[PathLike]) -> Census:
    """Open catalogs and release manifests.

    Each source is a catalog or the manifest of a release (design 4.1). For a manifest,
    the SDK reads the catalog of the release from the organism stores and checks it
    against the manifest. A release that fails the check raises `release.ReleaseError`.
    A source that does not exist raises `FileNotFoundError`. `open_census` opens no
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


def _mask(obs: pd.DataFrame, obs_filter: CanonicalFilter) -> np.ndarray:
    """The cells of one store that match `obs_filter`, by the same rule as the catalog."""
    mask = np.ones(len(obs), dtype=bool)
    for column, wanted in obs_filter.items():
        if column == "dataset_id":
            continue  # the catalog answered it; the store holds the dataset whole
        if column not in obs.columns:
            return np.zeros(len(obs), dtype=bool)  # the catalog kept an unproven store
        col = obs[column]
        if isinstance(col.dtype, pd.CategoricalDtype):
            # Apply the rule once for each category, then index by the codes. A
            # null has code -1, which indexes the False at the end.
            by_category = [_hit(c, column, wanted) for c in col.cat.categories]
            hit = np.array(by_category + [False], dtype=bool)[col.cat.codes.to_numpy()]
        else:
            hit = np.fromiter((_hit(v, column, wanted) for v in col), bool, len(col))
        mask &= hit
    return mask


def _hit(value: Any, column: str, wanted: frozenset[str]) -> bool:  # noqa: ANN401  # one cell of a pandas column
    """True when one cell's value holds a wanted member. A null holds none."""
    return not pd.isna(value) and bool(wanted & set(members(str(value), column)))


def _read_obs(
    group: zarr.Group,
    row: dict[str, Any],
    obs_filter: CanonicalFilter,
    column_names: Sequence[str] | None = None,
) -> tuple[pd.DataFrame, np.ndarray]:
    """The `obs` of the selected cells of one store, and their row positions.

    The index is the cell key, `<dataset_id>_<observation_joinid>`, and it has no
    name. `column_names` names the columns of the frame. Without it, the frame has
    every column of the store.
    """
    store_uri = str(row["store_uri"])
    obs_group = group["obs"]
    if not isinstance(obs_group, zarr.Group):
        raise TypeError(f"{store_uri}: obs must be an encoded dataframe")
    # To read obs faster, the SDK decodes the two per-cell string columns only
    # where the result needs them. It does not read the index (the source cell
    # names), because the result replaces the index with the cell key. It reads
    # the cell key after the filter, for the kept cells only.
    columns = cast("list[str]", obs_group.attrs["column-order"])
    key = "observation_joinid"
    named = columns if column_names is None else list(dict.fromkeys(column_names))
    absent = sorted(set(named) - set(columns))
    if absent:
        raise ValueError(f"{store_uri}: obs has no column {absent}")
    # The filter and the dataset check need their columns also when the frame
    # leaves them out.
    needed = {*named, *obs_filter, "dataset_id"} - {key}
    obs = pd.DataFrame(
        {
            name: _read_obs_column(obs_group[name], row.get(name), name)
            for name in columns
            if name in needed
        }
    )
    dataset_id = str(row["dataset_id"])
    _check_dataset_id(obs, dataset_id, store_uri)
    keep = np.flatnonzero(_mask(obs, obs_filter))
    obs = obs.iloc[keep].copy()
    if key in columns:
        obs[key] = _read_column_rows(obs_group[key], keep)
    _check_cell_key(obs, store_uri)
    # pandas gives the index the name of the key column. `write_h5ad` refuses an
    # index name that is also a column with other values, so the index has no name.
    obs.index = pd.Index(dataset_id + "_" + obs[key].astype(str)).rename(None)
    return obs[named], keep


# The dtype that a read of a store gives the strings of `obs`.
_STRING = pd.StringDtype(na_value=np.nan)


def _empty_obs(
    schema: Sequence[tuple[str, ColType]], column_names: Sequence[str] | None = None
) -> pd.DataFrame:
    """The `obs` of a result without a cell, for a query that opened no store.

    The columns and their types come from `schema`, and the dtypes are those that a
    read of a store gives. `column_names` names the columns of the frame, as in
    `_read_obs`.
    """
    types = dict(schema)
    named = list(types) if column_names is None else list(dict.fromkeys(column_names))
    absent = sorted(set(named) - set(types))
    if absent:
        raise ValueError(f"obs has no column {absent}")
    return pd.DataFrame(
        {name: _empty_column(types[name]) for name in named},
        index=pd.Index([], dtype=_STRING),
    )


def _empty_column(col_type: ColType) -> pd.api.extensions.ExtensionArray | np.ndarray:
    """No value of one `obs` column, in the dtype that a read of a store gives."""
    if col_type is ColType.CATEGORY:
        return pd.Categorical([], categories=pd.Index([], dtype=_STRING))
    if col_type is ColType.STRING:
        return pd.array([], dtype=_STRING)
    # The other types name their NumPy dtype.
    return np.array([], dtype=col_type.value)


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
    obs_filter: CanonicalFilter,
    layers: Sequence[str] = (),
    bucket_clients: _catalog.Clients | None = None,
) -> anndata.AnnData:
    """The selected cells of one store. `X` holds the counts on the reference genes.

    `var` holds only the index, the `feature_id`s, which is all that `get_anndata`
    compares. `get_anndata` reads the var columns from one store. `layers` names
    the layers to calculate from the counts. `bucket_clients` holds the obstore clients
    of the query (`catalog.clients`).
    """
    group = _open_row_store(row, bucket_clients)
    obs, keep = _read_obs(group, row, obs_filter)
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

    return anndata.AnnData(X=x, obs=obs, var=var, layers=computed)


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


def _read_obs_column(
    node: zarr.Array[Any] | zarr.Group,
    listed: Any,  # noqa: ANN401  # a row entry: a list, an array, None, or a scalar null
    name: str,
) -> Any:  # noqa: ANN401  # what `read_elem` gives for the column
    """One `obs` column of a store. `listed` is the catalog row's entry for `name`.

    This function is a faster form of `read_elem(node)` and returns the same column.
    For a listed categorical column, the function reads only the codes and takes the
    categories from the row. The writer stores the sorted values of the column as its
    categories, and the catalog builder checks that order.

    A column keeps `read_elem` when the store has a different number of categories
    than the row lists. `dataset_id` keeps `read_elem`, because `_check_dataset_id`
    compares the store with the row.
    """
    if (
        name not in _catalog.INDEXED
        or unrecorded(listed)
        or not isinstance(node, zarr.Group)
        or node.attrs.get("encoding-type") != "categorical"
    ):
        return read_elem(node)
    codes, categories = node["codes"], node["categories"]
    values = sorted(str(v) for v in listed)
    if not (
        isinstance(codes, zarr.Array)
        and isinstance(categories, zarr.Array)
        and categories.shape == (len(values),)
    ):
        return read_elem(node)
    return pd.Categorical.from_codes(
        cast("Any", np.asarray(codes[:])),
        categories=pd.Index(values),
        ordered=bool(node.attrs.get("ordered", False)),
    )


def _check_dataset_id(obs: pd.DataFrame, dataset_id: str, store_uri: str) -> None:
    """The store's `dataset_id` column names the dataset of its catalog row."""
    if "dataset_id" not in obs.columns:
        raise ValueError(f"{store_uri}: obs has no dataset_id column")
    # unique() works on the categorical codes, not on one string per cell.
    found = {str(v) for v in obs["dataset_id"].unique()}
    if found != {dataset_id}:
        raise ValueError(
            f"{store_uri}: obs dataset_id holds {sorted(found)}, and the catalog row "
            f"names {dataset_id}"
        )


def _read_column_rows(node: zarr.Array[Any] | zarr.Group, rows: np.ndarray) -> Any:  # noqa: ANN401  # a pandas array with the dtype that `read_elem` gives
    """The values of one `obs` column at the row positions `rows`.

    For a nullable string column, the SDK makes strings for these rows only. The
    dtype is the one that `anndata` reads for the same column. The SDK builds the
    pandas array through pyarrow, which is faster than the pandas conversion.
    """
    if node.attrs.get("encoding-type") != "nullable-string-array":
        return pd.array(cast("Any", read_elem(node)))[rows]
    if not isinstance(node, zarr.Group):
        raise TypeError(f"{node.store_path} must be an encoded group")
    na_value = np.nan if node.attrs.get("na-value", "NA") == "NaN" else pd.NA
    dtype = pd.StringDtype(na_value=na_value)
    if not rows.size:
        return pd.array([], dtype=dtype)
    values, mask = node["values"], node["mask"]
    if not (isinstance(values, zarr.Array) and isinstance(mask, zarr.Array)):
        raise TypeError(f"{node.store_path} must hold a values and a mask array")
    strings = np.asarray(values.oindex[rows])
    nulls = np.asarray(mask.oindex[rows])
    try:
        arrow = pa.array(strings, mask=nulls)
    except pa.ArrowNotImplementedError:
        # pyarrow before 26 does not read the NumPy string dtype.
        arrow = pa.array(strings.astype(object), mask=nulls)
    return pd.array(arrow, dtype=dtype)


def _check_cell_key(obs: pd.DataFrame, store_uri: str) -> None:
    """Design 1.6: the kept cells' `observation_joinid` is present, non-null, and unique.

    The writer checks every cell of the store.
    """
    if "observation_joinid" not in obs.columns:
        raise ValueError(f"{store_uri}: obs has no observation_joinid column")
    joinid = obs["observation_joinid"]
    if bool(joinid.isna().any()) or not joinid.astype(str).is_unique:
        raise ValueError(f"{store_uri}: observation_joinid is null or not unique")


def _gene_positions(genes: pd.Index, var_ids: Sequence[str]) -> np.ndarray:
    """The positions in `genes` of the `feature_id`s of `var_ids`, in increasing order."""
    wanted = set(var_ids)
    unknown = sorted(wanted - set(genes))
    if unknown:
        raise ValueError(f"the gene reference holds no feature_id {unknown}")
    return np.flatnonzero(genes.isin(list(wanted)))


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
