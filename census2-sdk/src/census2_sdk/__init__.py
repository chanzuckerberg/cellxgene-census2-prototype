"""Query Census 2 stores through a catalog and return one AnnData.

The SDK runs on the user's machine. It reads the catalog and excludes the datasets that
cannot match. It then opens the remaining stores and concatenates the selected cells by
gene position (design 4.1 to 4.4).

    import census2_sdk
    from census2_sdk import A

    census = census2_sdk.open_census(sources=["catalog.parquet"])
    lung = A.obs["tissue"] == "lung"
    adata = census.get_anndata("homo_sapiens", lung & (A.obs["nnz"] >= 500))

A source is a catalog or the manifest of a release. A release carries its own catalog,
and the SDK queries it the same way it queries a catalog. So a release and a catalog
compose in one call. `census2_sdk.release` describes a release.

The selector
------------
`obs_filter` is a selector on the `obs` columns, or None for every cell
(`census2_sdk.selectors`). `A` gives a ref for each column, such as `A.obs["tissue"]`.
The predicates of the refs, and `&`, `|`, and `~`, build the selector.
`store_format.Obs` names the columns and their kinds. The SDK keeps a cell where the
selector is true. As in SQL, a comparison with a null gives null, `~` of a null is
null, and a cell whose result is null stays out.

The SDK checks the selector before it opens a store. A column outside the store
format, or a predicate that the kind of its column does not take, raises. The SDK then
uses the columns that the selector reads:

- It evaluates the selector on the value sets of each catalog row
  (`census2_sdk.value_sets`). This test excludes a dataset where no cell can match, and
  proves a dataset whole where every cell matches. A whole store reads no selector
  column.
- From each remaining store, it reads only the selector columns first, a categorical
  column as its codes (`census2_sdk.obs_read`). A store that keeps no cell stops there.
  A selector column that a store does not hold raises ValueError.

The result
----------
The result carries the counts in `X` and the pinned gene reference as `var`. Its `obs`
has the columns that all opened stores hold. A categorical column has only the
categories that the selected cells use. `uns["census2"]` has the sources, the
releases among them, the number of catalog rows for the organism, the number of
stores opened, and the number of them that the catalog proved whole. The cell key
`(dataset_id, observation_joinid)` is in `obs`, and `obs_names` is
`<dataset_id>_<observation_joinid>`.

When no cell matches, `get_anndata` returns an AnnData with zero rows, and `get_obs`
returns a DataFrame with zero rows. Both have the `obs` columns with their types. The
AnnData also has `var` and `uns["census2"]`.

The stores hold only the counts. `layers=["normalized"]` adds the Census 1
normalized values in `layers["normalized"]`, calculated on read.

The writer projects each store onto the reference. Thus every selected store has
the same genes in `var`. The SDK checks that every store has the same gene identifiers
in the same order, and concatenates by position. A store's `var` also marks the
dataset's assayed genes in a `measured` column, and the result leaves that column out,
because the result spans datasets.

Genes and columns
-----------------
`var_ids` selects genes by `feature_id`. The result then holds only these genes in
`var`, in `X`, and in each layer, in reference order. A selector on the `var` columns
gives the `feature_id`s through `get_var`. `column_names` names the `obs` columns of
the result.

    genes = census.get_var("homo_sapiens", A.var["feature_name"].is_in(["CD4", "CD8A"]))
    adata = census.get_anndata(
        "homo_sapiens", lung, var_ids=genes.index, column_names=["cell_type"]
    )

Other calls
-----------
`get_obs` returns the `obs` of the selected cells as a DataFrame. It reads no `X`,
and `column_names` limits the columns that it reads.

    obs = census.get_obs("homo_sapiens", lung, column_names=["sex"])

`get_var` returns the `var` of an organism, which is the pinned gene reference as the
stores hold it. It reads one store. `var_filter` selects genes.

    var = census.get_var("homo_sapiens")

`get_presence_matrix` returns the genes that each dataset of an organism measured, as
a boolean DataFrame of `dataset_id` by `feature_id`. It opens every store of the
organism.

    presence = census.get_presence_matrix("homo_sapiens")

`count_cells` counts the selected cells and opens no store. It evaluates the selector
on the cell counts that each catalog row holds. Its selector takes the columns of
`catalog.COUNTED`, `dataset_id`, and `is_primary_data`.

    n = census.count_cells("homo_sapiens", A.obs["cell_type"] == "neutrophil")

Each store's `obs` holds `dataset_id`, which the writer adds. The SDK refuses a
store whose `dataset_id` differs from the dataset of its catalog row.
"""

import functools
import hashlib
import os
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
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
from census2_sdk import normalize as _normalize
from census2_sdk import obs_read
from census2_sdk import release as _release
from census2_sdk import selectors as _selectors
from census2_sdk import value_sets as _value_sets
from census2_sdk.catalog import open_store, unrecorded
from census2_sdk.gene_reference import ORGANISMS
from census2_sdk.selectors import INDEX, A, Analysis, Kind, SelectorLike
from census2_sdk.store_format import (
    MEASURED_COLUMN,
    MULTIVALUE_SEP,
    MULTIVALUED,
    OBS_COLUMNS,
    ColType,
)

__all__ = [
    "OBS_KINDS",
    "A",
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
                manifest, frame, count_read = _release.open_manifest(source, raw)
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
        obs_filter: SelectorLike | None = None,
        *,
        column_names: Sequence[str] | None = None,
        var_ids: Sequence[str] | pd.Index | None = None,
        layers: Sequence[str] = (),
        max_workers: int = 1,
    ) -> anndata.AnnData:
        """Return the cells of `organism` where `obs_filter` is true, as one AnnData.

        `obs_filter` is a selector on the `obs` columns, or None for every cell. A
        selector that the store format does not accept raises before a store opens
        (`census2_sdk.selectors.analyze`).

        When no cell matches, the result has zero rows. It has the `obs` columns,
        `var`, each layer of `layers`, and `uns["census2"]`. If the SDK opened
        stores, `obs` has the columns that all of them hold. If the
        catalog excluded every store, `obs` has the columns of the store format,
        which `store_format.OBS_COLUMNS` lists. `var` then comes from a call to
        `get_var`.

        The sources must hold a store of the organism. If they hold none, the call
        raises ValueError, as `get_var` and `get_obs` do.

        `column_names` names the `obs` columns of the result, as in `get_obs`.

        `var_ids` names the genes of the result by `feature_id`, which is the index
        of `get_var`. The result holds these genes in `var`, in `X`, and in each
        layer. Without `var_ids`, the result holds every gene of the reference. To
        select genes with a selector, give the index of `get_var(organism, var_filter)`.

        The genes are in reference order, and the SDK ignores the order and the
        duplicates of `var_ids`. A `feature_id` that the reference does not hold
        raises ValueError.

        With `var_ids`, the SDK reads the same data from each store as without
        it. It removes the other genes of a store before it concatenates the
        stores, so the result with every gene does not exist in memory.

        `layers` names the layers to add next to the counts. The one layer is
        `normalized`, which the SDK calculates from the counts with the Census 1
        algorithm, without its rounding (`census2_sdk.normalize`). The SDK
        calculates it from every gene of a cell, also with `var_ids`. It reads
        `assay_ontology_term_id`, also when `column_names` does not name it.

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
        plan = _plan(obs_filter)
        rows = self._candidates(organism, plan)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        uris = list(rows["store_uri"].astype(str))
        bucket_clients = _catalog.clients(uris)
        # Each part carries only the var index. The stores record one reference
        # version and one index, so the first store supplies the var columns. If
        # the catalog excluded every store, `get_var` supplies them.
        if records:
            var = _read_var(records[0], bucket_clients)
        else:
            var = self.get_var(organism)
        genes = var.index
        kept = None if var_ids is None else _gene_positions(genes, var_ids)
        if kept is not None and len(kept) == len(genes):
            kept = None  # `var_ids` names every gene, so no store needs a copy

        def read(row: dict[str, Any]) -> anndata.AnnData:
            part = _read_store(row, plan, layers, bucket_clients, genes, column_names)
            # Concatenation by position needs one `var`: every store's genes, in
            # one order. The check compares every gene, also with `var_ids`. A
            # store that keeps no cell reads no `var`, and its part has `genes`.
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
            _string_categories(cast("pd.DataFrame", result.obs))
            result.var = var
        else:
            # The catalog excluded every store. The counts are float32, as in the
            # CxG schema and in an empty result of Census 1.
            no_counts = sp.csr_matrix((0, len(var)), dtype=np.float32)
            result = anndata.AnnData(
                X=no_counts,
                obs=_empty_obs(column_names),
                var=var,
                layers={name: no_counts.copy() for name in layers},
            )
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
        obs_filter: SelectorLike | None = None,
        *,
        column_names: Sequence[str] | None = None,
        max_workers: int = 1,
    ) -> pd.DataFrame:
        """Return the `obs` of the selected cells of `organism`, without a read of `X`.

        The frame equals the `obs` of the result of `get_anndata` for the same
        selector. It has the same cells and the same index, and the SDK applies the
        same checks. When no cell matches, the frame has zero rows and the same
        columns.

        The sources must hold a store of the organism. If they hold none, the call
        raises ValueError, as `get_anndata` does.

        `column_names` names the columns of the result, in that order. From each
        store, the SDK then reads only these columns, the selector columns,
        `dataset_id`, and `observation_joinid`. A store without a named column
        raises ValueError. Without `column_names`, the result has the columns that
        all opened stores hold. If the catalog excluded every store, the columns
        are those of the store format, and a name outside them raises ValueError.

        `max_workers` has the same function as in `get_anndata`.
        """
        plan = _plan(obs_filter)
        rows = self._candidates(organism, plan)
        _check_composition(rows, ORGANISMS[organism]["version"])

        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        bucket_clients = _catalog.clients(rows["store_uri"].astype(str))

        def read(row: dict[str, Any]) -> anndata.AnnData:
            group = _open_row_store(row, bucket_clients)
            return anndata.AnnData(obs=_read_obs(group, row, plan, column_names)[0])

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            parts = list(pool.map(read, records))
        if not parts:
            if not (self.catalog["organism"] == organism).any():
                raise ValueError(f"the sources hold no store of {organism}")
            return _empty_obs(column_names)
        # `anndata.concat` gives the frame the dtypes of the `get_anndata` result.
        result = cast("pd.DataFrame", anndata.concat(parts, join="inner").obs)
        if not result.index.is_unique:
            raise SourceConflict("the cell key is not unique across the result")
        _string_categories(result)
        return result

    def get_var(
        self, organism: str, var_filter: SelectorLike | None = None
    ) -> pd.DataFrame:
        """Return the `var` of `organism`: the pinned gene reference, as the stores hold it.

        The frame is the `var` of a `get_anndata` result without `var_ids`. Every
        store of one organism holds the same reference (design 1.5), so the SDK
        reads the `var` of one store. The frame leaves out the `measured` column,
        which describes one dataset.

        `var_filter` is a selector on the `var` columns, or None for every gene. The
        frame then holds the genes where it is true, in reference order. `A.var.index`
        is the `feature_id`. The kind of each column follows from its dtype: a
        boolean column is `BOOL`, another numeric column is `NUMBER`, and the other
        columns and the index are `TEXT`. A column that `var` does not hold raises
        ValueError.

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

    def count_cells(self, organism: str, obs_filter: SelectorLike | None = None) -> int:
        """Return the number of cells of `organism` where `obs_filter` is true.

        The SDK opens no store. Each catalog row holds the number of cells of each
        combination of the counted values in its store, and the SDK evaluates the
        selector once for each combination. A cell matches by the rule of
        `get_anndata`, so the count equals the `n_obs` of the result of
        `get_anndata`. The count does not apply the checks of design 4.3, because a
        count joins no matrices.

        The selector takes the columns of `catalog.COUNTED`, `dataset_id`, and
        `is_primary_data`. A selector on another column raises ValueError. A
        catalog without the `cell_counts` column raises ValueError.
        """
        plan = _plan(obs_filter)
        counted = {"dataset_id", "is_primary_data", *_catalog.COUNTED}
        uncounted = [] if plan is None else sorted(plan.analysis.columns - counted)
        if uncounted:
            raise ValueError(f"the catalog counts no {uncounted}; use get_anndata")
        counts = self._cell_counts()
        scoped = _catalog.organism_rows(self.catalog, organism)
        rows = counts[counts["dataset_version_id"].isin(scoped["dataset_version_id"])]
        n_cells = rows["n_cells"].to_numpy()
        if plan is None:
            return int(n_cells.sum())
        # Each entry is one group of cells that share the counted values, so the
        # selector evaluates once for each entry. A null is a group of its own.
        dataset_ids = dict(
            zip(scoped["dataset_version_id"], scoped["dataset_id"], strict=True)
        )
        names = sorted(plan.analysis.columns - {"dataset_id"})
        # The table has one row for each entry, also when it has no other column.
        entries = pa.Table.from_pandas(
            rows[names].assign(dataset_id=rows["dataset_version_id"].map(dataset_ids)),
            preserve_index=False,
        )
        values, _ = _selectors.evaluate(entries, plan.expr, plan.analysis)
        return int(n_cells[values].sum())

    def _candidates(self, organism: str, plan: "_Plan | None") -> pd.DataFrame:
        """The catalog rows of `organism` that can hold a selected cell.

        The value sets of each row decide (`census2_sdk.value_sets`). The `whole`
        column is true for a row whose every cell matches, and the SDK reads no
        selector column of its store. Without a plan, every row is whole.
        """
        rows = _catalog.organism_rows(self.catalog, organism)
        if plan is None:
            return rows.assign(whole=True)
        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        keep, whole = _value_sets.test(records, plan.catalog_expr, plan.analysis)
        return rows[keep].assign(whole=whole[keep])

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


# The kind of each `obs` column for a selector, from the store format. A
# multi-valued column takes `has_any` and `has_all`. The obs index is not a key, so a
# selector cannot read it: the result replaces it with the cell key.
_KIND_OF_TYPE = {
    ColType.CATEGORY: Kind.TEXT,
    ColType.STRING: Kind.TEXT,
    ColType.BOOL: Kind.BOOL,
    ColType.INT64: Kind.NUMBER,
    ColType.FLOAT64: Kind.NUMBER,
}
OBS_KINDS: Mapping[str | None, Kind] = {
    name: Kind.MULTI_VALUE if name in MULTIVALUED else _KIND_OF_TYPE[col_type]
    for name, col_type in OBS_COLUMNS
}


@dataclass(frozen=True)
class _Plan:
    """The plan of an obs selector: its analysis, and its expressions.

    `expr` evaluates the selector on the cells of a store, and `catalog_expr` on the
    value sets of the catalog rows (`census2_sdk.value_sets`).
    """

    analysis: Analysis
    expr: nw.Expr
    catalog_expr: nw.Expr


def _plan(obs_filter: SelectorLike | None) -> _Plan | None:
    """The plan of `obs_filter`, or None for every cell. `analyze` checks the selector."""
    if obs_filter is None:
        return None
    analysis = _selectors.analyze(obs_filter, "obs", OBS_KINDS)
    return _Plan(
        analysis,
        _selectors.compile(obs_filter, sep=MULTIVALUE_SEP),
        _selectors.compile(obs_filter, sep=MULTIVALUE_SEP, catalog=True),
    )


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
    obs: zarr.Group, row: dict[str, Any], plan: _Plan | None
) -> tuple[np.ndarray, dict[str, obs_read.ColumnData]]:
    """Round 1: the positions of the selected cells of one store.

    Without a plan, or for a row that the catalog proved whole, the store keeps
    every cell and reads no column. Otherwise the SDK reads the columns of the
    selector and evaluates it. A selector column that
    the store does not hold raises `ValueError`. The columns that it read go back
    with the positions, so that round 2 does not read them again.
    """
    store_uri = str(row["store_uri"])
    if plan is None or row["whole"]:
        return np.arange(_n_obs(obs)), {}
    held = cast("list[str]", obs.attrs["column-order"])
    names = sorted(plan.analysis.columns)
    missing = sorted(set(names) - set(held))
    if missing:
        raise ValueError(
            f"{store_uri}: obs has no column {missing}, which the obs filter reads"
        )
    data = obs_read.read_columns(obs, names, _listed(row))
    table = obs_read.table(data, _n_obs(obs) if not data else _length(data))
    try:
        values, _ = _selectors.evaluate(table, plan.expr, plan.analysis)
    except Exception as error:
        error.add_note(f"in the obs filter of {store_uri}")
        raise
    return np.flatnonzero(values), data


def _length(data: Mapping[str, obs_read.ColumnData]) -> int:
    """The number of cells of the columns of `data`."""
    first = next(iter(data.values()))
    return len(first.codes if isinstance(first, obs_read.Codes) else first.values)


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

    When the store keeps no cell, the frame has zero rows, and its columns come from
    the metadata of the store. The SDK then reads no other column, so the checks of
    `dataset_id` and of the cell key do not run.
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
    dataset_id = str(row["dataset_id"])
    if not keep.size:
        frame = pd.DataFrame({c: obs_read.empty_column(obs[c]) for c in [*names, key]})
    else:
        unread = [c for c in names if c not in data]
        data = {**data, **obs_read.read_columns(obs, unread, _listed(row))}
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
    plan: _Plan | None,
    column_names: Sequence[str] | None = None,
) -> tuple[pd.DataFrame, np.ndarray]:
    """The `obs` of the selected cells of one store, and their row positions.

    The index is the cell key, `<dataset_id>_<observation_joinid>`, and it has no
    name. A store that selects no cell reads no other `obs` column (see
    `_obs_frame`).
    """
    obs = group["obs"]
    if not isinstance(obs, zarr.Group):
        raise TypeError(f"{row['store_uri']}: obs must be an encoded dataframe")
    keep, data = _select(obs, row, plan)
    return _obs_frame(obs, row, keep, data, column_names), keep


# The dtype that a read of a store gives the strings of `obs`.
_STRING = pd.StringDtype(na_value=np.nan)


def _string_categories(obs: pd.DataFrame) -> None:
    """Give string categories to each categorical column of `obs` without a category.

    A part keeps only the categories that its selected cells use. `anndata.concat`
    gives the object dtype to the categories of a column whose parts use none, and a
    read of a store gives strings.
    """
    for name in obs.columns:
        column = obs[name]
        if (
            isinstance(column.dtype, pd.CategoricalDtype)
            and column.cat.categories.empty
        ):
            obs[name] = column.cat.set_categories(pd.Index([], dtype=_STRING))


def _empty_obs(column_names: Sequence[str] | None = None) -> pd.DataFrame:
    """The `obs` of a result without a cell, for a query that opened no store.

    The columns and their types come from `store_format.OBS_COLUMNS`, and the dtypes
    are those that a read of a store gives. `column_names` names the columns of the
    frame, as in `_read_obs`.
    """
    types = dict(OBS_COLUMNS)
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
    plan: _Plan | None,
    layers: Sequence[str],
    bucket_clients: _catalog.Clients | None,
    genes: pd.Index,
    column_names: Sequence[str] | None = None,
) -> anndata.AnnData:
    """The selected cells of one store. `X` holds the counts on the reference genes.

    `var` holds only the index, the `feature_id`s, which is all that `get_anndata`
    compares. `get_anndata` reads the var columns from one store. `layers` names
    the layers to calculate from the counts. `bucket_clients` holds the obstore clients
    of the query (`catalog.clients`). `column_names` names the `obs` columns, as in
    `_obs_frame`, and the normalized layer also reads `assay_ontology_term_id`.

    A store that selects no cell reads no `var` and no data of `X`. Its part has zero
    rows, and `genes`, the genes of the reference, as its `var`.
    """
    group = _open_row_store(row, bucket_clients)
    named = None if column_names is None else list(dict.fromkeys(column_names))
    needed = named
    if named is not None and "normalized" in layers:
        needed = list(dict.fromkeys([*named, "assay_ontology_term_id"]))
    obs, keep = _read_obs(group, row, plan, needed)
    var_group = group["var"]
    if not isinstance(var_group, zarr.Group):
        raise TypeError(f"{row['store_uri']}: var must be an encoded dataframe")
    if keep.size:
        index = read_elem(var_group[str(var_group.attrs["_index"])])
        var = pd.DataFrame(index=pd.Index(np.asarray(index).astype(str)))
    else:
        var = pd.DataFrame(index=genes)
    x = _rows(group["X"], keep)
    computed = {}
    if "normalized" in layers:
        assay = obs["assay_ontology_term_id"].astype(str)
        full_gene = assay.isin(_normalize.FULL_GENE_ASSAYS).to_numpy()
        length = None
        if full_gene.any():
            length = np.asarray(read_elem(var_group["feature_length"]), dtype=np.int64)
        computed["normalized"] = _normalize.normalized(x, full_gene, length)
    if named is not None:
        obs = obs[named]
    return anndata.AnnData(X=x, obs=obs, var=var, layers=computed)


def _var_kinds(var: pd.DataFrame) -> dict[str | None, Kind]:
    """The kind of each `var` column for a selector, from its dtype.

    A boolean column is `BOOL`, another numeric column is `NUMBER`, and the other
    columns and the index (the key `None`) are `TEXT`.
    """
    kinds: dict[str | None, Kind] = {None: Kind.TEXT}
    for name, dtype in var.dtypes.items():
        if pd.api.types.is_bool_dtype(dtype):
            kinds[str(name)] = Kind.BOOL
        elif pd.api.types.is_numeric_dtype(dtype):
            kinds[str(name)] = Kind.NUMBER
        else:
            kinds[str(name)] = Kind.TEXT
    return kinds


def _select_var(var: pd.DataFrame, var_filter: SelectorLike) -> np.ndarray:
    """The positions of the genes of `var` where `var_filter` is true.

    The selector reads the columns of `var`, and the index as `A.var.index`. A
    column that `var` does not hold raises ValueError.
    """
    analysis = _selectors.analyze(var_filter, "var", _var_kinds(var))
    columns = {
        name: var.index.to_series() if name == INDEX else var[name]
        for name in sorted(analysis.columns)
    }
    table = pa.Table.from_pandas(pd.DataFrame(columns), preserve_index=False)
    expr = _selectors.compile(var_filter, sep=MULTIVALUE_SEP)
    values, _ = _selectors.evaluate(table, expr, analysis)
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


def _gene_positions(genes: pd.Index, var_ids: Sequence[str] | pd.Index) -> np.ndarray:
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
