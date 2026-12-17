"""Tests for the catalog and the query path. No network, no AWS.

The fixture writes three small stores in the form that the writer produces: the
counts in `X`, a shared 20-gene reference as `var`, `observation_joinid` in `obs`,
and `dataset_id` first in `obs`. Each store's summary record, in the attributes of its root group, holds the
dataset's identifiers and `gene_reference_version`. Each store measured a different subset of the
reference genes, so the others are zero columns.
"""

import importlib.metadata
import shutil
import threading
from collections.abc import Iterable
from pathlib import Path
from typing import Any, Literal, cast

import anndata
import build_catalog
import census2_dataset_writer
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import zarr
from anndata.io import read_elem, write_elem
from zarr.abc.store import ByteRequest
from zarr.core.buffer import Buffer, BufferPrototype

import census2_sdk
from census2_sdk import catalog
from census2_sdk.selectors import A, SelectorLike

REFERENCE_IDS = [f"ENSG{j:011d}" for j in range(20)]

STORES = {
    # dataset_id: (n_obs, measured gene ids, tissues, diseases)
    "ds-a": (30, REFERENCE_IDS[:12], ["lung", "liver"], ["normal"]),
    "ds-b": (25, REFERENCE_IDS[5:20], ["lung"], ["normal ||  flu", "flu"]),
    "ds-c": (20, REFERENCE_IDS[::2], ["kidney"], ["normal"]),
}


def reference_var(ids: list[str]) -> pd.DataFrame:
    """A `var` in the writer's form: the reference, indexed by `feature_id`."""
    return pd.DataFrame(
        {
            "feature_id": ids,
            "feature_name": [f"GENE{j}" for j in range(len(ids))],
            "feature_version": ["1"] * len(ids),
            "feature_length": [1000] * len(ids),
            "feature_type": ["gene"] * len(ids),
        },
        index=ids,
    )


def make_store(
    dataset_id: str,
    n_obs: int,
    measured: list[str],
    tissues: list[str],
    diseases: list[str],
    seed: int,
    *,
    var_ids: list[str] = REFERENCE_IDS,
) -> anndata.AnnData:
    rng = np.random.default_rng(seed)
    x = sp.random(
        n_obs,
        len(var_ids),
        density=0.4,
        format="csr",
        dtype="float32",
        random_state=seed,
    )
    x.data = np.floor(x.data * 10) + 1
    # The genes that the dataset did not measure are zero columns.
    kept: Any = x.multiply(np.isin(var_ids, measured)[None, :])
    x = sp.csr_matrix(kept)
    obs = pd.DataFrame(
        {
            "dataset_id": pd.Categorical([dataset_id] * n_obs),
            "tissue": pd.Categorical(rng.choice(tissues, n_obs)),
            "disease": pd.Categorical(rng.choice(diseases, n_obs)),
            "assay_ontology_term_id": pd.Categorical(["EFO:0009922"] * n_obs),
            "is_primary_data": np.ones(n_obs, dtype=bool),
            "observation_joinid": pd.array([f"{dataset_id}-{i}" for i in range(n_obs)]),
        },
        index=[f"cell{i}" for i in range(n_obs)],
    )
    var = reference_var(var_ids)
    # The writer marks the dataset's assayed genes in var.
    var["measured"] = np.isin(var_ids, measured)
    adata = anndata.AnnData(X=x, obs=obs, var=var)
    adata.uns = {
        "schema_version": "7.1.0",
        "organism_ontology_term_id": "NCBITaxon:9606",
    }
    return adata


def write_one(
    prefix: Path,
    adata: anndata.AnnData,
    dataset_id: str,
) -> None:
    """One store and its summary record, as the writer writes them."""
    version_id = f"v-{dataset_id}"
    path = prefix / f"{version_id}.zarr"
    adata.write_zarr(path)
    record: census2_dataset_writer.SummaryRecord = {
        "version": census2_dataset_writer.SUMMARY_VERSION,
        "dataset_id": dataset_id,
        "dataset_version_id": version_id,
        "gene_reference_version": "GENCODE v48",
    }
    set_summary(path, dict(record))


def set_summary(path: Path, record: dict[str, Any] | None) -> None:
    """Set or remove the summary record in the store's root attributes.

    It writes the record as given, unchecked, so that a test can write a malformed one.
    """
    namespace = census2_dataset_writer.SUMMARY_NAMESPACE
    root = zarr.open_group(path, mode="r+")
    attrs = dict(root.attrs)
    attrs.pop(namespace, None)
    if record is not None:
        attrs[namespace] = {census2_dataset_writer.SUMMARY_KEY: record}
    root.attrs.clear()
    root.update_attributes(attrs)


@pytest.fixture(scope="module")
def corpus(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    root = tmp_path_factory.mktemp("corpus")
    prefix = root / "out"
    prefix.mkdir()
    for seed, (dataset_id, spec) in enumerate(STORES.items()):
        write_one(prefix, make_store(dataset_id, *spec, seed=seed), dataset_id)
    frame = build_catalog.build(str(prefix), root / "catalog.parquet")
    assert len(frame) == 3
    return {"root": root, "prefix": prefix, "catalog": root / "catalog.parquet"}


def one_store_catalog(
    tmp_path: Path,
    adata: anndata.AnnData,
    dataset_id: str,
) -> Path:
    prefix = tmp_path / "out"
    prefix.mkdir()
    write_one(prefix, adata, dataset_id)
    build_catalog.build(str(prefix), tmp_path / "catalog.parquet")
    return tmp_path / "catalog.parquet"


def expected(
    corpus: dict[str, Path], obs_filter: dict[str, str | list[str]]
) -> anndata.AnnData:
    """The answer by brute force: read every store whole and filter in pandas."""
    parts = []
    for dataset_id in STORES:
        adata = anndata.read_zarr(corpus["prefix"] / f"v-{dataset_id}.zarr")
        mask = np.ones(adata.n_obs, dtype=bool)
        for column, value in obs_filter.items():
            wanted = {value} if isinstance(value, str) else set(value)
            if column == "dataset_id":
                mask &= dataset_id in wanted
                continue
            series = adata.obs[column].astype(str)
            if column == "disease":
                mask &= np.array(
                    [
                        bool(wanted & {p.strip() for p in s.split(" || ")})
                        for s in series
                    ]
                )
            else:
                mask &= series.isin(wanted).to_numpy()
        sub = adata[mask].copy()
        obs = cast("pd.DataFrame", sub.obs).copy()
        obs.index = pd.Index(dataset_id + "_" + obs["observation_joinid"].astype(str))
        var = cast("pd.DataFrame", sub.var)
        parts.append(anndata.AnnData(X=X(sub), obs=obs, var=var))
    return anndata.concat(parts, join="inner")


def query(
    census: census2_sdk.Census, obs_filter: SelectorLike | None
) -> anndata.AnnData:
    """A query that must select cells."""
    result = census.get_anndata("homo_sapiens", obs_filter)
    assert result.n_obs
    return result


def X(adata: anndata.AnnData) -> sp.csr_matrix:
    return sp.csr_matrix(cast("Any", adata.X))


def same(left: anndata.AnnData, right: anndata.AnnData) -> None:
    assert set(left.obs_names) == set(right.obs_names)
    right = right[left.obs_names].copy()
    assert list(left.var_names) == list(right.var_names)
    assert np.array_equal(X(left).toarray(), X(right).toarray())
    for column in ("dataset_id", "observation_joinid", "tissue", "disease"):
        assert list(left.obs[column].astype(str)) == list(right.obs[column].astype(str))


def test_catalog_rows(corpus: dict[str, Path]) -> None:
    frame = catalog.load(corpus["catalog"])
    assert list(frame["dataset_id"]) == ["ds-a", "ds-b", "ds-c"]
    assert list(frame["n_obs"]) == [30, 25, 20]
    assert set(frame["organism"]) == {"homo_sapiens"}
    assert not frame["spatial"].any()
    assert frame["tissue_general"].isna().all()  # absent from the stores
    assert set(frame["gene_reference_version"]) == {"GENCODE v48"}


def candidates(census: census2_sdk.Census, selector: SelectorLike) -> list[str]:
    """The datasets that the catalog keeps for `selector`."""
    plan = census2_sdk._plan(selector)
    return list(census._candidates("homo_sapiens", plan)["dataset_id"])


def test_exclusion_is_conservative(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    assert census._candidates("homo_sapiens", None)["whole"].all()
    assert candidates(census, A.obs["tissue"] == "lung") == ["ds-a", "ds-b"]
    flu = A.obs["disease"].has_any(["flu"])
    assert candidates(census, flu) == ["ds-b"]  # membership in "normal ||  flu"
    # An absent column, and a column without a value set, prove nothing.
    assert len(candidates(census, A.obs["tissue_general"] == "lung")) == 3
    assert len(candidates(census, A.obs["donor_id"] == "x")) == 3
    assert candidates(census, A.obs["dataset_id"].is_in(["ds-c"])) == ["ds-c"]


# Each selector, and the same selection as a mapping for the brute force.
BRUTE_FORCE: list[tuple[SelectorLike, dict[str, str | list[str]]]] = [
    (A.obs["tissue"] == "lung", {"tissue": "lung"}),
    (A.obs["disease"].has_any(["flu"]), {"disease": "flu"}),
    (
        A.obs["tissue"].is_in(["lung", "kidney"])
        & A.obs["disease"].has_any(["normal"]),
        {"tissue": ["lung", "kidney"], "disease": "normal"},
    ),
    (
        (A.obs["dataset_id"] == "ds-b") & (A.obs["tissue"] == "lung"),
        {"dataset_id": "ds-b", "tissue": "lung"},
    ),
]


@pytest.mark.parametrize(
    ("obs_filter", "mapping"), BRUTE_FORCE, ids=[str(m) for _, m in BRUTE_FORCE]
)
def test_get_anndata_matches_brute_force(
    corpus: dict[str, Path],
    obs_filter: SelectorLike,
    mapping: dict[str, str | list[str]],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = query(census, obs_filter)
    assert list(result.var_names) == REFERENCE_IDS
    assert result.uns["census2"]["stores_in_catalog"] == 3
    same(result, expected(corpus, mapping))


def test_result_shape_and_provenance(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = query(census, A.obs["tissue"] == "lung")
    assert result.uns["census2"]["stores_opened"] == 2
    assert result.uns["census2"]["stores_whole"] == 1  # ds-b holds only lung
    assert result.uns["census2"]["sources"] == [str(corpus["catalog"])]
    assert result.obs.index.is_unique
    assert X(result).dtype == np.float32
    # var is the stores' var, with its reference columns and without `measured`.
    assert list(result.var.columns) == list(reference_var(REFERENCE_IDS).columns)


def test_concurrent_reads_match_one_at_a_time(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    obs_filter = A.obs["tissue"].is_in(["lung", "kidney"])  # selects all three stores
    census = census2_sdk.open_census([corpus["catalog"]])
    one = query(census, obs_filter)

    # Each read waits for all three, so a serial read times out. Each store then
    # waits for the next one in catalog order, so the first store finishes last.
    read_store = census2_sdk._read_store
    order = list(STORES)
    all_running = threading.Barrier(len(order), timeout=10)
    done = {dataset_id: threading.Event() for dataset_id in order}
    finished: list[str] = []

    def overlapping(row: dict[str, Any], *args: Any) -> anndata.AnnData:
        all_running.wait()
        part = read_store(row, *args)
        position = order.index(row["dataset_id"])
        if position + 1 < len(order):
            assert done[order[position + 1]].wait(timeout=10)
        finished.append(str(row["dataset_id"]))
        done[str(row["dataset_id"])].set()
        return part

    monkeypatch.setattr(census2_sdk, "_read_store", overlapping)
    many = census.get_anndata("homo_sapiens", obs_filter, max_workers=len(STORES))
    assert many is not None
    assert finished == list(reversed(STORES))
    assert list(many.obs_names) == list(one.obs_names)  # catalog order
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", many.obs), cast("pd.DataFrame", one.obs)
    )
    assert np.array_equal(X(many).toarray(), X(one).toarray())
    assert many.uns["census2"] == one.uns["census2"]


def test_stores_in_one_bucket_share_one_client(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    # Remote URIs in two buckets name the three stores. A local store stands in for
    # the obstore client of each bucket.
    made: list[str] = []

    def client(url: str) -> zarr.storage.LocalStore:
        made.append(url)
        return zarr.storage.LocalStore(corpus["root"], read_only=True)

    monkeypatch.setattr(catalog, "client", client)
    obs_filter = A.obs["tissue"].is_in(["lung", "kidney"])  # selects all three stores
    local = query(census2_sdk.open_census([corpus["catalog"]]), obs_filter)
    census = census2_sdk.open_census([corpus["catalog"]])
    names = [Path(uri).name for uri in census.catalog["store_uri"]]
    census.catalog["store_uri"] = [
        f"s3://{'a' if i else 'b'}/out/{name}" for i, name in enumerate(names)
    ]
    remote = census.get_anndata("homo_sapiens", obs_filter, max_workers=len(STORES))
    assert sorted(made) == ["s3://a", "s3://b"]  # one client for each bucket
    assert remote is not None
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", remote.obs), cast("pd.DataFrame", local.obs)
    )
    assert np.array_equal(X(remote).toarray(), X(local).toarray())


class RecordingStore(zarr.storage.WrapperStore[zarr.storage.LocalStore]):
    """A store that records the key of each object that zarr asks for."""

    def __init__(self, store: zarr.storage.LocalStore) -> None:
        super().__init__(store)
        self.asked: list[str] = []

    async def get(
        self,
        key: str,
        prototype: BufferPrototype,
        byte_range: ByteRequest | None = None,
    ) -> Buffer | None:
        self.asked.append(key)
        return await self._store.get(key, prototype, byte_range)


def test_open_store_asks_for_zarr_v3_metadata_only(corpus: dict[str, Path]) -> None:
    # A local store stands in for the obstore client of the bucket. `open_store`
    # names Zarr v3, so zarr asks for `zarr.json` and for no Zarr v2 metadata file.
    name = min(Path(uri).name for uri in corpus["prefix"].glob("*.zarr"))
    store = RecordingStore(zarr.storage.LocalStore(corpus["root"], read_only=True))
    group = catalog.open_store(f"s3://bucket/out/{name}", {"s3://bucket": store})
    assert "obs" in group
    assert store.asked == [f"out/{name}/zarr.json"]
    assert catalog.ZARR_FORMAT == census2_dataset_writer.ZARR_FORMAT


@pytest.mark.parametrize(
    ("uri", "split"),
    [
        ("s3://bucket/out/v-1.zarr/", ("s3://bucket", "out/v-1.zarr")),
        ("gs://bucket/a.zarr", ("gs://bucket", "a.zarr")),
        ("az://container/a.zarr", ("az://container", "a.zarr")),
        ("s3://bucket", ("s3://bucket", "")),
        ("s3://bucket/", ("s3://bucket", "")),
        # These URIs keep a client of their own, which reads them as obstore does.
        ("https://account.blob.core.windows.net/container/a.zarr", None),
        ("abfs://container@account.dfs.core.windows.net/a.zarr", None),
        ("s3://bucket/a.zarr?versionId=1", None),
        ("s3://bucket/a%20b.zarr", None),
        ("s3://bucket/%FF.zarr", None),
        ("s3://bucket/a\\b.zarr", None),
        ("s3://bucket/a/../b.zarr", None),
        ("s3://bucket/a//b.zarr", None),
        ("s3://bucket//", None),
        ("s3://user@bucket/a.zarr", None),
    ],
)
def test_split_remote(uri: str, split: tuple[str, str] | None) -> None:
    assert catalog.split_remote(uri) == split


@pytest.mark.parametrize("max_workers", [0, -1])
def test_max_workers_must_be_positive(
    corpus: dict[str, Path], max_workers: int
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    with pytest.raises(ValueError, match="max_workers"):
        census.get_anndata(
            "homo_sapiens", A.obs["tissue"] == "lung", max_workers=max_workers
        )


OBS_NAMES = [name for name, _ in census2_dataset_writer.OBS_COLUMNS]


def test_empty_result_when_the_catalog_excludes_every_store(
    corpus: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The result has zero rows, the `obs` columns of the store format, and `var`."""
    census = census2_sdk.open_census([corpus["catalog"]])
    var = census.get_var("homo_sapiens")
    # The SDK opens no store for cells.
    monkeypatch.setattr(census2_sdk, "_read_store", None)
    result = census.get_anndata("homo_sapiens", A.obs["tissue"] == "brain")
    assert result.shape == (0, len(REFERENCE_IDS))
    assert list(result.obs.columns) == OBS_NAMES
    assert result.obs.index.name is None
    pd.testing.assert_frame_equal(cast("pd.DataFrame", result.var), var)
    assert X(result).dtype == np.float32
    assert result.uns["census2"]["stores_in_catalog"] == 3
    assert result.uns["census2"]["stores_opened"] == 0
    result.write_h5ad(tmp_path / "empty.h5ad")
    back = anndata.read_h5ad(tmp_path / "empty.h5ad")
    assert back.shape == result.shape and list(back.obs.columns) == OBS_NAMES


def without_tissue(corpus: dict[str, Path], tmp_path: Path) -> census2_sdk.Census:
    """The test stores, through a catalog without the `tissue` column.

    The catalog then keeps each store for a filter on `tissue`, and the read decides.
    """
    path = tmp_path / "no-tissue.parquet"
    catalog.load(corpus["catalog"]).drop(columns=["tissue"]).to_parquet(path)
    return census2_sdk.open_census([path])


def test_empty_result_when_the_stores_hold_no_matching_cell(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """The result has zero rows, the `obs` columns of the opened stores, and `var`.

    A store that selects no cell reads no other `obs` column, so its columns and
    their types come from the metadata of the store.
    """
    census = without_tissue(corpus, tmp_path)
    lung = query(census, A.obs["tissue"] == "lung")
    result = census.get_anndata("homo_sapiens", A.obs["tissue"] == "brain")
    assert result.shape == (0, len(REFERENCE_IDS))
    assert kinds(result.obs) == kinds(lung.obs)
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.var), census.get_var("homo_sapiens")
    )
    assert X(result).dtype == X(lung).dtype
    assert result.uns["census2"]["stores_opened"] == 3


@pytest.mark.parametrize("opened", [False, True])
def test_empty_result_holds_the_layers(
    corpus: dict[str, Path], tmp_path: Path, opened: bool
) -> None:
    """An empty result has each layer of `layers`, with or without an opened store."""
    census = census2_sdk.open_census([corpus["catalog"]])
    if opened:
        census = without_tissue(corpus, tmp_path)
    brain = A.obs["tissue"] == "brain"
    result = census.get_anndata("homo_sapiens", brain, layers=["normalized"])
    assert result.uns["census2"]["stores_opened"] == (3 if opened else 0)
    layer = result.layers["normalized"]
    assert sp.issparse(layer) and layer.shape == (0, len(REFERENCE_IDS))
    assert layer.dtype == np.float32
    assert "normalized" not in census.get_anndata("homo_sapiens", brain).layers


def writer_store(dataset_id: str) -> anndata.AnnData:
    """A store whose `obs` holds every column of `OBS_COLUMNS`, typed as the writer types it."""
    adata = make_store(dataset_id, 6, REFERENCE_IDS[:3], ["lung"], ["normal"], 3)
    obs = cast("pd.DataFrame", adata.obs)
    col_type = census2_dataset_writer.ColType
    for name, kind in census2_dataset_writer.OBS_COLUMNS:
        if kind is col_type.STRING:
            obs[name] = obs[name].to_numpy(dtype=object)
        elif name in obs.columns:
            continue
        elif kind is col_type.CATEGORY:
            obs[name] = pd.Categorical(["value"] * len(obs))
        else:
            obs[name] = np.zeros(len(obs), dtype=kind.value)
    adata.obs = obs[OBS_NAMES]
    return adata


def kinds(obs: object) -> list[tuple[str, str, str]]:
    """The name and the dtype of each column and, for a categorical, of its categories."""
    frame = cast("pd.DataFrame", obs)
    out = [("index", str(frame.index.dtype), "")]
    for name in frame.columns:
        dtype = frame[name].dtype
        if isinstance(dtype, pd.CategoricalDtype):
            out.append((str(name), "category", str(dtype.categories.dtype)))
        else:
            out.append((str(name), str(dtype), ""))
    return out


def test_empty_result_has_the_types_of_a_store_read(tmp_path: Path) -> None:
    """With and without an opened store, an empty result has the same columns and types.

    The first catalog proves that the store holds no brain cell, so the SDK opens no
    store and takes the columns from `OBS_COLUMNS`. The second catalog lacks the
    `tissue` column, so the SDK opens the store and takes the columns from it.
    """
    path = one_store_catalog(tmp_path, writer_store("ds-w"), "ds-w")
    catalog.load(path).drop(columns=["tissue"]).to_parquet(
        tmp_path / "no-tissue.parquet", index=False
    )
    listed = census2_sdk.open_census([path])
    opened = census2_sdk.open_census([tmp_path / "no-tissue.parquet"])
    brain = A.obs["tissue"] == "brain"
    columns = ["sex", "nnz", "observation_joinid", "is_primary_data", "raw_sum"]
    for layers in ([], ["normalized"]):
        from_list = listed.get_anndata("homo_sapiens", brain, layers=layers)
        from_store = opened.get_anndata("homo_sapiens", brain, layers=layers)
        assert from_list.uns["census2"]["stores_opened"] == 0
        assert from_store.uns["census2"]["stores_opened"] == 1
        assert from_list.shape == from_store.shape == (0, len(REFERENCE_IDS))
        assert kinds(from_list.obs) == kinds(from_store.obs)
        assert [name for name, _, _ in kinds(from_list.obs)] == ["index", *OBS_NAMES]
        assert kinds(from_list.var) == kinds(from_store.var)
        assert list(from_list.var_names) == list(from_store.var_names)
        assert X(from_list).dtype == X(from_store).dtype
        assert list(from_list.layers) == list(from_store.layers)
    for column_names in (None, columns):
        obs_list = listed.get_obs("homo_sapiens", brain, column_names=column_names)
        obs_store = opened.get_obs("homo_sapiens", brain, column_names=column_names)
        assert len(obs_list) == len(obs_store) == 0
        assert kinds(obs_list) == kinds(obs_store)
        assert list(obs_list.columns) == (column_names or OBS_NAMES)


def test_over_exclusion_is_visible(corpus: dict[str, Path]) -> None:
    """The check the harness relies on: drop a true candidate, the result shrinks."""
    census = census2_sdk.open_census([corpus["catalog"]])
    full = query(census, A.obs["tissue"] == "lung")
    census.catalog = census.catalog[census.catalog["dataset_id"] != "ds-a"]
    mutated = query(census, A.obs["tissue"] == "lung")
    assert set(mutated.obs_names) < set(full.obs_names)


def test_dataset_in_two_sources(corpus: dict[str, Path]) -> None:
    with pytest.raises(census2_sdk.SourceConflict, match="more than one source"):
        census2_sdk.open_census([corpus["catalog"], corpus["catalog"]])


def test_spatial_mix_refused(corpus: dict[str, Path], tmp_path: Path) -> None:
    frame = catalog.load(corpus["catalog"])
    frame.loc[frame["dataset_id"] == "ds-a", "spatial"] = True
    frame.to_parquet(tmp_path / "catalog.parquet", index=False)
    census = census2_sdk.open_census([tmp_path / "catalog.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match="spatial"):
        query(census, A.obs["tissue"] == "lung")
    # Excluding the spatial store makes the rest compose.
    assert query(census, A.obs["dataset_id"] == "ds-b").n_obs == 25


def test_store_with_another_var_refused(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """A store whose genes are in another order cannot concatenate by position."""
    prefix = tmp_path / "out"
    prefix.mkdir()
    for seed, dataset_id in enumerate(["ds-a", "ds-x"]):
        # The first gene keeps its position, and the other genes are in reverse order.
        other = [REFERENCE_IDS[0], *REFERENCE_IDS[:0:-1]]
        var_ids = REFERENCE_IDS if dataset_id == "ds-a" else other
        adata = make_store(
            dataset_id, 5, REFERENCE_IDS, ["lung"], ["normal"], seed, var_ids=var_ids
        )
        write_one(prefix, adata, dataset_id)
    build_catalog.build(str(prefix), tmp_path / "catalog.parquet")
    census = census2_sdk.open_census([tmp_path / "catalog.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match="v-ds-x.zarr: var differs"):
        census.get_anndata("homo_sapiens")
    # The two stores hold this gene, and the check still compares every gene.
    with pytest.raises(census2_sdk.SourceConflict, match="v-ds-x.zarr: var differs"):
        census.get_anndata("homo_sapiens", var_ids=REFERENCE_IDS[:1])


def test_row_without_a_recorded_reference_refused(tmp_path: Path) -> None:
    """A catalog row that names no reference is refused.

    The builder refuses a summary record without a reference, so the test removes the
    value from the catalog row.
    """
    adata = make_store("ds-u", 5, REFERENCE_IDS, ["lung"], ["normal"], 7)
    path = one_store_catalog(tmp_path, adata, "ds-u")
    frame = catalog.load(path)
    frame["gene_reference_version"] = None
    frame.to_parquet(path, index=False)
    census = census2_sdk.open_census([path])
    with pytest.raises(census2_sdk.SourceConflict, match="no gene_reference_version"):
        census.get_anndata("homo_sapiens")


def test_absent_column_raises(corpus: dict[str, Path]) -> None:
    """The catalog keeps a store whose obs lacks the column; the read then raises."""
    census = census2_sdk.open_census([corpus["catalog"]])
    with pytest.raises(ValueError, match=r"obs has no column \['tissue_general'\]"):
        census.get_anndata("homo_sapiens", A.obs["tissue_general"] == "lung")


def test_catalog_without_a_column_keeps_the_dataset(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """A catalog that lacks an indexed column proves nothing about it (design 2.2).

    Alone, and mixed with a catalog that has the column, the dataset stays in and
    the read decides. An unrecorded `spatial` value refuses a result of two or
    more stores. An unrecorded `gene_reference_version` refuses the row.
    """
    frame = catalog.load(corpus["catalog"])
    full = frame[frame["dataset_id"] != "ds-c"]
    partial = frame[frame["dataset_id"] == "ds-c"]
    full.to_parquet(tmp_path / "full.parquet", index=False)
    partial.drop(columns=["tissue"]).to_parquet(
        tmp_path / "no-tissue.parquet", index=False
    )
    partial.drop(columns=["spatial"]).to_parquet(
        tmp_path / "no-spatial.parquet", index=False
    )
    partial.drop(columns=["gene_reference_version"]).to_parquet(
        tmp_path / "no-version.parquet", index=False
    )

    # The catalog keeps the store; its cells hold no lung, so the result is empty.
    alone = census2_sdk.open_census([tmp_path / "no-tissue.parquet"])
    assert len(candidates(alone, A.obs["tissue"] == "lung")) == 1
    assert alone.get_anndata("homo_sapiens", A.obs["tissue"] == "lung").n_obs == 0

    mixed = census2_sdk.open_census(
        [tmp_path / "full.parquet", tmp_path / "no-tissue.parquet"]
    )
    result = query(mixed, A.obs["tissue"] == "lung")
    assert result.uns["census2"]["stores_opened"] == 3
    assert result.n_obs == expected(corpus, {"tissue": "lung"}).n_obs
    assert query(mixed, A.obs["tissue"] == "kidney").n_obs == 20

    unknown = census2_sdk.open_census(
        [tmp_path / "full.parquet", tmp_path / "no-spatial.parquet"]
    )
    assert query(unknown, A.obs["tissue"] == "kidney").n_obs == 20
    with pytest.raises(census2_sdk.SourceConflict, match=r"no spatial.*ds-c"):
        unknown.get_anndata("homo_sapiens", A.obs["dataset_id"].is_in(["ds-a", "ds-c"]))

    unpinned = census2_sdk.open_census([tmp_path / "no-version.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match=r"no gene_reference.*ds-c"):
        unpinned.get_anndata("homo_sapiens", A.obs["tissue"] == "kidney")


def test_is_in_takes_any_iterable(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    generator = (t for t in ["lung", "kidney"])
    result = query(census, A.obs["tissue"].is_in(generator))
    same(result, expected(corpus, {"tissue": ["lung", "kidney"]}))


class LoggedStore(zarr.storage.WrapperStore[Any]):
    """A local store that records the key of each read in `keys`."""

    keys: list[str]

    async def get(self, key: str, prototype: Any, byte_range: Any = None) -> Any:
        self.keys.append(key)
        return await self._store.get(key, prototype, byte_range)

    async def get_partial_values(
        self, prototype: Any, key_ranges: Iterable[tuple[str, Any]]
    ) -> list[Any]:
        key_ranges = list(key_ranges)
        self.keys.extend(key for key, _ in key_ranges)
        return list(await self._store.get_partial_values(prototype, key_ranges))


def log_reads(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Open each store through a `LoggedStore`, and return the list of its keys."""
    keys: list[str] = []

    def logged(uri: Any, bucket_clients: Any = None) -> zarr.Group:
        store = LoggedStore(zarr.storage.LocalStore(str(uri), read_only=True))
        store.keys = keys
        return zarr.open_group(store, mode="r")

    monkeypatch.setattr(census2_sdk, "open_store", logged)
    return keys


def read_arrays(keys: list[str]) -> set[str]:
    """The arrays whose chunks a store read took, as `obs/tissue/codes`."""
    return {k.rsplit("/c/", 1)[0] for k in keys if "/c/" in k}


def test_obs_index_is_not_read(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The SDK decodes no source cell name."""
    keys = log_reads(monkeypatch)
    query(census2_sdk.open_census([corpus["catalog"]]), A.obs["tissue"] == "lung")
    read = read_arrays(keys)
    assert not [k for k in read if k.startswith("obs/_index")]
    assert "obs/observation_joinid/values" in read
    assert "obs/dataset_id/codes" in read


@pytest.mark.parametrize("unused", [False, True])
def test_categories_come_from_the_catalog_row(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, unused: bool
) -> None:
    """A listed column reads only its codes, and equals the column that anndata reads.

    A store with a category that the row does not list reads its categories. The
    result keeps only the categories in use.
    """
    adata = make_store("ds-c", 8, REFERENCE_IDS[:3], ["lung"], ["normal"], 4)
    values = ["lung", "kidney", None, "lung", "heart", None, "kidney", "lung"]
    tissue = pd.Categorical(values)
    adata.obs["tissue"] = tissue.add_categories(["liver"]) if unused else tissue
    path = one_store_catalog(tmp_path, adata, "ds-c")
    keys = log_reads(monkeypatch)
    result = census2_sdk.open_census([path]).get_anndata("homo_sapiens")
    read = read_arrays(keys)
    assert ("obs/tissue/categories" in read) == unused
    assert "obs/disease/categories" not in read
    assert "obs/dataset_id/categories" in read  # the check of the dataset
    store = zarr.open_group(tmp_path / "out" / "v-ds-c.zarr", mode="r")
    stored = cast("pd.DataFrame", read_elem(store["obs"]))
    for column in ("tissue", "disease"):
        pd.testing.assert_extension_array_equal(
            result.obs[column].array, stored[column].array.remove_unused_categories()
        )
    assert int(result.obs["tissue"].isna().sum()) == 2


def test_catalog_refuses_unsorted_categories(tmp_path: Path) -> None:
    """The SDK takes the categories from the row, so the row needs the writer's order."""
    adata = make_store("ds-u", 4, REFERENCE_IDS[:3], ["lung"], ["normal"], 5)
    adata.obs["tissue"] = pd.Categorical(
        ["lung", "kidney", "lung", "kidney"], categories=["lung", "kidney"]
    )
    with pytest.raises(ValueError, match="tissue: the categories are not sorted"):
        one_store_catalog(tmp_path, adata, "ds-u")


@pytest.mark.parametrize(
    ("encoding", "dtype"),
    [
        ("nullable-string-array", "string"),
        ("nullable-string-array", pd.StringDtype(na_value=np.nan)),
        ("categorical", "category"),
    ],
)
def test_cell_key_checked_on_kept_cells(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    encoding: str,
    dtype: str | pd.StringDtype,
) -> None:
    """A bad key in a dropped cell passes. The writer checks every cell."""
    adata = make_store("ds-d", 6, REFERENCE_IDS[:3], ["lung"], ["normal"], 3)
    adata.obs["tissue"] = pd.Categorical(["kidney"] * 2 + ["lung"] * 2 + ["heart"] * 2)
    catalog = one_store_catalog(tmp_path, adata, "ds-d")
    # write_zarr makes a categorical of repeated strings, so write the key again.
    store = tmp_path / "out" / "v-ds-d.zarr"
    obs = zarr.open_group(store / "obs", mode="r+")
    keys = pd.Series(["k", "k", "l", "m", None, "n"], dtype=dtype).array
    write_elem(obs, "observation_joinid", keys)
    zarr.consolidate_metadata(store)
    node = obs["observation_joinid"]
    assert node.attrs["encoding-type"] == encoding
    column: Any = read_elem(node)
    stored = column.dtype
    empty = census2_sdk.obs_read.take_rows(node, np.array([], dtype=int))
    assert str(empty.dtype) == str(stored)
    census = census2_sdk.open_census([catalog])
    result = census.get_anndata("homo_sapiens", A.obs["tissue"] == "lung")
    assert result is not None
    assert list(result.obs["observation_joinid"]) == ["l", "m"]
    # A categorical key keeps only the categories of the kept cells.
    assert str(result.obs["observation_joinid"].dtype) == str(stored)
    for tissue in ("kidney", "heart"):
        with pytest.raises(ValueError, match="null or not unique"):
            census.get_anndata("homo_sapiens", A.obs["tissue"] == tissue)


@pytest.mark.parametrize("na_value", [pd.NA, np.nan])
@pytest.mark.parametrize("old_pyarrow", [False, True])
def test_string_rows_equal_the_anndata_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, na_value: Any, old_pyarrow: bool
) -> None:
    """The pyarrow route gives the array that `read_elem` gives, nulls included.

    `old_pyarrow` forces the object route that pyarrow before 26 takes.
    """
    import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types

    root = zarr.open_group(tmp_path / "s.zarr", mode="w")
    keys = pd.array(["k", "l", None, "m", "n"], dtype=pd.StringDtype(na_value=na_value))
    write_elem(root, "key", keys)
    node = root["key"]
    assert node.attrs["encoding-type"] == "nullable-string-array"
    if old_pyarrow:
        real = pa.array

        def refuse(values: Any, **kwargs: Any) -> Any:
            if values.dtype != object:
                raise pa.ArrowNotImplementedError("Unsupported numpy type")
            return real(values, **kwargs)

        monkeypatch.setattr(pa, "array", refuse)
    rows = np.array([0, 2, 3])
    got = census2_sdk.obs_read.take_rows(node, rows)
    monkeypatch.undo()
    want: Any = read_elem(node)
    assert got.dtype == want.dtype
    assert type(got) is type(want[rows])
    assert pd.Series(got).equals(pd.Series(want[rows]))
    assert pd.isna(got[1])


def test_malformed_store_refused(tmp_path: Path) -> None:
    """A store node of the wrong kind raises a TypeError that names the node.

    A full-gene assay without `feature_length` raises a ValueError.
    """
    root = zarr.open_group(tmp_path / "s.zarr", mode="w")
    with pytest.raises(TypeError, match="/X must be an encoded sparse matrix"):
        census2_sdk._rows(root.create_array("X", shape=(1,), dtype="i4"), np.array([0]))
    key = root.create_group(
        "key", attributes={"encoding-type": "nullable-string-array"}
    )
    key.create_group("values")
    key.create_array("mask", shape=(1,), dtype="bool")
    with pytest.raises(TypeError, match="/key must hold a values and a mask array"):
        census2_sdk.obs_read.take_rows(key, np.array([0]))
    with pytest.raises(ValueError, match="needs feature_length"):
        census2_sdk.normalize.normalized(sp.csr_matrix([[1]]), np.array([True]), None)


@pytest.mark.parametrize(
    ("fmt", "max_runs", "row_reads"),
    [("csr", census2_sdk.MAX_RUNS, 0), ("csr", 3, 1), ("csc", census2_sdk.MAX_RUNS, 3)],
)
def test_rows_read_runs_as_ranges(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    fmt: Literal["csr", "csc"],
    max_runs: int,
    row_reads: int,
) -> None:
    """Each selection equals the matrix rows.

    anndata's row read runs above MAX_RUNS runs, and for a CSC matrix.
    """
    x = sp.random(50, 7, density=0.3, format="csr", dtype="float32", random_state=0)
    group = zarr.open_group(tmp_path / "x.zarr", mode="w")
    anndata.io.write_elem(group, "X", x.asformat(fmt))
    monkeypatch.setattr(census2_sdk, "MAX_RUNS", max_runs)
    calls: list[Any] = []

    def spy(node: Any) -> Any:
        calls.append(node)
        return anndata.io.sparse_dataset(node)

    monkeypatch.setattr(census2_sdk, "sparse_dataset", spy)
    dense = x.toarray()
    for keep in ([], [3], list(range(10, 20)), [0, 1, 2, 9, 30, 31, 49]):
        rows = np.array(keep, dtype=np.int64)
        got = census2_sdk._rows(group["X"], rows)
        assert got.shape == (len(rows), 7) and np.array_equal(
            got.toarray(), dense[rows]
        )
    # Only the last selection has more than 3 runs (4). A CSC matrix uses the row
    # read for each selection that is not empty.
    assert len(calls) == row_reads


def test_null_is_not_a_value(corpus: dict[str, Path], tmp_path: Path) -> None:
    """A null obs value is absent from the catalog and matches no term.

    The store format holds no null in an indexed column, and the proof that every
    cell of a store matches relies on that rule. This store breaks the rule, so a
    store that the value sets prove whole keeps the null cells.
    """
    adata = make_store("ds-n", 6, REFERENCE_IDS[:3], ["lung"], ["normal"], 5)
    tissue = adata.obs["tissue"].cat.add_categories(["liver"])
    tissue.iloc[:2] = None
    adata.obs["tissue"] = tissue
    path = one_store_catalog(tmp_path, adata, "ds-n")
    assert list(catalog.load(path)["tissue"][0]) == ["lung"]
    census = census2_sdk.open_census([path])
    assert census.get_anndata("homo_sapiens", A.obs["tissue"] == "nan").n_obs == 0
    rows = census._candidates(
        "homo_sapiens", census2_sdk._plan(A.obs["tissue"] == "lung")
    )
    assert rows["whole"].all()
    assert query(census, A.obs["tissue"] == "lung").n_obs == 6  # the sharp edge


def test_recorded_reference_must_match_the_pin(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    frame = catalog.load(corpus["catalog"])
    frame["gene_reference_version"] = "GENCODE v47"
    frame.to_parquet(tmp_path / "v47.parquet", index=False)
    census = census2_sdk.open_census([tmp_path / "v47.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match="v47.*pinned.*v48"):
        query(census, A.obs["tissue"] == "lung")
    frame["gene_reference_version"] = "GENCODE v48"
    frame.to_parquet(tmp_path / "v48.parquet", index=False)
    census = census2_sdk.open_census([tmp_path / "v48.parquet"])
    assert query(census, A.obs["tissue"] == "lung").n_obs > 0


# --- the cell counts and count_cells ------------------------------------------

COUNT_FILTERS: list[SelectorLike | None] = [
    None,
    *(selector for selector, _ in BRUTE_FORCE),
    A.obs["assay_ontology_term_id"] == "EFO:0009922",
    A.obs["tissue"] == "brain",  # no store holds the value
    ~A.obs["tissue"].is_in(["lung"]) | A.obs["is_primary_data"],
]


@pytest.mark.parametrize("obs_filter", COUNT_FILTERS)
def test_count_cells_equals_the_query(
    corpus: dict[str, Path], obs_filter: SelectorLike | None
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = census.get_anndata("homo_sapiens", obs_filter)
    assert census.count_cells("homo_sapiens", obs_filter) == result.n_obs


def test_count_cells_of_a_column_that_no_store_holds(corpus: dict[str, Path]) -> None:
    """The count is zero; a read of the stores raises, because they lack the column."""
    census = census2_sdk.open_census([corpus["catalog"]])
    assert census.count_cells("homo_sapiens", A.obs["cell_type"] == "T cell") == 0
    with pytest.raises(ValueError, match="obs has no column"):
        census.get_anndata("homo_sapiens", A.obs["cell_type"] == "T cell")


def test_cell_counts_add_up_to_n_obs(corpus: dict[str, Path]) -> None:
    rows = catalog.load(corpus["catalog"])
    assert catalog.COUNTS not in rows.columns
    counts = catalog.load_counts(corpus["catalog"])
    assert list(counts.columns) == [
        "dataset_version_id",
        *catalog.COUNTED,
        "is_primary_data",
        "n_cells",
    ]
    # No store holds cell_type, and the column keeps its declared string type.
    assert counts["cell_type"].isna().all()
    assert str(counts["cell_type"].dtype).startswith("string")
    totals = counts.groupby("dataset_version_id")["n_cells"].sum().to_dict()
    assert totals == dict(zip(rows["dataset_version_id"], rows["n_obs"], strict=True))


def test_count_cells_with_nulls_and_is_primary_data(tmp_path: Path) -> None:
    adata = make_store("ds-p", 6, REFERENCE_IDS[:3], ["lung"], ["normal"], 7)
    tissue = adata.obs["tissue"].cat.add_categories(["liver"])
    tissue.iloc[:2] = None
    adata.obs["tissue"] = tissue
    adata.obs["is_primary_data"] = np.array([True, False, True, False, True, True])
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-p")])
    assert census.count_cells("homo_sapiens") == 6
    lung, primary = A.obs["tissue"] == "lung", A.obs["is_primary_data"]
    assert census.count_cells("homo_sapiens", lung) == 4
    assert census.count_cells("homo_sapiens", primary) == 4
    assert census.count_cells("homo_sapiens", lung & primary) == 3
    assert census.count_cells("homo_sapiens", ~lung) == 0  # a null is not counted
    assert census.count_cells("mus_musculus") == 0
    # For an organism without a store, a count gives zero. `get_anndata` and
    # `get_obs` raise the error of `get_var`, with and without a filter.
    assert census.count_cells("mus_musculus", A.obs["tissue"] == "lung") == 0
    for call in (census.get_anndata, census.get_obs, census.get_var):
        with pytest.raises(ValueError, match="the sources hold no store of mus_mus"):
            call("mus_musculus")
    for filtered in (census.get_anndata, census.get_obs):
        with pytest.raises(ValueError, match="the sources hold no store of mus_mus"):
            filtered("mus_musculus", A.obs["tissue"] == "lung")


def test_count_cells_takes_tissue_general(tmp_path: Path) -> None:
    adata = make_store("ds-t", 6, REFERENCE_IDS[:3], ["lung", "retina"], ["normal"], 7)
    adata.obs["tissue_general"] = pd.Categorical(["lung"] * 4 + ["eye"] * 2)
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-t")])
    assert census.count_cells("homo_sapiens", A.obs["tissue_general"] == "eye") == 2
    result = census.get_anndata("homo_sapiens", A.obs["tissue_general"] == "eye")
    assert result is not None and result.n_obs == 2


def test_count_cells_reads_the_catalog_that_open_census_read(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """A catalog that changes after `open_census` does not change the counts."""
    want = census2_sdk.open_census([corpus["catalog"]]).count_cells("homo_sapiens")
    path = tmp_path / "catalog.parquet"
    shutil.copy(corpus["catalog"], path)
    census = census2_sdk.open_census([path])
    # The builder writes a catalog of one small store over the same path.
    one_store_catalog(
        tmp_path, make_store("ds-z", 2, REFERENCE_IDS, ["lung"], ["normal"], 15), "ds-z"
    )
    assert census2_sdk.open_census([path]).count_cells("homo_sapiens") == 2
    assert census.count_cells("homo_sapiens") == want


def test_count_cells_refuses_an_uncounted_column(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    with pytest.raises(ValueError, match="development_stage"):
        census.count_cells("homo_sapiens", A.obs["development_stage"] == "adult")


def test_count_cells_needs_the_counts_column(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    catalog.load(corpus["catalog"]).to_parquet(tmp_path / "bare.parquet", index=False)
    census = census2_sdk.open_census([tmp_path / "bare.parquet"])
    with pytest.raises(ValueError, match="no cell_counts column"):
        census.count_cells("homo_sapiens")


# --- the catalog builder and the summary record -------------------------------


def builder_prefix(tmp_path: Path) -> tuple[Path, Path]:
    adata = make_store("ds-s", 5, REFERENCE_IDS, ["lung"], ["normal"], 9)
    prefix = tmp_path / "out"
    prefix.mkdir()
    write_one(prefix, adata, "ds-s")
    return prefix, prefix / "v-ds-s.zarr"


def test_builder_reads_the_summary_record(tmp_path: Path) -> None:
    prefix, _ = builder_prefix(tmp_path)
    row = build_catalog.build(str(prefix)).iloc[0]
    assert row["dataset_id"] == "ds-s"
    assert row["dataset_version_id"] == "v-ds-s"
    assert row["gene_reference_version"] == "GENCODE v48"
    assert row["curation_schema_version"] == "7.1.0"
    assert not list(prefix.glob("*.json"))


def test_builder_refuses_a_store_without_a_summary_record(tmp_path: Path) -> None:
    prefix, store = builder_prefix(tmp_path)
    set_summary(store, None)
    with pytest.raises(ValueError, match="v-ds-s.zarr: no summary record"):
        build_catalog.build(str(prefix))


def test_builder_refuses_an_unknown_record_version(tmp_path: Path) -> None:
    prefix, store = builder_prefix(tmp_path)
    record = {
        "version": 2,
        "dataset_id": "ds-s",
        "dataset_version_id": "v-ds-s",
        "gene_reference_version": "GENCODE v48",
    }
    set_summary(store, record)
    with pytest.raises(ValueError, match="summary record version 2"):
        build_catalog.build(str(prefix))


def test_builder_refuses_a_record_for_another_store(tmp_path: Path) -> None:
    prefix, store = builder_prefix(tmp_path)
    record = {
        "version": 1,
        "dataset_id": "ds-s",
        "dataset_version_id": "v-other",
        "gene_reference_version": "GENCODE v48",
    }
    set_summary(store, record)
    with pytest.raises(ValueError, match="names dataset version 'v-other'"):
        build_catalog.build(str(prefix))


def test_builder_refuses_a_malformed_record(tmp_path: Path) -> None:
    prefix, store = builder_prefix(tmp_path)
    record = {
        "version": 1,
        "dataset_id": 7,
        "dataset_version_id": "v-ds-s",
        "gene_reference_version": "GENCODE v48",
    }
    set_summary(store, record)
    with pytest.raises(ValueError, match="v-ds-s.zarr: summary record dataset_id is 7"):
        build_catalog.build(str(prefix))


def test_builder_marks_a_visium_store_spatial(tmp_path: Path) -> None:
    """The spatial flag follows the writer's list of spatial assays."""
    adata = make_store("ds-v", 5, REFERENCE_IDS, ["lung"], ["normal"], 11)
    visium = "EFO:0022857"  # Visium Spatial Gene Expression V1
    assert visium in census2_dataset_writer.assays.SPATIAL
    adata.obs["assay_ontology_term_id"] = pd.Categorical([visium] * adata.n_obs)
    prefix = tmp_path / "out"
    prefix.mkdir()
    write_one(prefix, adata, "ds-v")
    assert bool(build_catalog.build(str(prefix)).iloc[0]["spatial"]) is True


# --- the dataset_id column ------------------------------------------------------


def test_store_without_a_dataset_id_column_is_refused(tmp_path: Path) -> None:
    adata = make_store("ds-n", 5, REFERENCE_IDS, ["lung"], ["normal"], 13)
    adata.obs = cast("pd.DataFrame", adata.obs).drop(columns="dataset_id")
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-n")])
    with pytest.raises(ValueError, match="v-ds-n.zarr: obs has no dataset_id column"):
        census.get_anndata("homo_sapiens")


def test_store_for_another_dataset_is_refused(tmp_path: Path) -> None:
    adata = make_store("ds-m", 5, REFERENCE_IDS, ["lung"], ["normal"], 14)
    adata.obs["dataset_id"] = pd.Categorical(["ds-other"] * adata.n_obs)
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-m")])
    with pytest.raises(ValueError, match="holds \\['ds-other'\\].*names ds-m"):
        census.get_anndata("homo_sapiens")


# --- the normalized layer -----------------------------------------------------


def census1_normalized(
    counts: sp.csr_matrix,
    full_gene: np.ndarray,
    length: np.ndarray,
    rounded: bool = True,
) -> sp.csr_matrix:
    """The oracle: the steps of Census 1 `experiment_builder.py`, without numba.

    `rounded=False` stops before the 15-bit rounding, which the SDK leaves out.
    """
    counts = counts.copy()
    counts.eliminate_zeros()
    coo = counts.tocoo()
    i, j, d = coo.row, coo.col, coo.data.astype(np.float32)
    norm = np.where(full_gene[i], d / length[j], d).astype(np.float32)
    row_sum = np.zeros(counts.shape[0], dtype=np.float64)
    for k in range(len(i)):
        row_sum[i[k]] += norm[k]
    for k in range(len(i)):
        norm[k] = norm[k] / row_sum[i[k]]
    if not rounded:
        return sp.csr_matrix((norm, (i, j)), shape=counts.shape)
    maskbits = 23 - 15  # _roundHalfToEven(keepbits=15)
    mask = np.array((((1 << 32) - 1) >> maskbits) << maskbits, dtype=np.uint32)
    b = norm.view(np.int32)
    b += ((b >> maskbits) & 1) + ((1 << (maskbits - 1)) - 1)
    b &= mask.view(np.int32)
    norm[norm == 0] = np.finfo(np.float32).smallest_subnormal
    return sp.csr_matrix((norm, (i, j)), shape=counts.shape)


def test_normalized_is_census1_without_its_rounding() -> None:
    rng = np.random.default_rng(0)
    counts = sp.random(
        40, 60, density=0.3, format="csr", random_state=1, dtype="float32"
    )
    counts.data = np.floor(counts.data * 200) + 1
    counts.data[5] = 0  # a stored zero drops out, as in Census 1
    counts.data[counts.indptr[2] : counts.indptr[3]] = 0  # a row of stored zeros
    full_gene = rng.random(40) < 0.4
    length = rng.integers(200, 20_000, 60)
    got = census2_sdk.normalize.normalized(counts, full_gene, length)
    exact = census1_normalized(counts, full_gene, length, rounded=False)
    census1 = census1_normalized(counts, full_gene, length)
    for want in (exact, census1):
        assert np.array_equal(got.indptr, want.indptr)
        assert np.array_equal(got.indices, want.indices)
    assert got.data.dtype == np.float32
    assert np.array_equal(got.data.view(np.uint32), exact.data.view(np.uint32))
    assert not np.array_equal(got.data, census1.data)  # the SDK does not round
    assert np.allclose(got.data, census1.data, rtol=2**-15, atol=0)
    assert got.nnz == counts.count_nonzero() and not np.isnan(got.data).any()


def test_get_anndata_adds_the_normalized_layer(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = census.get_anndata(
        "homo_sapiens", A.obs["tissue"] == "lung", layers=["normalized"]
    )
    assert result is not None
    none = np.zeros(result.n_obs, dtype=bool)
    want = census2_sdk.normalize.normalized(X(result), none, None)
    assert np.array_equal(
        sp.csr_matrix(result.layers["normalized"]).toarray(), want.toarray()
    )
    assert np.allclose(np.asarray(want.sum(axis=1)).ravel(), 1, rtol=1e-3)
    assert "normalized" not in query(census, A.obs["tissue"] == "lung").layers


def test_full_gene_assay_uses_feature_length(tmp_path: Path) -> None:
    adata = make_store("ds-s", 6, REFERENCE_IDS, ["lung"], ["normal"], 15)
    adata.obs["assay_ontology_term_id"] = pd.Categorical(["EFO:0008931"] * adata.n_obs)
    adata.var["feature_length"] = np.arange(1, len(REFERENCE_IDS) + 1) * 100
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-s")])
    result = census.get_anndata("homo_sapiens", layers=["normalized"])
    assert result is not None
    length = np.asarray(adata.var["feature_length"])
    full_gene = np.ones(result.n_obs, dtype=bool)
    want = census1_normalized(X(result), full_gene, length, rounded=False)
    got = sp.csr_matrix(result.layers["normalized"])
    assert np.array_equal(got.toarray(), want.toarray())


@pytest.mark.parametrize("max_workers", [1, 3])
def test_var_ids_select_genes_in_reference_order(
    corpus: dict[str, Path], max_workers: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The result equals the result with every gene, restricted to the named genes."""
    census = census2_sdk.open_census([corpus["catalog"]])
    obs_filter = A.obs["tissue"].is_in(["lung", "kidney"])  # selects all three stores
    whole = census.get_anndata("homo_sapiens", obs_filter, layers=["normalized"])
    # The SDK removes the other genes of a store before it concatenates the stores.
    concat = anndata.concat
    widths: list[int] = []

    def recorded(parts: list[anndata.AnnData], **kwargs: Any) -> anndata.AnnData:
        widths.extend(part.n_vars for part in parts)
        return concat(parts, **kwargs)

    monkeypatch.setattr(anndata, "concat", recorded)
    # The argument is in another order than the reference and names one gene twice.
    var_ids = [REFERENCE_IDS[i] for i in (7, 2, 15, 7)]
    result = census.get_anndata(
        "homo_sapiens",
        obs_filter,
        var_ids=var_ids,
        layers=["normalized"],
        max_workers=max_workers,
    )
    names = [REFERENCE_IDS[i] for i in (2, 7, 15)]
    assert widths == [3, 3, 3]
    assert list(result.var_names) == names
    want = whole[:, names]
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.var), cast("pd.DataFrame", whole.var).loc[names]
    )
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.obs), cast("pd.DataFrame", whole.obs)
    )
    assert X(result).dtype == X(whole).dtype and X(result).nnz
    assert np.array_equal(X(result).toarray(), X(want).toarray())
    layer = sp.csr_matrix(result.layers["normalized"])
    assert np.array_equal(
        layer.toarray(), sp.csr_matrix(want.layers["normalized"]).toarray()
    )
    assert result.uns["census2"] == whole.uns["census2"]
    no_gene = census.get_anndata("homo_sapiens", obs_filter, var_ids=[])
    assert no_gene.shape == (whole.n_obs, 0)


def test_var_ids_must_name_genes_of_the_reference(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    var_ids = ["ENSG_Z", REFERENCE_IDS[0], "ENSG_A"]
    for obs_filter in (
        A.obs["tissue"] == "lung",
        A.obs["tissue"] == "brain",
    ):  # cells, and none
        with pytest.raises(ValueError, match=r"no feature_id \['ENSG_A', 'ENSG_Z'\]"):
            census.get_anndata("homo_sapiens", obs_filter, var_ids=var_ids)
    with pytest.raises(TypeError, match="var_ids"):
        census.get_anndata("homo_sapiens", var_ids=REFERENCE_IDS[0])


@pytest.mark.parametrize("opened", [False, True])
def test_empty_result_holds_the_genes_of_var_ids(
    corpus: dict[str, Path], tmp_path: Path, opened: bool
) -> None:
    """An empty result has the named genes only, with or without an opened store."""
    census = census2_sdk.open_census([corpus["catalog"]])
    if opened:
        census = without_tissue(corpus, tmp_path)
    obs_filter = A.obs["tissue"] == "brain"
    var_ids = [REFERENCE_IDS[9], REFERENCE_IDS[4]]
    result = census.get_anndata(
        "homo_sapiens", obs_filter, var_ids=var_ids, layers=["normalized"]
    )
    assert result.shape == (0, 2) and result.layers["normalized"].shape == (0, 2)
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.var),
        census.get_var("homo_sapiens").loc[[REFERENCE_IDS[4], REFERENCE_IDS[9]]],
    )
    whole = census.get_anndata("homo_sapiens", obs_filter)
    assert kinds(result.obs) == kinds(whole.obs)
    assert X(result).dtype == X(whole).dtype


def test_unknown_x_layer_is_refused(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    with pytest.raises(ValueError, match="no layer \\['scaled'\\]"):
        census.get_anndata("homo_sapiens", layers=["scaled"])


# --- get_obs ------------------------------------------------------------------


@pytest.mark.parametrize(
    "obs_filter",
    [
        None,
        A.obs["tissue"] == "lung",
        A.obs["disease"].has_any(["flu"]),
        A.obs["dataset_id"] == "ds-b",
    ],
)
def test_get_obs_equals_the_obs_of_get_anndata(
    corpus: dict[str, Path], obs_filter: SelectorLike | None
) -> None:
    """No filter selects three stores, and `lung` selects two."""
    census = census2_sdk.open_census([corpus["catalog"]])
    want = cast("pd.DataFrame", query(census, obs_filter).obs)
    for max_workers in (1, len(STORES)):
        obs = census.get_obs("homo_sapiens", obs_filter, max_workers=max_workers)
        assert obs is not None
        pd.testing.assert_frame_equal(obs, want)


def test_get_obs_reads_no_x_and_no_var(corpus: dict[str, Path], tmp_path: Path) -> None:
    """`get_obs` answers from copies of the stores that hold no `X` and no `var`."""
    census = census2_sdk.open_census([corpus["catalog"]])
    want = census.get_obs("homo_sapiens", A.obs["tissue"] == "lung")
    assert want is not None
    shutil.copytree(corpus["prefix"], tmp_path / "out")
    for store in (tmp_path / "out").iterdir():
        shutil.rmtree(store / "X")
        shutil.rmtree(store / "var")
    names = [Path(uri).name for uri in census.catalog["store_uri"]]
    census.catalog["store_uri"] = [str(tmp_path / "out" / name) for name in names]
    obs = census.get_obs("homo_sapiens", A.obs["tissue"] == "lung")
    assert obs is not None
    pd.testing.assert_frame_equal(obs, want)


def test_get_obs_reads_the_named_columns_only(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The result holds the named columns in the given order, and the same cells."""
    census = census2_sdk.open_census([corpus["catalog"]])
    full = census.get_obs("homo_sapiens", A.obs["tissue"] == "lung")
    keys = log_reads(monkeypatch)
    columns = ["disease", "dataset_id", "disease"]  # a repeated name counts once
    obs = census.get_obs(
        "homo_sapiens", A.obs["tissue"] == "lung", column_names=columns
    )
    pd.testing.assert_frame_equal(obs, full[["disease", "dataset_id"]])
    # The SDK reads the filter column `tissue` and leaves it out of the result.
    # It reads no column that the call does not need.
    assert "is_primary_data" in full.columns
    read = read_arrays(keys)
    assert "obs/tissue/codes" in read
    assert not [k for k in read if k.startswith("obs/is_primary_data")]
    with pytest.raises(ValueError, match=r"v-ds-a.zarr: obs has no column \['donor"):
        census.get_obs("homo_sapiens", column_names=["tissue", "donor_id"])


def test_get_obs_returns_no_cell_and_applies_the_checks(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """An empty frame equals the `obs` of the empty `get_anndata` result."""
    census = census2_sdk.open_census([corpus["catalog"]])
    for opened in (census, without_tissue(corpus, tmp_path)):
        obs = opened.get_obs("homo_sapiens", A.obs["tissue"] == "brain")
        assert len(obs) == 0 and obs.index.name is None
        result = opened.get_anndata("homo_sapiens", A.obs["tissue"] == "brain")
        pd.testing.assert_frame_equal(obs, cast("pd.DataFrame", result.obs))
    # The catalog excludes every store, so the names come from the store format.
    brain = A.obs["tissue"] == "brain"
    columns = ["sex", "dataset_id", "sex"]  # A repeated name counts once.
    obs = census.get_obs("homo_sapiens", brain, column_names=columns)
    assert list(obs.columns) == ["sex", "dataset_id"] and len(obs) == 0
    with pytest.raises(ValueError, match=r"obs has no column \['leiden'\]"):
        census.get_obs("homo_sapiens", brain, column_names=["sex", "leiden"])
    frame = catalog.load(corpus["catalog"])
    frame.loc[frame["dataset_id"] == "ds-a", "spatial"] = True
    frame.to_parquet(tmp_path / "catalog.parquet", index=False)
    mixed = census2_sdk.open_census([tmp_path / "catalog.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match="spatial"):
        mixed.get_obs("homo_sapiens", A.obs["tissue"] == "lung")


# --- get_var ------------------------------------------------------------------


def test_get_var_is_the_var_of_a_result(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    var = census.get_var("homo_sapiens")
    pd.testing.assert_frame_equal(var, cast("pd.DataFrame", query(census, None).var))
    assert list(var.index) == REFERENCE_IDS
    assert list(var.columns) == list(reference_var(REFERENCE_IDS).columns)


def test_get_var_checks_the_reference_of_every_row(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """`get_var` joins no cells, so a spatial store next to the others is no conflict."""
    census = census2_sdk.open_census([corpus["catalog"]])
    with pytest.raises(ValueError, match="hold no store of mus_musculus"):
        census.get_var("mus_musculus")
    frame = catalog.load(corpus["catalog"])
    frame.loc[frame["dataset_id"] == "ds-a", "spatial"] = True
    frame.to_parquet(tmp_path / "spatial.parquet", index=False)
    mixed = census2_sdk.open_census([tmp_path / "spatial.parquet"])
    assert list(mixed.get_var("homo_sapiens").index) == REFERENCE_IDS
    frame.loc[frame["dataset_id"] == "ds-c", "gene_reference_version"] = "GENCODE v47"
    frame.to_parquet(tmp_path / "v47.parquet", index=False)
    other = census2_sdk.open_census([tmp_path / "v47.parquet"])
    with pytest.raises(census2_sdk.SourceConflict, match="v47.*pinned.*v48"):
        other.get_var("homo_sapiens")


def test_the_var_filter_selects_the_genes(corpus: dict[str, Path]) -> None:
    """The genes equal a filter of the whole var, and `var_ids` takes their index."""
    census = census2_sdk.open_census([corpus["catalog"]])
    full = census.get_var("homo_sapiens")
    genes = A.var["feature_id"].is_in(REFERENCE_IDS[3:8]) | (
        A.var["feature_name"] == "GENE15"
    )
    want = full["feature_id"].isin(REFERENCE_IDS[3:8]) | (
        full["feature_name"] == "GENE15"
    )
    var = census.get_var("homo_sapiens", genes)
    pd.testing.assert_frame_equal(var, full[want])
    lung = A.obs["tissue"] == "lung"
    result = census.get_anndata("homo_sapiens", lung, var_ids=var.index)
    pd.testing.assert_frame_equal(cast("pd.DataFrame", result.var), var)
    every = query(census, lung)
    columns = np.flatnonzero(want.to_numpy())
    assert np.array_equal(X(result).toarray(), X(every).toarray()[:, columns])


def test_the_var_filter_takes_the_kind_of_a_column_from_its_dtype(
    corpus: dict[str, Path],
) -> None:
    """`A.var.index` is the `feature_id`. A numeric column takes the number predicates."""
    census = census2_sdk.open_census([corpus["catalog"]])
    var = census.get_var("homo_sapiens", A.var.index.str.ends_with("7"))
    assert list(var.index) == [g for g in REFERENCE_IDS if g.endswith("7")]
    assert len(census.get_var("homo_sapiens", A.var["feature_length"] >= 1000)) == 20
    with pytest.raises(TypeError, match="number column"):
        census.get_var("homo_sapiens", A.var["feature_length"].str.contains("1"))
    with pytest.raises(ValueError, match="var has no column 'symbol'"):
        census.get_var("homo_sapiens", A.var["symbol"] == "GENE3")
    with pytest.raises(TypeError, match="column of obs, not of var"):
        census.get_var("homo_sapiens", A.obs["tissue"] == "lung")


def test_get_anndata_reads_only_the_named_columns(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The result holds the named columns, and the reads take no other column.

    The SDK also reads the selector columns, `dataset_id`, and the cell key. For the
    normalized layer, it reads `assay_ontology_term_id`, and the result leaves it
    out when the call does not name it.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    # The cell key has no value set, so no store is whole and each reads the selector.
    selector = A.obs["observation_joinid"] != "ds-b-4"
    every = census.get_anndata("homo_sapiens", selector, layers=["normalized"])
    keys = log_reads(monkeypatch)
    result = census.get_anndata(
        "homo_sapiens", selector, column_names=["disease"], layers=["normalized"]
    )
    assert list(result.obs.columns) == ["disease"]
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", result.obs), cast("pd.DataFrame", every.obs)[["disease"]]
    )
    assert np.array_equal(
        cast("Any", result.layers["normalized"]).toarray(),
        cast("Any", every.layers["normalized"]).toarray(),
    )
    read = {k.split("/")[1] for k in read_arrays(keys) if k.startswith("obs/")}
    needed = {"disease", "observation_joinid", "dataset_id", "assay_ontology_term_id"}
    assert read == needed
    none = census.get_anndata(
        "homo_sapiens", A.obs["tissue"] == "brain", column_names=["sex"]
    )
    assert none.n_obs == 0 and list(none.obs.columns) == ["sex"]


def test_a_mapping_is_not_a_selector(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    mapping = cast("Any", {"tissue": "lung"})
    for call in (census.get_anndata, census.get_obs, census.count_cells):
        with pytest.raises(TypeError, match="a selector is a predicate on refs"):
            call("homo_sapiens", mapping)
    with pytest.raises(TypeError, match="a selector is a predicate on refs"):
        census.get_var("homo_sapiens", mapping)


# --- get_presence_matrix ------------------------------------------------------


def test_presence_matrix_holds_the_measured_genes_of_each_store(
    corpus: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The call answers from copies of the stores that hold no `obs` and no `X`.

    `get_var` opens the first store for the genes. The call then opens each store.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    shutil.copytree(corpus["prefix"], tmp_path / "out")
    for store in (tmp_path / "out").iterdir():
        shutil.rmtree(store / "obs")
        shutil.rmtree(store / "X")
    names = [Path(uri).name for uri in census.catalog["store_uri"]]
    census.catalog["store_uri"] = [str(tmp_path / "out" / name) for name in names]
    opened: list[str] = []

    def spy(uri: str, bucket_clients: Any = None) -> zarr.Group:
        opened.append(Path(uri).name)
        return catalog.open_store(uri, bucket_clients)

    monkeypatch.setattr(census2_sdk, "open_store", spy)
    for max_workers in (1, len(STORES)):
        opened.clear()
        presence = census.get_presence_matrix("homo_sapiens", max_workers=max_workers)
        assert sorted(opened) == sorted([names[0], *names])
        assert list(presence.index) == list(STORES)
        assert list(presence.columns) == REFERENCE_IDS
        assert set(presence.dtypes) == {np.dtype(bool)}
        for dataset_id, (_, measured, _, _) in STORES.items():
            assert (
                list(presence.columns[presence.loc[dataset_id].to_numpy()]) == measured
            )
    with pytest.raises(ValueError, match="hold no store of mus_musculus"):
        census.get_presence_matrix("mus_musculus")


@pytest.mark.parametrize(
    ("change", "error", "match"),
    [
        ("absent", ValueError, "var has no measured column"),
        ("integer", TypeError, "var measured must be a boolean array"),
        ("short", ValueError, r"var measured holds 10 values.*has 20 genes"),
    ],
)
def test_presence_matrix_refuses_a_store_without_its_measured_genes(
    tmp_path: Path, change: str, error: type[Exception], match: str
) -> None:
    """The error names the store. The first store supplies the genes."""
    prefix = tmp_path / "out"
    prefix.mkdir()
    var_ids = REFERENCE_IDS[:10] if change == "short" else REFERENCE_IDS
    for seed, dataset_id in enumerate(["ds-a", "ds-x"]):
        ids = REFERENCE_IDS if dataset_id == "ds-a" else var_ids
        adata = make_store(dataset_id, 5, ids, ["lung"], ["normal"], seed, var_ids=ids)
        if dataset_id == "ds-x" and change == "absent":
            adata.var = cast("pd.DataFrame", adata.var).drop(columns="measured")
        if dataset_id == "ds-x" and change == "integer":
            adata.var["measured"] = adata.var["measured"].astype(np.int8)
        write_one(prefix, adata, dataset_id)
    build_catalog.build(str(prefix), tmp_path / "catalog.parquet")
    census = census2_sdk.open_census([tmp_path / "catalog.parquet"])
    with pytest.raises(error, match=f"v-ds-x.zarr: {match}"):
        census.get_presence_matrix("homo_sapiens")


# --- the index of a result ----------------------------------------------------


def test_result_of_two_stores_writes_to_h5ad(
    corpus: dict[str, Path], tmp_path: Path
) -> None:
    """The index of a result has no name, so anndata writes the `obs`."""
    census = census2_sdk.open_census([corpus["catalog"]])
    result = query(census, A.obs["tissue"] == "lung")
    assert result.uns["census2"]["stores_opened"] == 2
    assert result.obs.index.name is None
    result.write_h5ad(tmp_path / "lung.h5ad")
    back = anndata.read_h5ad(tmp_path / "lung.h5ad")
    assert list(back.obs_names) == list(result.obs_names)
    assert list(back.var_names) == list(result.var_names)
    assert np.array_equal(X(back).toarray(), X(result).toarray())
    for column in result.obs.columns:
        assert list(back.obs[column].astype(str)) == list(
            result.obs[column].astype(str)
        )
    result.write_zarr(tmp_path / "lung.zarr")
    assert list(anndata.read_zarr(tmp_path / "lung.zarr").obs_names) == list(
        result.obs_names
    )
    obs = census.get_obs("homo_sapiens", A.obs["tissue"] == "lung")
    assert obs.index.name is None


def test_the_writer_requires_the_sdk_and_not_the_reverse() -> None:
    """The store format is part of the SDK, so the writer brings the SDK."""
    sdk = importlib.metadata.requires("census2-sdk") or []
    writer = importlib.metadata.requires("census2-dataset-writer") or []
    assert not any(r.startswith("census2-dataset-writer") for r in sdk)
    assert any(r.startswith("census2-sdk") for r in writer)
