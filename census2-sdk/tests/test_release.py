"""Tests for a release: the manifest as a source, and the release builder.

No network, no AWS. The fixture writes three small stores and their live catalog, as
`test_sdk` does, and the per-gene nnz file next to each store, as the ingest task does.
The manifest tests make a release directory by hand: one store per organism that carries
the catalog, and a manifest. They use the release builder's functions for the catalog
parts and leave its `build` to the builder tests. The tests of the release builder run
`tools/build_release.py` on the fixture.
"""

import hashlib
import json
import shutil
from collections.abc import Sequence
from pathlib import Path
from typing import Any, cast

import anndata
import build_catalog
import build_release
import census2_dataset_writer
import numpy as np
import pandas as pd
import pytest
import zarr
from anndata.io import write_elem
from test_sdk import (
    REFERENCE_IDS,
    STORES,
    X,
    kinds,
    make_store,
    one_store_catalog,
    query,
    same,
    set_summary,
    write_one,
)

import census2_sdk
from census2_sdk import catalog, release

NAME = "2026-09-01"


def nnz_file(prefix: Path, dataset_id: str) -> Path:
    """The location of the per-gene nnz file of one fixture store."""
    return prefix / census2_dataset_writer.gene_nnz_name(f"v-{dataset_id}")


def write_store(prefix: Path, adata: anndata.AnnData, dataset_id: str) -> None:
    """One store, and its per-gene nnz file next to it."""
    write_one(prefix, adata, dataset_id)
    nnz = census2_dataset_writer.gene_nnz(prefix / f"v-{dataset_id}.zarr")
    np.save(nnz_file(prefix, dataset_id), nnz)


@pytest.fixture
def live(tmp_path: Path) -> dict[str, Path]:
    """Three stores under a prefix, and the live catalog of that prefix."""
    prefix = tmp_path / "out"
    prefix.mkdir()
    for seed, (dataset_id, spec) in enumerate(STORES.items()):
        write_store(prefix, make_store(dataset_id, *spec, seed=seed), dataset_id)
    build_catalog.build(str(prefix), tmp_path / "current.parquet")
    return {"prefix": prefix, "catalog": tmp_path / "current.parquet"}


def write_stores(
    directory: Path,
    frame: pd.DataFrame,
    counts: pd.DataFrame | None,
    drop: Sequence[str] = (),
) -> dict[str, str]:
    """Write one store per organism of `frame`, with the functions of the release builder.

    `drop` names the columns that the `obs` of each store leaves out. Return the
    SHA-256 of each file, in the form that the manifest lists them.
    """
    files: dict[str, str] = {}
    clients = catalog.clients(frame["store_uri"].astype(str))
    for organism, rows in frame.groupby("organism", sort=True):
        uris = [str(uri) for uri in rows["store_uri"]]
        parts = build_release.organism_stores(str(organism), uris, clients)
        store = build_release.organism_store(str(organism), rows, counts, *parts)
        store.obs = cast("pd.DataFrame", store.obs).drop(columns=list(drop))
        name = release.store_name(str(organism))
        files |= build_release._write_store(directory, name, store)
    return files


def good_manifest(frame: pd.DataFrame, files: dict[str, str]) -> dict[str, Any]:
    """The manifest of a release that has the datasets of `frame` and the files `files`."""
    return {
        "version": release.MANIFEST_VERSION,
        "release": NAME,
        "gene_reference_version": {"homo_sapiens": "GENCODE v48"},
        "stores": [{"dataset_version_id": v} for v in frame["dataset_version_id"]],
        "files": files,
    }


def make_release(live: dict[str, Path], **changes: Any) -> Path:
    """A release directory of the live catalog. Return the location of its manifest.

    `changes` replaces fields of the manifest, so that a test can write a malformed one.
    """
    directory = live["catalog"].parent / "releases" / NAME
    frame = catalog.load(live["catalog"])
    files = write_stores(directory, frame, catalog.load_counts(live["catalog"]))
    manifest = directory / release.MANIFEST_NAME
    manifest.write_text(json.dumps(good_manifest(frame, files) | changes))
    return manifest


def row_file(manifest: Path) -> str:
    """One file of the release that holds an `obs` array, as a path in the release."""
    files = json.loads(manifest.read_text())["files"]
    return next(str(n) for n in files if "/obs/" in n and not n.endswith("zarr.json"))


def test_a_manifest_gives_the_results_of_the_live_catalog(
    live: dict[str, Path],
) -> None:
    manifest = make_release(live)
    pinned = census2_sdk.open_census([manifest])
    current = census2_sdk.open_census([live["catalog"]])

    result = query(pinned, {"tissue": "lung"})
    same(result, query(current, {"tissue": "lung"}))
    for obs_filter in (None, {"tissue": "lung"}, {"disease": "flu"}):
        want = current.count_cells("homo_sapiens", obs_filter)
        assert pinned.count_cells("homo_sapiens", obs_filter) == want
    assert pinned.count_cells("homo_sapiens") == 75

    digest = hashlib.sha256(manifest.read_bytes()).hexdigest()
    assert result.uns["census2"]["releases"] == {NAME: digest}
    assert result.uns["census2"]["sources"] == [str(manifest)]
    assert result.uns["census2"]["stores_in_catalog"] == 3
    # A catalog is not a release.
    assert query(current, {"tissue": "lung"}).uns["census2"]["releases"] == {}


def test_a_manifest_and_a_catalog_compose(
    live: dict[str, Path], tmp_path: Path
) -> None:
    manifest = make_release(live)
    lab = tmp_path / "lab"
    lab.mkdir()
    adata = make_store("ds-lab", 8, REFERENCE_IDS[:6], ["lung"], ["normal"], 21)
    census = census2_sdk.open_census(
        [manifest, one_store_catalog(lab, adata, "ds-lab")]
    )

    assert census.count_cells("homo_sapiens") == 75 + 8
    result = query(census, {})
    assert result.n_obs == 75 + 8
    assert set(result.obs["dataset_id"]) == {*STORES, "ds-lab"}
    assert result.uns["census2"]["stores_opened"] == 4
    assert list(result.uns["census2"]["releases"]) == [NAME]


def test_a_dataset_in_a_release_and_in_a_catalog_is_refused(
    live: dict[str, Path],
) -> None:
    manifest = make_release(live)
    with pytest.raises(census2_sdk.SourceConflict, match="more than one source"):
        census2_sdk.open_census([manifest, live["catalog"]])


def test_a_release_in_two_sources_is_refused(live: dict[str, Path]) -> None:
    manifest = make_release(live)
    with pytest.raises(census2_sdk.SourceConflict, match=f"release '{NAME}'"):
        census2_sdk.open_census([manifest, manifest])


def test_validate_manifest_returns_a_good_manifest(live: dict[str, Path]) -> None:
    manifest = good_manifest(catalog.load(live["catalog"]), {})
    assert release.validate_manifest(manifest) == manifest


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"version": 1}, "version 1"),
        ({"version": "2"}, "version '2'"),
        ({"version": True}, "version True"),
        ({"release": ""}, "release"),
        ({"gene_reference_version": {"homo_sapiens": 48}}, "gene_reference_version"),
        ({"stores": {"dataset_version_id": "v-ds-a"}}, "stores"),
        ({"stores": [{"dataset_version_id": "v-ds-a", "n": 1}]}, "stores"),
        ({"stores": ["v-ds-a"]}, "stores"),
        ({"files": {"census/homo_sapiens.zarr/zarr.json": "abc"}}, "SHA-256"),
        ({"files": {}}, r"pins the stores \[\]"),
        ({"files": {"census/h.zarr/obs/../../../x": "0" * 64}}, "path in the release"),
        ({"files": {"/etc/hosts": "0" * 64}}, "path in the release"),
        ({"writer_version": 1}, r"unknown \['writer_version'\]"),
    ],
)
def test_a_malformed_manifest_is_refused(
    live: dict[str, Path], changes: dict[str, Any], message: str
) -> None:
    manifest = make_release(live, **changes)
    with pytest.raises(release.ReleaseError, match=message) as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)


@pytest.mark.parametrize("content", [b"not a catalog", b"[1, 2]", b'{"version": 1}'])
def test_a_source_that_is_no_catalog_and_no_manifest_is_refused(
    tmp_path: Path, content: bytes
) -> None:
    source = tmp_path / "source"
    source.write_bytes(content)
    with pytest.raises(release.ReleaseError, match=str(source)):
        census2_sdk.open_census([source])


def test_a_release_without_a_file_of_a_store_is_refused(live: dict[str, Path]) -> None:
    manifest = make_release(live)
    name = row_file(manifest)
    (manifest.parent / name).unlink()
    with pytest.raises(release.ReleaseError, match="lacks a file") as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)
    assert Path(name).parts[-3] in str(error.value)


def test_a_changed_file_of_a_store_is_refused(live: dict[str, Path]) -> None:
    manifest = make_release(live)
    name = row_file(manifest)
    (manifest.parent / name).write_bytes(b"other content")
    with pytest.raises(release.ReleaseError, match=f"{name} has the SHA-256") as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)


@pytest.mark.parametrize(
    "fault",
    [
        "no json",
        "no group",
        "no consolidated metadata",
        "no column",
        "no labels",
        "obs is an array",
    ],
)
def test_a_pinned_store_that_holds_no_catalog_rows_is_refused(
    live: dict[str, Path], fault: str
) -> None:
    """The manifest lists the right digest for every file, and the content itself is wrong."""
    directory = live["catalog"].parent / "releases" / NAME
    frame = catalog.load(live["catalog"])
    drop = ["dataset_version_id"] if fault == "no column" else []
    files = write_stores(directory, frame, None, drop)
    store = directory / release.store_name("homo_sapiens")
    root = json.loads((store / "zarr.json").read_text())
    content = {
        "no json": b"no json",
        "no group": b"{}",
        "no consolidated metadata": json.dumps(
            {k: v for k, v in root.items() if k != "consolidated_metadata"}
        ).encode(),
    }.get(fault)
    if content is not None:
        (store / "zarr.json").write_bytes(content)
        name = release.store_name("homo_sapiens") + "/zarr.json"
        files[name] = hashlib.sha256(content).hexdigest()
    if fault == "no labels":
        # A manifest lists files only for arrays that exist, so this case removes the label files.
        files = {n: d for n, d in files.items() if release.VALUE_SET_LABELS not in n}
    if fault == "obs is an array":
        group = zarr.open_group(store, mode="r+", use_consolidated=False)
        del group["obs"]
        write_elem(group, "obs", np.arange(len(frame)))
        zarr.consolidate_metadata(store)
        files = {
            p.relative_to(directory).as_posix(): hashlib.sha256(
                p.read_bytes()
            ).hexdigest()
            for p in store.rglob("*")
            if p.is_file()
        }
    manifest = directory / release.MANIFEST_NAME
    manifest.write_text(json.dumps(good_manifest(frame, files)))
    with pytest.raises(
        release.ReleaseError, match="does not hold the catalog"
    ) as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)


@pytest.mark.parametrize(
    ("versions", "message"),
    [
        # No entry for the organism, one more organism, and another version.
        ({}, "pins the stores"),
        (
            {"homo_sapiens": "GENCODE v48", "mus_musculus": "GENCODE M37"},
            "pins the stores",
        ),
        ({"homo_sapiens": "GENCODE v47"}, "record the gene reference versions"),
    ],
)
def test_a_manifest_with_other_reference_versions_is_refused(
    live: dict[str, Path], versions: dict[str, str], message: str
) -> None:
    """The release has the `homo_sapiens` store, and its datasets carry `GENCODE v48`."""
    manifest = make_release(live, gene_reference_version=versions)
    with pytest.raises(release.ReleaseError, match=message) as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)
    assert "homo_sapiens" in str(error.value)


def test_a_store_with_the_rows_of_another_organism_is_refused(
    live: dict[str, Path],
) -> None:
    directory = live["catalog"].parent / "releases" / NAME
    frame = catalog.load(live["catalog"])
    files = write_stores(directory, frame, None)
    mouse = directory / release.store_name("mus_musculus")
    (directory / release.store_name("homo_sapiens")).rename(mouse)
    files = {n.replace("homo_sapiens", "mus_musculus"): d for n, d in files.items()}
    fields = good_manifest(frame, files)
    fields["gene_reference_version"] = {"mus_musculus": "GENCODE v48"}
    manifest = directory / release.MANIFEST_NAME
    manifest.write_text(json.dumps(fields))
    with pytest.raises(release.ReleaseError, match="another organism") as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)


def test_a_row_without_a_reference_version_is_refused_on_both_sides(
    live: dict[str, Path],
) -> None:
    """A release holds one version for each organism, so no row can record none."""
    frame = pd.read_parquet(live["catalog"])
    frame.loc[0, "gene_reference_version"] = None
    frame.to_parquet(live["catalog"])
    manifest = make_release(live)
    with pytest.raises(release.ReleaseError, match="gene reference versions") as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)
    with pytest.raises(ValueError, match="one gene reference version"):
        build_release.build(live["catalog"], live["catalog"].parent / "built", NAME)
    assert not (live["catalog"].parent / "built").exists()


def test_a_version_that_is_no_string_is_compared_as_a_string(
    live: dict[str, Path],
) -> None:
    """The release builder writes each version as a string, and the SDK reads it so."""
    frame = pd.read_parquet(live["catalog"])
    frame["gene_reference_version"] = 48
    frame.to_parquet(live["catalog"])
    releases = live["catalog"].parent / "built"
    manifest = build_release.build(live["catalog"], releases, NAME)
    assert manifest["gene_reference_version"] == {"homo_sapiens": "48"}
    census = census2_sdk.open_census([releases / NAME / release.MANIFEST_NAME])
    assert census.count_cells("homo_sapiens") == 75


def test_a_release_with_other_stores_is_refused(live: dict[str, Path]) -> None:
    manifest = make_release(live, stores=[{"dataset_version_id": "v-ds-a"}])
    with pytest.raises(release.ReleaseError, match="not the stores") as error:
        census2_sdk.open_census([manifest])
    assert str(manifest) in str(error.value)


def test_an_absent_source_is_not_found(tmp_path: Path) -> None:
    """An absent manifest fails as an absent catalog does."""
    for name in (release.MANIFEST_NAME, "catalog.parquet"):
        with pytest.raises(FileNotFoundError):
            census2_sdk.open_census([tmp_path / name])


def test_a_missing_store_fails_the_query(live: dict[str, Path]) -> None:
    manifest = make_release(live)
    store = live["prefix"] / "v-ds-b.zarr"
    shutil.rmtree(store)
    # `open_census` opens no store.
    census = census2_sdk.open_census([manifest])
    assert census.count_cells("homo_sapiens") == 75
    for call in (census.get_anndata, census.get_obs):
        with pytest.raises(FileNotFoundError) as error:
            call("homo_sapiens")
        for part in (str(store), "ds-b", str(manifest)):
            assert part in str(error.value)
    # A query that excludes the dataset does not open its store.
    assert query(census, {"dataset_id": "ds-a"}).n_obs == 30
    # The presence matrix comes from the release, which opens no dataset store.
    assert list(census.get_presence_matrix("homo_sapiens").index) == list(STORES)


# --- the reads of var, of the presence matrix, and of the cell obs schema ---------


def test_a_release_gives_the_gene_totals_in_var(live: dict[str, Path]) -> None:
    pinned = census2_sdk.open_census([built(live) / release.MANIFEST_NAME])
    current = census2_sdk.open_census([live["catalog"]])

    var = pinned.get_var("homo_sapiens")
    totals = list(release.GENE_TOTALS)
    pd.testing.assert_frame_equal(
        var.drop(columns=totals), current.get_var("homo_sapiens")
    )
    store = organism_store(built_directory(live), "homo_sapiens")
    assert list(var.columns[-2:]) == totals
    for name in totals:
        assert var[name].dtype == np.int64
        assert list(var[name]) == list(store.var[name])
    assert var["nnz"].sum() > 0
    # The `var` of a result is the `var` of `get_var`, with and without a cell.
    for obs_filter in ({"tissue": "lung"}, {"tissue": "no such tissue"}):
        result = pinned.get_anndata("homo_sapiens", obs_filter)
        pd.testing.assert_frame_equal(cast("pd.DataFrame", result.var), var)
    # A result with selected genes holds the totals of these genes.
    picked = REFERENCE_IDS[3:8:2]
    result = pinned.get_anndata("homo_sapiens", {"tissue": "lung"}, var_ids=picked)
    pd.testing.assert_frame_equal(cast("pd.DataFrame", result.var), var.loc[picked])


def test_the_presence_matrix_of_a_release_opens_no_dataset_store(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    manifest = built(live) / release.MANIFEST_NAME
    want = census2_sdk.open_census([live["catalog"]]).get_presence_matrix(
        "homo_sapiens"
    )
    census = census2_sdk.open_census([manifest])
    read: list[str] = []
    read_files = catalog.read_files

    def counted(directory: str, names: Any) -> dict[str, bytes]:
        read.extend(names)
        return read_files(directory, names)

    def refuse(*args: object, **kwargs: object) -> None:
        raise AssertionError("the presence matrix of a release opens no dataset store")

    monkeypatch.setattr(catalog, "read_files", counted)
    monkeypatch.setattr(census2_sdk, "open_store", refuse)
    presence = census.get_presence_matrix("homo_sapiens")
    pd.testing.assert_frame_equal(presence, want)
    store = release.store_name("homo_sapiens")
    assert {name.removeprefix(f"{store}/").split("/")[0] for name in read} == {
        "X",
        "var",
    }


def test_a_changed_file_of_the_presence_matrix_fails_the_read(
    live: dict[str, Path],
) -> None:
    manifest = built(live) / release.MANIFEST_NAME
    files = json.loads(manifest.read_text())["files"]
    store = release.store_name("homo_sapiens")
    chunk = next(n for n in files if n.startswith(f"{store}/X/c/"))
    (manifest.parent / chunk).write_bytes(b"other")
    census = census2_sdk.open_census([manifest])
    with pytest.raises(release.ReleaseError, match="SHA-256") as error:
        census.get_presence_matrix("homo_sapiens")
    assert str(manifest) in str(error.value)
    # `var` is another part of the store, and its files are whole.
    assert len(census.get_var("homo_sapiens")) == len(REFERENCE_IDS)


def test_a_release_without_the_gene_totals_fails_get_var(
    live: dict[str, Path],
) -> None:
    """The organism store holds a `var` with another column than the two totals."""
    directory = built(live)
    name = release.store_name("homo_sapiens")
    store = organism_store(directory, "homo_sapiens")
    store.var = cast("pd.DataFrame", store.var).rename(columns={"nnz": "other"})
    shutil.rmtree(directory / name)
    files = build_release._write_store(directory, name, store)
    manifest = directory / release.MANIFEST_NAME
    pinned = json.loads(manifest.read_text()) | {"files": files}
    manifest.write_text(json.dumps(pinned))
    census = census2_sdk.open_census([manifest])
    with pytest.raises(release.ReleaseError, match="n_measured_obs") as error:
        census.get_var("homo_sapiens")
    assert str(manifest) in str(error.value)
    assert name in str(error.value)


def test_a_dataset_store_with_other_genes_than_the_release_is_refused(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    census = census2_sdk.open_census([built(live) / release.MANIFEST_NAME])
    read_var = census2_sdk._read_var
    monkeypatch.setattr(
        census2_sdk, "_read_var", lambda row, clients: read_var(row, clients)[::-1]
    )
    with pytest.raises(census2_sdk.SourceConflict, match="genes of var differ"):
        census.get_var("homo_sapiens")


def test_a_release_and_a_catalog_read_the_dataset_stores(
    live: dict[str, Path], tmp_path: Path
) -> None:
    """The totals of a release count only its own datasets, so `var` leaves them out."""
    lab = tmp_path / "lab"
    lab.mkdir()
    adata = make_store("ds-lab", 8, REFERENCE_IDS[:6], ["lung"], ["normal"], 21)
    census = census2_sdk.open_census(
        [built(live) / release.MANIFEST_NAME, one_store_catalog(lab, adata, "ds-lab")]
    )
    current = census2_sdk.open_census([live["catalog"]])
    pd.testing.assert_frame_equal(
        census.get_var("homo_sapiens"), current.get_var("homo_sapiens")
    )
    presence = census.get_presence_matrix("homo_sapiens")
    assert list(presence.index) == [*STORES, "ds-lab"]
    pd.testing.assert_frame_equal(
        presence.iloc[:3], current.get_presence_matrix("homo_sapiens")
    )


def test_a_missing_store_fails_the_presence_matrix_of_a_release_and_a_catalog(
    live: dict[str, Path], tmp_path: Path
) -> None:
    lab = tmp_path / "lab"
    lab.mkdir()
    adata = make_store("ds-lab", 8, REFERENCE_IDS[:6], ["lung"], ["normal"], 21)
    manifest = built(live) / release.MANIFEST_NAME
    census = census2_sdk.open_census(
        [manifest, one_store_catalog(lab, adata, "ds-lab")]
    )
    store = live["prefix"] / "v-ds-b.zarr"
    shutil.rmtree(store)
    with pytest.raises(FileNotFoundError) as error:
        census.get_presence_matrix("homo_sapiens")
    for part in (str(store), "ds-b", str(manifest)):
        assert part in str(error.value)


def test_an_empty_result_of_a_release_has_the_obs_columns_of_the_release(
    live: dict[str, Path],
) -> None:
    """The fixture stores hold six `obs` columns, and the store format lists more."""
    census = census2_sdk.open_census([built(live) / release.MANIFEST_NAME])
    nothing = {"tissue": "no such tissue"}
    columns = [
        "dataset_id",
        "tissue",
        "disease",
        "assay_ontology_term_id",
        "is_primary_data",
        "observation_joinid",
    ]
    obs = census.get_obs("homo_sapiens", nothing)
    assert list(obs.columns) == columns
    assert len(obs) == 0
    result = census.get_anndata("homo_sapiens", nothing)
    assert result.uns["census2"]["stores_opened"] == 0
    pd.testing.assert_frame_equal(cast("pd.DataFrame", result.obs), obs)
    # The types are those of a read that opens the stores and keeps no cell. No store
    # holds `tissue_general`, so the catalog keeps the three stores for this filter.
    kept = {"tissue_general": "lung"}
    opened = census.get_anndata("homo_sapiens", kept)
    assert opened.uns["census2"]["stores_opened"] == 3
    assert opened.n_obs == 0
    # The fixture stores hold the strings of `observation_joinid` with another null
    # than the stores of the writer, so the comparison leaves that column out.
    assert [k for k in kinds(opened.obs) if k[0] != "observation_joinid"] == [
        k for k in kinds(obs) if k[0] != "observation_joinid"
    ]
    assert list(cast("pd.DataFrame", opened.obs).columns) == columns
    picked = census.get_obs("homo_sapiens", nothing, column_names=["disease"])
    assert list(picked.columns) == ["disease"]
    with pytest.raises(ValueError, match="no column"):
        census.get_obs("homo_sapiens", nothing, column_names=["cell_type"])
    # Only a release records the schema, so a catalog gives the store format's columns.
    current = census2_sdk.open_census([live["catalog"]])
    assert len(current.get_obs("homo_sapiens", nothing).columns) > len(columns)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda table: table.rename(columns={"type": "other"}), "one type column"),
        (lambda table: table.assign(extra="x"), "one type column"),
        (lambda table: table.assign(type="complex128"), "complex128"),
    ],
    ids=["no type column", "a second column", "a type outside the store format"],
)
def test_a_release_with_a_wrong_obs_schema_fails_an_empty_result(
    live: dict[str, Path], change: Any, message: str
) -> None:
    """The manifest lists the right digest for every file, and the schema table is wrong."""
    directory = built(live)
    name = release.store_name("homo_sapiens")
    store = organism_store(directory, "homo_sapiens")
    store.uns[release.CELL_OBS_SCHEMA] = change(store.uns[release.CELL_OBS_SCHEMA])
    shutil.rmtree(directory / name)
    files = build_release._write_store(directory, name, store)
    manifest = directory / release.MANIFEST_NAME
    pinned = json.loads(manifest.read_text()) | {"files": files}
    manifest.write_text(json.dumps(pinned))
    census = census2_sdk.open_census([manifest])
    nothing = {"tissue": "no such tissue"}
    for call in (census.get_obs, census.get_anndata):
        with pytest.raises(release.ReleaseError, match=message) as error:
            call("homo_sapiens", nothing)
        assert str(manifest) in str(error.value)
        assert name in str(error.value)


# --- the release builder -------------------------------------------------------


def add_store(live: dict[str, Path], adata: anndata.AnnData, dataset_id: str) -> None:
    """Write one more store, and build the live catalog again."""
    write_store(live["prefix"], adata, dataset_id)
    build_catalog.build(str(live["prefix"]), live["catalog"])


def built_directory(live: dict[str, Path]) -> Path:
    """The directory of the release `NAME` of the live catalog."""
    return live["catalog"].parent / "releases" / NAME


def built(live: dict[str, Path]) -> Path:
    """Build the release `NAME` of the live catalog. Return its directory."""
    build_release.build(live["catalog"], built_directory(live).parent, NAME)
    return built_directory(live)


def test_the_release_holds_the_stores_and_the_manifest(live: dict[str, Path]) -> None:
    directory = built(live)
    files = {
        p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file()
    }
    # Every other file belongs to the one organism store, which replaces the Parquet catalog.
    store = release.store_name("homo_sapiens") + "/"
    assert {f for f in files if not f.startswith(store)} == {release.MANIFEST_NAME}
    assert store + "zarr.json" in files


def plain(frame: pd.DataFrame) -> dict[str, list[Any]]:
    """The values of a frame as plain Python values, for the comparison of two reads.

    A missing value becomes None, and a value set becomes a sorted list.
    """

    def value(cell: Any) -> Any:
        if catalog.unrecorded(cell):
            return None
        if np.ndim(cell):
            return sorted(str(v) for v in cell)
        return cell.item() if isinstance(cell, np.generic) else cell

    return {str(c): [value(v) for v in frame[c]] for c in sorted(frame.columns)}


def test_a_release_gives_the_rows_and_the_counts_of_the_live_catalog(
    live: dict[str, Path],
) -> None:
    """The catalog has a missing value, a dataset with unknown values, and an empty set."""
    frame = pd.read_parquet(live["catalog"])
    frame["curation_schema_version"] = [None, "7.1.0", "7.1.0"]
    frame["spatial"] = pd.array([None, True, False], dtype="boolean")
    frame["tissue_type"] = pd.Series([None, [], ["tissue"]], dtype=object)
    frame.to_parquet(live["catalog"])
    pinned = census2_sdk.open_census([built(live) / release.MANIFEST_NAME])
    current = census2_sdk.open_census([live["catalog"]])

    rows = plain(current.catalog.drop(columns="source"))
    assert plain(pinned.catalog.drop(columns="source")) == rows
    assert rows["tissue_type"] == [None, [], ["tissue"]]
    assert rows["spatial"] == [None, True, False]
    assert rows["tissue"][2] == ["kidney"]
    counts = plain(current._cell_counts())
    assert plain(pinned._cell_counts()) == counts
    assert sum(counts["n_cells"]) == 75
    for obs_filter in (None, {"tissue": "lung"}, {"disease": "flu"}):
        want = current.count_cells("homo_sapiens", obs_filter)
        assert pinned.count_cells("homo_sapiens", obs_filter) == want


def test_open_census_reads_only_the_files_of_the_catalog_rows(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    manifest = built(live) / release.MANIFEST_NAME
    read: list[list[str]] = []
    read_files = catalog.read_files

    def counted(directory: str, names: Any) -> dict[str, bytes]:
        read.append(list(names))
        return read_files(directory, names)

    monkeypatch.setattr(catalog, "read_files", counted)
    census = census2_sdk.open_census([manifest])
    store = release.store_name("homo_sapiens")
    (opened,) = read
    assert opened[0] == f"{store}/zarr.json"
    # The SDK reads one file for each array of the rows, and no other `zarr.json`.
    arrays = {name.removeprefix(f"{store}/").partition("/c/")[0] for name in opened[1:]}
    assert len(arrays) == len(opened) - 1
    assert f"obsm/{release.VALUE_SETS}" in arrays
    assert f"uns/{release.VALUE_SET_LABELS}" in arrays
    assert {a.split("/")[0] for a in arrays} == {"obs", "obsm", "uns"}
    assert f"uns/{release.CELL_COUNTS}" not in arrays

    # The first count reads the one cell count file, and the next count reuses it.
    assert census.count_cells("homo_sapiens") == 75
    assert read[1:] == [[f"{store}/uns/{release.CELL_COUNTS}/c/0/0"]]
    assert census.count_cells("homo_sapiens", {"tissue": "kidney"}) == 20
    assert len(read) == 2


def test_a_release_at_a_remote_location_is_read_through_obstore(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """obstore reads a `file://` URL, so the test uses this URL in place of a bucket."""
    manifest = built(live) / release.MANIFEST_NAME
    schemes = (*catalog.REMOTE_SCHEMES, "file://")
    monkeypatch.setattr(catalog, "REMOTE_SCHEMES", schemes)
    census = census2_sdk.open_census([manifest.as_uri()])
    assert census.count_cells("homo_sapiens") == 75
    assert query(census, {"tissue": "kidney"}).n_obs == 20
    assert list(census.releases) == [NAME]

    (manifest.parent / row_file(manifest)).unlink()
    with pytest.raises(release.ReleaseError, match="lacks a file") as error:
        census2_sdk.open_census([manifest.as_uri()])
    assert manifest.as_uri() in str(error.value)


def test_the_first_count_works_from_another_working_directory(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The caller opens a release by a relative path and then changes the directory."""
    manifest = built(live) / release.MANIFEST_NAME
    monkeypatch.chdir(manifest.parent)
    census = census2_sdk.open_census([release.MANIFEST_NAME])
    monkeypatch.chdir(tmp_path)
    assert census.count_cells("homo_sapiens") == 75


def test_a_changed_file_of_the_cell_counts_fails_the_count(
    live: dict[str, Path],
) -> None:
    manifest = built(live) / release.MANIFEST_NAME
    store = manifest.parent / release.store_name("homo_sapiens")
    (store / "uns" / release.CELL_COUNTS / "c" / "0" / "0").write_bytes(b"other")
    # `open_census` leaves the cell counts for the first count.
    census = census2_sdk.open_census([manifest])
    with pytest.raises(release.ReleaseError, match="SHA-256") as error:
        census.count_cells("homo_sapiens")
    assert str(manifest) in str(error.value)
    assert query(census, {"tissue": "kidney"}).n_obs == 20


def test_a_release_of_a_catalog_without_cell_counts_refuses_a_count(
    live: dict[str, Path],
) -> None:
    pd.read_parquet(live["catalog"]).drop(columns=catalog.COUNTS).to_parquet(
        live["catalog"]
    )
    manifest = built(live) / release.MANIFEST_NAME
    census = census2_sdk.open_census([manifest])
    assert query(census, {"tissue": "kidney"}).n_obs == 20
    with pytest.raises(ValueError, match="no cell counts") as error:
        census.count_cells("homo_sapiens")
    assert str(manifest) in str(error.value)


def test_the_manifest_pins_the_stores_and_the_files(live: dict[str, Path]) -> None:
    directory = built(live)
    manifest = json.loads((directory / release.MANIFEST_NAME).read_text())
    assert release.validate_manifest(manifest) == manifest
    assert manifest["version"] == 2
    assert manifest["release"] == NAME
    assert manifest["gene_reference_version"] == {"homo_sapiens": "GENCODE v48"}
    assert manifest["stores"] == [
        {"dataset_version_id": f"v-{dataset_id}"} for dataset_id in STORES
    ]
    # The digests are those of the other files of the release, and of no other file.
    others = {
        str(p.relative_to(directory)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in directory.rglob("*")
        if p.is_file() and p.name != release.MANIFEST_NAME
    }
    assert manifest["files"] == others


def organism_store(directory: Path, organism: str) -> anndata.AnnData:
    """The store of one organism, as a plain anndata read gives it."""
    return anndata.read_zarr(directory / release.store_name(organism))


def test_the_presence_store_holds_the_measured_genes(live: dict[str, Path]) -> None:
    store = organism_store(built(live), "homo_sapiens")
    assert store.obs.index.name == "dataset_id"
    assert list(store.obs_names) == list(STORES)
    assert list(store.obs["dataset_version_id"]) == [f"v-{d}" for d in STORES]
    assert store.var.index.name == "feature_id"
    assert list(store.var_names) == REFERENCE_IDS
    assert isinstance(store.X, np.ndarray)
    assert store.X.dtype == np.bool_
    for dataset_id, flags in zip(store.obs_names, store.X, strict=True):
        assert list(np.asarray(REFERENCE_IDS)[flags]) == STORES[dataset_id][1]
    # The store holds the matrix that the SDK reads from the stores.
    census = census2_sdk.open_census([live["catalog"]])
    pd.testing.assert_frame_equal(
        store.to_df(), census.get_presence_matrix("homo_sapiens"), check_names=False
    )


def test_the_presence_store_holds_the_gene_totals(live: dict[str, Path]) -> None:
    var = organism_store(built(live), "homo_sapiens").var
    assert list(var.columns) == ["nnz", "n_measured_obs"]
    # The expected values come from the matrices that the fixture wrote.
    nnz = np.zeros(len(REFERENCE_IDS), dtype=np.int64)
    n_measured_obs = np.zeros(len(REFERENCE_IDS), dtype=np.int64)
    for seed, (dataset_id, spec) in enumerate(STORES.items()):
        counts = X(make_store(dataset_id, *spec, seed=seed)).toarray()
        nnz += np.count_nonzero(counts, axis=0)
        n_measured_obs += np.isin(REFERENCE_IDS, spec[1]) * spec[0]
    assert var["nnz"].dtype == var["n_measured_obs"].dtype == np.int64
    assert list(var["nnz"]) == list(nnz)
    assert list(var["n_measured_obs"]) == list(n_measured_obs)
    # Each store measured a part of the genes, and no gene has more cells than that.
    assert 0 < nnz.sum() < n_measured_obs.sum()
    assert set(n_measured_obs) > {75}


def test_the_store_holds_the_catalog_columns_in_obs(live: dict[str, Path]) -> None:
    store = organism_store(built(live), "homo_sapiens")
    rows = catalog.load(live["catalog"])
    scalar = [c for c in rows.columns if c not in ("dataset_id", *catalog.INDEXED)]
    assert list(store.obs.columns) == scalar
    assert {"store_uri", "organism", "spatial", "gene_reference_version"} < set(scalar)
    for column in scalar:
        assert list(store.obs[column]) == list(rows[column])
    # A string column stays one array of strings.
    assert isinstance(store.obs["organism"].dtype, pd.StringDtype)


def test_a_value_that_a_row_does_not_record_is_null_in_obs(
    live: dict[str, Path],
) -> None:
    frame = pd.read_parquet(live["catalog"])
    frame.loc[0, "curation_schema_version"] = None
    frame["spatial"] = pd.array([None, True, False], dtype="boolean")
    frame["is_primary_data"] = None
    frame.to_parquet(live["catalog"])
    obs = organism_store(built(live), "homo_sapiens").obs
    assert list(obs["curation_schema_version"].isna()) == [True, False, False]
    assert list(obs["curation_schema_version"][1:]) == ["7.1.0", "7.1.0"]
    assert list(obs["spatial"].isna()) == [True, False, False]
    assert list(obs["spatial"][1:]) == [True, False]
    # The column is empty for every dataset, so the builder leaves it out.
    assert "is_primary_data" not in obs.columns


def test_a_column_that_is_no_scalar_stops_the_build(live: dict[str, Path]) -> None:
    frame = pd.read_parquet(live["catalog"])
    frame["curation_schema_version"] = [["7.1.0"]] * len(frame)
    frame.to_parquet(live["catalog"])
    with pytest.raises(TypeError, match="curation_schema_version"):
        built(live)
    directory = live["catalog"].parent / "releases" / NAME
    assert not (directory / release.MANIFEST_NAME).exists()


def value_sets(store: anndata.AnnData) -> dict[str, list[bool]]:
    """The columns of the value set matrix of a store, by label."""
    labels = [str(v) for v in store.uns[release.VALUE_SET_LABELS]]
    matrix = np.asarray(store.obsm[release.VALUE_SETS])
    assert matrix.dtype == np.bool_
    return {name: list(column) for name, column in zip(labels, matrix.T, strict=True)}


def test_the_store_holds_the_value_sets(live: dict[str, Path]) -> None:
    """The rows are `ds-a`, `ds-b`, and `ds-c`, in catalog order."""
    sets = value_sets(organism_store(built(live), "homo_sapiens"))
    assert sets["tissue\tlung"] == [True, True, False]
    assert sets["tissue\tkidney"] == [False, False, True]
    assert sets["disease\tnormal ||  flu"] == [False, True, False]
    assert sets["tissue"] == [True, True, True]
    # `cell_type` is absent from the fixture stores, so its values are unknown.
    assert sets["cell_type"] == [False, False, False]
    assert not [name for name in sets if name.startswith("cell_type\t")]
    # The column names come first, and the values of one column are in sorted order.
    assert list(sets)[: len(catalog.INDEXED)] == list(catalog.INDEXED)
    tissues = [name for name in sets if name.startswith("tissue\t")]
    assert tissues == ["tissue\tkidney", "tissue\tliver", "tissue\tlung"]


def test_a_row_without_a_value_set_differs_from_an_empty_set(
    live: dict[str, Path],
) -> None:
    frame = catalog.load(live["catalog"])
    frame["tissue"] = pd.Series([None, [], ["lung"]], dtype=object)
    _, matrix, uns = build_release.catalog_parts(frame, None)
    sets = dict(zip(uns[release.VALUE_SET_LABELS], matrix.T, strict=True))
    assert list(sets["tissue"]) == [False, True, True]
    assert list(sets["tissue\tlung"]) == [False, False, True]
    assert [name for name in sets if name.startswith("tissue\t")] == ["tissue\tlung"]
    # The builder writes the count matrix only when the catalog has cell counts.
    assert release.CELL_COUNTS not in uns


def test_the_store_holds_the_cell_counts(live: dict[str, Path]) -> None:
    store = organism_store(built(live), "homo_sapiens")
    table = np.asarray(store.uns[release.CELL_COUNTS])
    want = catalog.load_counts(live["catalog"])
    assert table.dtype == np.int64
    assert table.shape == (len(want), len(release.COUNT_COLUMNS))
    columns = dict(zip(release.COUNT_COLUMNS, table.T, strict=True))
    owners = store.obs["dataset_version_id"].to_numpy()[columns["dataset"]]
    assert list(owners) == list(want["dataset_version_id"])
    assert list(columns["n_cells"]) == list(want["n_cells"])
    assert columns["n_cells"].sum() == 75
    assert list(columns["is_primary_data"]) == [1] * len(want)
    labels = [str(v) for v in store.uns[release.VALUE_SET_LABELS]]
    for column in catalog.COUNTED:
        got = [
            None if code < 0 else labels[code].removeprefix(f"{column}\t")
            for code in columns[column]
        ]
        assert got == [None if pd.isna(v) else str(v) for v in want[column]]
    # A column that is absent from the stores is null in every entry.
    assert set(columns["cell_type"]) == {-1}
    assert columns["tissue"].min() >= len(catalog.INDEXED)


def test_a_counted_value_has_a_label_without_a_value_set(
    live: dict[str, Path],
) -> None:
    counts = catalog.load_counts(live["catalog"])
    cast("Any", counts).loc[0, "tissue"] = "brain"
    _, matrix, uns = build_release.catalog_parts(catalog.load(live["catalog"]), counts)
    labels = list(uns[release.VALUE_SET_LABELS])
    brain = labels.index("tissue\tbrain")
    assert not matrix[:, brain].any()
    assert uns[release.CELL_COUNTS][0, release.COUNT_COLUMNS.index("tissue")] == brain


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [("n_cells", None, "no n_cells"), ("donor_id", "d1", r"fields \['donor_id'\]")],
)
def test_a_cell_count_entry_with_other_fields_stops_the_build(
    live: dict[str, Path], column: str, value: Any, message: str
) -> None:
    counts = catalog.load_counts(live["catalog"])
    counts[column] = counts.get(column)
    cast("Any", counts).loc[0, column] = value
    with pytest.raises(ValueError, match=message):
        build_release.catalog_parts(catalog.load(live["catalog"]), counts)


def test_each_array_of_the_catalog_parts_is_one_object(tmp_path: Path) -> None:
    """anndata splits arrays of these sizes into chunks, and each chunk is one file."""
    adata = anndata.AnnData(
        obs=pd.DataFrame(index=[f"ds-{i}" for i in range(1200)]),
        uns={release.CELL_COUNTS: np.ones((300_000, 15), dtype=np.int64)},
    )
    adata.obsm[release.VALUE_SETS] = np.ones((1200, 4000), dtype=bool)

    def chunks(files: Any) -> dict[str, int]:
        arrays = [str(f).partition("/c/")[0] for f in files if "/c/" in str(f)]
        return {a.partition(".zarr/")[2]: arrays.count(a) for a in set(arrays)}

    adata.write_zarr(tmp_path / "plain.zarr")
    plain = chunks(p for p in (tmp_path / "plain.zarr").rglob("*") if p.is_file())
    assert plain[f"obsm/{release.VALUE_SETS}"] > 1
    assert plain[f"uns/{release.CELL_COUNTS}"] > 1
    written = chunks(build_release._write_store(tmp_path, "store.zarr", adata))
    assert written.keys() == plain.keys()
    assert set(written.values()) == {1}
    back = anndata.read_zarr(tmp_path / "store.zarr")
    assert np.asarray(back.uns[release.CELL_COUNTS]).shape == (300_000, 15)
    assert np.asarray(back.obsm[release.VALUE_SETS]).all()


def test_the_store_holds_the_schema_of_the_cell_obs(live: dict[str, Path]) -> None:
    """The table has the `obs` columns of the fixture stores, in their order."""
    schema = organism_store(built(live), "homo_sapiens").uns[release.CELL_OBS_SCHEMA]
    assert schema.index.name == "column"
    assert list(schema.columns) == ["type"]
    assert list(zip(schema.index, schema["type"], strict=True)) == [
        ("dataset_id", "category"),
        ("tissue", "category"),
        ("disease", "category"),
        ("assay_ontology_term_id", "category"),
        ("is_primary_data", "bool"),
        ("observation_joinid", "string"),
    ]
    assert set(schema["type"]) <= {t.value for t in census2_dataset_writer.ColType}


def test_the_schema_names_each_column_type_of_the_store_format(
    tmp_path: Path,
) -> None:
    """The `obs` has one column of each `ColType`, in the form that anndata writes."""
    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical(["b", "a", "b"]),
            "is_primary_data": np.array([True, False, True]),
            "observation_joinid": pd.array(["x", "y", "z"]),
            "nnz": np.arange(3, dtype=np.int64),
            "raw_sum": np.arange(3, dtype=np.float64),
        },
        index=["c0", "c1", "c2"],
    )
    anndata.AnnData(obs=obs).write_zarr(tmp_path / "store.zarr")
    group = zarr.open_group(tmp_path / "store.zarr", mode="r")["obs"]
    assert isinstance(group, zarr.Group)
    schema = build_release.obs_schema("store.zarr", group)
    assert schema == [
        ("cell_type", "category"),
        ("is_primary_data", "bool"),
        ("observation_joinid", "string"),
        ("nnz", "int64"),
        ("raw_sum", "float64"),
    ]
    types = [t.value for t in census2_dataset_writer.ColType]
    assert sorted(col_type for _, col_type in schema) == sorted(types)


def test_the_builder_reads_no_cell_value_of_obs(live: dict[str, Path]) -> None:
    """The builder derives the cell `obs` schema from the `obs` metadata alone."""
    chunks = [
        path for path in live["prefix"].glob("*.zarr/obs/**/c/**/*") if path.is_file()
    ]
    assert chunks
    for path in chunks:
        path.write_bytes(b"content that is no chunk")
    schema = organism_store(built(live), "homo_sapiens").uns[release.CELL_OBS_SCHEMA]
    assert list(schema.index[:2]) == ["dataset_id", "tissue"]
    # A read of `obs` fails on this content.
    with pytest.raises(Exception, match="checksum"):
        anndata.read_zarr(live["prefix"] / "v-ds-a.zarr")


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("one more column", r"\('n_genes', 'int64'\)"),
        ("another type", r"\('is_primary_data', 'int64'\)"),
        ("another order", "the order"),
    ],
)
def test_the_builder_refuses_a_store_with_other_obs_columns(
    live: dict[str, Path], change: str, message: str
) -> None:
    """Every dataset store of the organism is expected to match the cell `obs` schema."""
    adata = make_store("ds-other", 4, REFERENCE_IDS[:3], ["lung"], ["normal"], 51)
    obs = cast("pd.DataFrame", adata.obs)
    if change == "one more column":
        obs["n_genes"] = np.arange(4, dtype=np.int64)
    if change == "another type":
        obs["is_primary_data"] = obs["is_primary_data"].astype(np.int64)
    if change == "another order":
        adata.obs = obs[list(obs.columns[::-1])]
    add_store(live, adata, "ds-other")
    found = rf"v-ds-other.zarr.*obs columns.*v-ds-a.zarr.*homo_sapiens.*{message}"
    with pytest.raises(ValueError, match=found):
        built(live)
    directory = live["catalog"].parent / "releases" / NAME
    assert not (directory / release.MANIFEST_NAME).exists()


def test_an_obs_column_outside_the_store_format_stops_the_build(
    live: dict[str, Path],
) -> None:
    adata = make_store("ds-other", 4, REFERENCE_IDS[:3], ["lung"], ["normal"], 51)
    cast("pd.DataFrame", adata.obs)["n_genes"] = np.arange(4, dtype=np.int32)
    add_store(live, adata, "ds-other")
    with pytest.raises(ValueError, match=r"v-ds-other.zarr.*n_genes is array of int32"):
        built(live)


def test_a_store_without_its_nnz_file_stops_the_build(live: dict[str, Path]) -> None:
    missing = nnz_file(live["prefix"], "ds-b")
    missing.unlink()
    with pytest.raises(FileNotFoundError, match=missing.name) as error:
        built(live)
    assert "v-ds-b.zarr" in str(error.value)
    directory = live["catalog"].parent / "releases" / NAME
    assert not (directory / release.MANIFEST_NAME).exists()


def wrong_nnz(change: str) -> Any:
    """The nnz array of the store `ds-a`, which measured genes 0 to 11, with one fault."""
    nnz = np.zeros(len(REFERENCE_IDS), dtype=np.int64)
    nnz[:12] = 3
    if change == "length":
        return nnz[:-1]
    if change == "dtype":
        return nnz.astype(np.int32)
    if change == "unmeasured":
        nnz[15] = 1
    if change == "above n_obs":
        nnz[0] = 31
    if change == "negative":
        nnz[0] = -1
    return nnz


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("length", r"shape \(19,\)"),
        ("dtype", "int32"),
        ("unmeasured", "did not measure"),
        ("above n_obs", "outside 0 to 30"),
        ("negative", "outside 0 to 30"),
    ],
)
def test_a_wrong_nnz_file_stops_the_build(
    live: dict[str, Path], change: str, message: str
) -> None:
    path = nnz_file(live["prefix"], "ds-a")
    np.save(path, wrong_nnz(change))
    with pytest.raises(ValueError, match=message) as error:
        built(live)
    assert path.name in str(error.value)
    directory = live["catalog"].parent / "releases" / NAME
    assert not (directory / release.MANIFEST_NAME).exists()


@pytest.mark.parametrize("content", [b"", b"not an array", b"PK\x03\x04 no archive"])
def test_an_nnz_file_that_is_no_array_stops_the_build(
    live: dict[str, Path], content: bytes
) -> None:
    path = nnz_file(live["prefix"], "ds-a")
    path.write_bytes(content)
    with pytest.raises(ValueError, match=f"{path.name} is not a .npy array"):
        built(live)


def test_the_builder_refuses_cell_counts_that_exceed_int64(
    live: dict[str, Path],
) -> None:
    """Each count is in range, and the sum of two of them is not."""
    frame = pd.read_parquet(live["catalog"])
    frame["n_obs"] = 2**62
    frame.to_parquet(live["catalog"])
    with pytest.raises(ValueError, match="homo_sapiens.*exceed int64"):
        built(live)


def test_each_organism_has_its_organism_store(live: dict[str, Path]) -> None:
    """A mouse store has another `var`, and the store of the mouse has those genes."""
    mouse_ids = [f"ENSMUSG{j:011d}" for j in range(7)]
    adata = make_store(
        "ds-m", 5, mouse_ids[2:5], ["lung"], ["normal"], 31, var_ids=mouse_ids
    )
    adata.uns["organism_ontology_term_id"] = "NCBITaxon:10090"
    write_store(live["prefix"], adata, "ds-m")
    record = dict(
        census2_dataset_writer.read_summary(live["prefix"] / "v-ds-m.zarr") or {}
    )
    set_summary(
        live["prefix"] / "v-ds-m.zarr",
        record | {"gene_reference_version": "GENCODE M37"},
    )
    build_catalog.build(str(live["prefix"]), live["catalog"])

    directory = built(live)

    manifest = json.loads((directory / release.MANIFEST_NAME).read_text())
    assert manifest["gene_reference_version"] == {
        "homo_sapiens": "GENCODE v48",
        "mus_musculus": "GENCODE M37",
    }
    mouse = organism_store(directory, "mus_musculus")
    assert list(mouse.obs_names) == ["ds-m"]
    assert list(np.flatnonzero(np.asarray(mouse.X)[0])) == [2, 3, 4]
    # The totals hold the genes of each organism, from the stores of that organism.
    assert list(mouse.var_names) == mouse_ids
    assert list(mouse.var["nnz"]) == list(np.count_nonzero(X(adata).toarray(), axis=0))
    assert list(mouse.var["n_measured_obs"]) == [0, 0, 5, 5, 5, 0, 0]
    human = organism_store(directory, "homo_sapiens")
    assert list(human.obs_names) == list(STORES)
    # Each organism store carries the catalog and the cell counts of its own organism.
    assert set(mouse.obs["organism"]) == {"mus_musculus"}
    assert set(human.obs["organism"]) == {"homo_sapiens"}
    assert np.asarray(mouse.uns[release.CELL_COUNTS])[:, -1].sum() == 5
    assert set(np.asarray(mouse.uns[release.CELL_COUNTS])[:, 0]) == {0}
    assert np.asarray(human.uns[release.CELL_COUNTS])[:, -1].sum() == 75
    assert list(human.var_names) == REFERENCE_IDS
    census = census2_sdk.open_census([directory / release.MANIFEST_NAME])
    assert census.count_cells("mus_musculus") == 5
    assert census.count_cells("homo_sapiens") == 75


def test_a_later_write_does_not_change_the_release(live: dict[str, Path]) -> None:
    manifest = built(live) / release.MANIFEST_NAME
    before = query(census2_sdk.open_census([manifest]), {"tissue": "lung"})
    # The live catalog matches the release until the next write.
    same(before, query(census2_sdk.open_census([live["catalog"]]), {"tissue": "lung"}))

    adata = make_store("ds-new", 9, REFERENCE_IDS[:4], ["lung"], ["normal"], 41)
    add_store(live, adata, "ds-new")

    pinned = census2_sdk.open_census([manifest])
    after = query(pinned, {"tissue": "lung"})
    same(before, after)
    assert after.n_obs == before.n_obs
    assert after.uns["census2"]["stores_in_catalog"] == 3
    assert pinned.count_cells("homo_sapiens") == 75
    current = census2_sdk.open_census([live["catalog"]])
    assert current.count_cells("homo_sapiens") == 75 + 9


@pytest.mark.parametrize(
    ("owner", "step", "written"),
    [
        # The build stops at the first store, and then at the rename of the manifest.
        (build_release, "read_store", []),
        (Path, "replace", ["census/homo_sapiens.zarr/zarr.json"]),
    ],
)
def test_a_stopped_build_leaves_no_manifest(
    live: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    owner: Any,
    step: str,
    written: list[str],
) -> None:
    original = getattr(owner, step)

    def stop(*args: Any) -> Any:
        # zarr also renames the files that it writes. Stop at the manifest only.
        if owner is Path and Path(args[1]).name != release.MANIFEST_NAME:
            return original(*args)
        raise RuntimeError("stop")

    with monkeypatch.context() as patch:
        patch.setattr(owner, step, stop)
        with pytest.raises(RuntimeError, match="stop"):
            built(live)
    directory = live["catalog"].parent / "releases" / NAME
    for path in written:
        assert (directory / path).exists()
    assert not (directory / release.MANIFEST_NAME).exists()
    with pytest.raises(FileNotFoundError):
        census2_sdk.open_census([directory / release.MANIFEST_NAME])
    # A release is a new directory, so the next build needs the old one removed.
    with pytest.raises(FileExistsError, match=NAME):
        built(live)
    shutil.rmtree(directory)
    assert built(live) == directory
    assert (
        census2_sdk.open_census([directory / release.MANIFEST_NAME]).count_cells(
            "homo_sapiens"
        )
        == 75
    )


@pytest.mark.parametrize("rows", [[0], [0, 1, 2]])
def test_the_builder_refuses_a_row_without_an_organism(
    live: dict[str, Path], rows: list[int]
) -> None:
    frame = pd.read_parquet(live["catalog"])
    frame.loc[rows, "organism"] = None
    frame.to_parquet(live["catalog"])
    with pytest.raises(ValueError, match=f"{len(rows)} rows record no organism"):
        built(live)
    assert not (live["catalog"].parent / "releases").exists()


def test_the_builder_refuses_a_dataset_in_two_rows(live: dict[str, Path]) -> None:
    """The SDK refuses such a catalog, so the builder writes no release from it."""
    frame = pd.read_parquet(live["catalog"])
    repeated = str(frame["dataset_id"].iloc[0])
    pd.concat([frame, frame.iloc[[0]]], ignore_index=True).to_parquet(live["catalog"])
    with pytest.raises(ValueError, match=f"more than one row names .*{repeated}"):
        built(live)
    assert not (live["catalog"].parent / "releases").exists()


def test_the_builder_refuses_a_dataset_version_in_two_rows(
    live: dict[str, Path],
) -> None:
    """A cell count entry finds its dataset by `dataset_version_id`."""
    frame = pd.read_parquet(live["catalog"])
    frame["dataset_version_id"] = "v-ds-a"
    frame.to_parquet(live["catalog"])
    with pytest.raises(ValueError, match="more than one row names .*v-ds-a"):
        built(live)
    assert not (live["catalog"].parent / "releases").exists()


def test_the_builder_refuses_a_directory_that_holds_a_release(
    live: dict[str, Path],
) -> None:
    directory = built(live)
    manifest = (directory / release.MANIFEST_NAME).read_bytes()
    adata = make_store("ds-new", 9, REFERENCE_IDS[:4], ["lung"], ["normal"], 41)
    add_store(live, adata, "ds-new")
    with pytest.raises(FileExistsError, match=NAME):
        built(live)
    assert (directory / release.MANIFEST_NAME).read_bytes() == manifest
    assert list(organism_store(directory, "homo_sapiens").obs_names) == list(STORES)


@pytest.mark.parametrize("name", ["", ".", "..", "a/b"])
def test_the_builder_refuses_a_name_that_is_no_directory_name(
    live: dict[str, Path], name: str
) -> None:
    releases = live["catalog"].parent / "releases"
    with pytest.raises(ValueError, match="release name"):
        build_release.build(live["catalog"], releases, name)
    assert not releases.exists()


def test_the_builder_refuses_two_reference_versions_of_one_organism(
    live: dict[str, Path],
) -> None:
    store = live["prefix"] / "v-ds-b.zarr"
    record = dict(census2_dataset_writer.read_summary(store) or {})
    set_summary(store, record | {"gene_reference_version": "GENCODE v47"})
    build_catalog.build(str(live["prefix"]), live["catalog"])
    with pytest.raises(ValueError, match=r"homo_sapiens.*GENCODE v47"):
        built(live)
    assert not (live["catalog"].parent / "releases").exists()


@pytest.mark.parametrize(
    "var_ids",
    [
        # The same genes in another order, another gene, and fewer genes.
        REFERENCE_IDS[::-1],
        [*REFERENCE_IDS[:-1], "ENSG99999999999"],
        REFERENCE_IDS[:7],
    ],
)
def test_the_builder_refuses_a_store_with_other_genes_in_var(
    live: dict[str, Path], var_ids: list[str]
) -> None:
    """Positions in `var` need the same genes in the same order in each store."""
    adata = make_store(
        "ds-other", 4, REFERENCE_IDS[:3], ["lung"], ["normal"], 51, var_ids=var_ids
    )
    add_store(live, adata, "ds-other")
    with pytest.raises(ValueError, match=r"v-ds-other.zarr.*v-ds-a.zarr.*homo_sapiens"):
        built(live)
    directory = live["catalog"].parent / "releases" / NAME
    assert not (directory / release.MANIFEST_NAME).exists()


def test_the_builder_opens_each_store_one_time(
    live: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    opened = []
    open_store = catalog.open_store

    def counted(uri: Any, bucket_clients: Any = None) -> Any:
        opened.append(Path(str(uri)).name)
        return open_store(uri, bucket_clients)

    monkeypatch.setattr(catalog, "open_store", counted)
    built(live)
    assert opened == [f"v-{dataset_id}.zarr" for dataset_id in STORES]


def test_the_builder_refuses_a_store_without_measured(live: dict[str, Path]) -> None:
    adata = make_store("ds-old", 4, REFERENCE_IDS[:3], ["lung"], ["normal"], 61)
    adata.var = cast("pd.DataFrame", adata.var).drop(columns="measured")
    add_store(live, adata, "ds-old")
    with pytest.raises(ValueError, match=r"v-ds-old.zarr.*measured"):
        built(live)


def test_the_command_builds_a_release(
    live: dict[str, Path], capsys: pytest.CaptureFixture[str]
) -> None:
    releases = live["catalog"].parent / "releases"
    assert build_release.main([str(live["catalog"]), str(releases), NAME]) == 0
    assert "3 stores" in capsys.readouterr().out
    assert (releases / NAME / release.MANIFEST_NAME).exists()
    assert build_release.main([str(live["catalog"])]) == 2


def test_a_count_code_names_a_label_of_its_own_column() -> None:
    labels = [release.label("tissue", "lung"), release.label("disease", "normal")]
    tissue = release.COUNT_COLUMNS.index("tissue")
    row = np.full(len(release.COUNT_COLUMNS), -1, dtype=np.int64)
    row[0], row[-2], row[-1] = 0, 1, 5

    def counts(code: int) -> pd.DataFrame:
        table = row.copy()
        table[tissue] = code
        group = zarr.open_group(zarr.storage.MemoryStore(), mode="w", zarr_format=3)
        write_elem(group.require_group("uns"), release.CELL_COUNTS, table[None, :])
        return release._counts(group, labels, np.array(["v1"], dtype=object))

    assert counts(0)["tissue"].tolist() == ["lung"]
    # The code 1 is in the range of the labels, and its label is of `disease`.
    with pytest.raises(release.ReleaseError, match="another column"):
        counts(1)
