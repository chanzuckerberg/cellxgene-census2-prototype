"""Unit tests for the store builder. No network, no AWS, no container.

These cover the properties the module docstring promises, because a caller
relies on them: the round trip, the gene projection, the slot policy, admission
as a normal outcome, the memory contract, the cell order, provenance, and
destination handling.

The gene reference is a 24-row file in a `refdata` directory, staged for every
test, and the default configuration names it. Its order is the reverse of the
fixture's gene order, so a projection that keeps the source order fails.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
from typing import Any, cast

import anndata
import census2_dataset_writer
import dask.array as da
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import zarr
from anndata.io import read_elem
from dask.delayed import delayed

TAXON = "NCBITaxon:9606"
# The writer adds dataset_id (first) and the other derived columns, and copies COPIED.
OBS_NAMES = [name for name, _ in census2_dataset_writer.OBS_COLUMNS]
COPIED = [n for n in OBS_NAMES if n not in census2_dataset_writer.DERIVED_OBS_COLUMNS]
REF_IDS = [f"ENSG{j:05d}" for j in reversed(range(24))]

# A Discover h5ad holds no identifiers, so every store needs these from its caller.
IDS = {"dataset_id": "dataset-1", "dataset_version_id": "version-1"}


def build(
    f: h5py.File, **kwargs: Any
) -> tuple[anndata.AnnData | None, census2_dataset_writer.Result]:
    """`census2_dataset_writer.build`, with the test identifiers."""
    return census2_dataset_writer.build(
        f,
        dataset_id=IDS["dataset_id"],
        dataset_version_id=IDS["dataset_version_id"],
        **kwargs,
    )


def create(source: Any, dest: Any, **kwargs: Any) -> census2_dataset_writer.Result:
    """`census2_dataset_writer.create`, with the test identifiers."""
    return census2_dataset_writer.create(
        source,
        dest,
        dataset_id=IDS["dataset_id"],
        dataset_version_id=IDS["dataset_version_id"],
        **kwargs,
    )


@pytest.fixture(autouse=True)
def refdata(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Stage the test reference, and make the default configuration name it."""
    root = tmp_path / "refdata"
    root.mkdir()
    rows = "".join(f"{g},name{g},1,100,protein_coding\n" for g in REF_IDS)
    data = gzip.compress(rows.encode())
    (root / "genes_test.csv.gz").write_bytes(data)
    spec = {
        "file": "genes_test.csv.gz",
        "version": "TEST v1",
        "sha256": hashlib.sha256(data).hexdigest(),
        "url": "https://example.invalid/genes_test.csv.gz",
    }
    monkeypatch.setitem(
        census2_dataset_writer.DEFAULTS, "gene_references", {TAXON: spec}
    )
    return root


def cxg_obs(n_obs: int, rng: np.random.Generator) -> pd.DataFrame:
    """The CxG obs columns that every Discover dataset holds, and no other."""

    def labels(*values: str) -> Any:
        return pd.Categorical(rng.choice(list(values), n_obs))

    return pd.DataFrame(
        {
            "assay": pd.Categorical(["10x 3' v3"] * n_obs),
            "assay_ontology_term_id": pd.Categorical(["EFO:0009922"] * n_obs),
            "cell_type": labels("a", "b"),
            "cell_type_ontology_term_id": labels("CL:0000236", "CL:0000624"),
            "development_stage": pd.Categorical(["adult"] * n_obs),
            "development_stage_ontology_term_id": pd.Categorical(
                ["HsapDv:0000087"] * n_obs
            ),
            "disease": pd.Categorical(["normal"] * n_obs),
            "disease_ontology_term_id": pd.Categorical(["PATO:0000461"] * n_obs),
            "donor_id": labels("d1", "d2"),
            "is_primary_data": np.ones(n_obs, dtype=bool),
            "observation_joinid": [f"j{i}" for i in range(n_obs)],
            "self_reported_ethnicity": pd.Categorical(["unknown"] * n_obs),
            "self_reported_ethnicity_ontology_term_id": pd.Categorical(
                ["unknown"] * n_obs
            ),
            "sex": pd.Categorical(["female"] * n_obs),
            "sex_ontology_term_id": pd.Categorical(["PATO:0000383"] * n_obs),
            "suspension_type": pd.Categorical(["cell"] * n_obs),
            "tissue": pd.Categorical(["lung"] * n_obs),
            "tissue_ontology_term_id": pd.Categorical(["UBERON:0002048"] * n_obs),
            "tissue_type": pd.Categorical(["tissue"] * n_obs),
        },
        index=[f"cell{i}" for i in range(n_obs)],
    )


def dataset(
    n_obs: int = 40,
    n_var: int = 12,
    *,
    dense: bool = False,
    raw: bool = True,
    extras: bool = False,
    seed: int = 0,
) -> anndata.AnnData:
    """A small AnnData shaped like a Discover dataset.

    With `raw`, `raw.X` holds the counts and `X` holds half of each count, so a
    test can tell which matrix a store took.
    """
    rng = np.random.default_rng(seed)
    x: Any = (
        rng.random((n_obs, n_var), dtype="float32")
        if dense
        else sp.random(
            n_obs, n_var, density=0.3, format="csr", dtype="float32", random_state=seed
        )
    )
    obs = cxg_obs(n_obs, rng)
    var = pd.DataFrame(
        {
            "feature_name": [f"gene{j}" for j in range(n_var)],
            "feature_biotype": pd.Categorical(["gene"] * n_var),
            "feature_reference": pd.Categorical([TAXON] * n_var),
        },
        index=[f"ENSG{j:05d}" for j in range(n_var)],
    )
    adata = anndata.AnnData(X=x, obs=obs, var=var)
    adata.uns = {
        "schema_version": "7.1.0",
        "organism_ontology_term_id": TAXON,
        "title": "not a Census uns key",
    }
    if extras:
        adata.obsm["X_pca"] = rng.random((n_obs, 3), dtype="float32")
        adata.varm["gene_stuff"] = rng.random((n_var, 2), dtype="float32")
        adata.layers["counts"] = x
    if raw:
        adata.raw = adata
        adata.X = x * 0.5
    return adata


def written(
    tmp_path: Path, **kwargs: Any
) -> tuple[Path, census2_dataset_writer.Result]:
    """Write a dataset to h5ad, build a store from it, return both."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset(**kwargs).write_h5ad(source)
    result = create(source, dest, refdata=tmp_path / "refdata")
    return dest, result


def counts(adata: Any) -> tuple[np.ndarray[Any, Any], list[str]]:
    """The source counts, dense, and their feature_ids: raw when it exists."""
    part = adata.raw if adata.raw is not None else adata
    x = part.X.toarray() if hasattr(part.X, "toarray") else np.asarray(part.X)
    return x, [str(i) for i in part.var.index]


def projected(adata: Any) -> np.ndarray[Any, Any]:
    """The source counts on the reference genes, by brute force."""
    x, ids = counts(adata)
    out = np.zeros((x.shape[0], len(REF_IDS)), dtype=x.dtype)
    for j, gene in enumerate(ids):
        if gene in REF_IDS:
            out[:, REF_IDS.index(gene)] = x[:, j]
    return out


def source_positions(dest: Path) -> np.ndarray[Any, Any]:
    """The store position of each kept source cell, in source order.

    A store holds its cells in cell order, so a test finds a source cell by its
    cell key. The fixture's `observation_joinid` is `j<i>` for source cell `i`.
    """
    obs: Any = read_elem(zarr.open_consolidated(dest, mode="r")["obs"])
    return np.argsort([int(joinid[1:]) for joinid in obs.index])


def stored_obs(dest: Path) -> pd.DataFrame:
    """The `obs` of a store, with the cells back in source order."""
    obs: Any = read_elem(zarr.open_consolidated(dest, mode="r")["obs"])
    return cast("pd.DataFrame", obs.iloc[source_positions(dest)])


def stored_x(dest: Path) -> sp.csr_matrix:
    """The `X` of a store, with the cells back in source order."""
    x: Any = read_elem(zarr.open_consolidated(dest, mode="r")["X"])
    assert isinstance(x, (sp.csr_matrix, sp.csr_array)), type(x)
    return sp.csr_matrix(x)[source_positions(dest)]


def values(array: Any) -> np.ndarray[Any, Any]:
    """A whole array as values, so a comparison ignores the stored width.

    Typed as Any at both ends: a zarr group member and a read_elem result are
    each a wide union, so this is where the dynamic boundary is named.
    """
    return np.asarray(array)


# --- the round trip -------------------------------------------------------


@pytest.mark.parametrize(
    ("dense", "raw"), [(False, True), (False, False), (True, False), (True, True)]
)
def test_round_trip(tmp_path: Path, dense: bool, raw: bool) -> None:
    dest, result = written(tmp_path, dense=dense, raw=raw)
    assert result["admitted"] is True

    source: Any = anndata.read_h5ad(tmp_path / "source.h5ad")
    store: Any = zarr.open_consolidated(dest, mode="r")

    # Compare through read_elem, the same surface a reader uses. Reaching into
    # the layout instead is misleading: obs/_index reads back as a group.
    obs: Any = read_elem(store["obs"])
    # The store holds the cells in cell order, and the index is the cell key.
    assert obs.index.name == "observation_joinid"
    assert list(obs.index) != list(source.obs["observation_joinid"])
    obs = stored_obs(dest)
    assert list(obs.index) == list(source.obs["observation_joinid"])
    # The store holds the schema's columns, `dataset_id` first, with the
    # source's values.
    assert list(obs.columns) == OBS_NAMES
    assert set(obs["dataset_id"]) == {IDS["dataset_id"]}
    for name in COPIED:
        assert list(obs[name].astype(str)) == list(source.obs[name].astype(str))
    assert set(obs["tissue_general"]) == {"lung"}

    # X is the counts on the reference genes, and sparse even from a dense source.
    x = stored_x(dest)
    assert np.array_equal(x.toarray(), projected(source))


def test_the_store_holds_counts_on_the_reference(tmp_path: Path) -> None:
    dest, result = written(tmp_path, raw=True)
    store: Any = zarr.open_consolidated(dest, mode="r")
    source: Any = anndata.read_h5ad(tmp_path / "source.h5ad")

    var: Any = read_elem(store["var"])
    assert list(var.index) == REF_IDS
    measured = census2_dataset_writer.MEASURED_COLUMN
    assert list(var.columns) == [*census2_dataset_writer.genes.COLUMNS, measured]
    # The assayed genes are the source genes, wherever they sit in the reference.
    assert set(var.index[var[measured]]) == set(source.raw.var.index)
    assert result["gene_reference_version"] == "TEST v1"
    # raw.X holds the counts, and X the halved values: the store took raw.X.
    assert "raw" not in result["slots"]
    assert "raw" not in store or store["raw"].attrs.get("encoding-type") != "raw"
    assert np.array_equal(stored_x(dest).toarray(), projected(source))
    assert not np.array_equal(stored_x(dest).toarray(), 0.5 * projected(source))


def test_the_projection_keeps_every_stored_value(tmp_path: Path) -> None:
    """The remap moves values and drops none, and leaves the CSR canonical."""
    dest, _ = written(tmp_path, raw=False)
    source: Any = anndata.read_h5ad(tmp_path / "source.h5ad")
    x = stored_x(dest)
    assert x.nnz == source.X.nnz
    assert x.has_canonical_format
    assert np.array_equal(values(x.indptr), values(source.X.indptr))


def test_non_genes_and_other_organisms_are_dropped(tmp_path: Path) -> None:
    """Disposition row 12: a spike-in and a viral gene have no reference position."""
    adata = dataset(n_var=4, raw=False)
    extra = pd.DataFrame(
        {
            "feature_name": ["ERCC-00002", "ORF1ab"],
            "feature_biotype": pd.Categorical(["spike-in", "gene"]),
            "feature_reference": pd.Categorical(
                ["NCBITaxon:32630", "NCBITaxon:2697049"]
            ),
        },
        index=["ERCC-00002", "ENSSASG00005000002"],
    )
    rng = np.random.default_rng(1)
    extra_x = rng.integers(1, 5, (adata.n_obs, 2)).astype("float32")
    x, _ = counts(adata)
    obs: Any = adata.obs
    source_var: Any = adata.var
    var = pd.concat([source_var, extra])
    adata = anndata.AnnData(
        X=sp.csr_matrix(np.hstack([x, extra_x])), obs=obs, var=var, uns=dict(adata.uns)
    )
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata.write_h5ad(source)

    result = create(source, dest, refdata=tmp_path / "refdata")

    assert result["dropped_var_features"] == ["ERCC-00002", "ENSSASG00005000002"]
    assert np.array_equal(stored_x(dest).toarray(), projected(adata))


def test_a_gene_outside_the_reference_is_refused(tmp_path: Path) -> None:
    adata = dataset(n_var=4, raw=False)
    adata.var.index = pd.Index(["ENSG00000", "ENSG00001", "ENSG00002", "ENSG99999"])
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata.write_h5ad(source)

    with pytest.raises(
        census2_dataset_writer.genes.GeneReferenceMismatch, match="ENSG99999"
    ):
        create(source, dest, refdata=tmp_path / "refdata")
    assert not dest.exists()


@pytest.mark.parametrize("column", ["feature_biotype", "feature_reference"])
def test_a_var_without_a_feature_column_is_refused(refdata: Path, column: str) -> None:
    adata = dataset(raw=False)
    var: Any = adata.var  # the getter's union includes Dataset2D
    adata.var = var.drop(columns=[column])
    with pytest.raises(ValueError, match=f"var lacks {column}"):
        census2_dataset_writer.harmonize(adata, refdata=refdata)


def test_a_reference_with_another_digest_is_refused(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    config = census2_dataset_writer.load_config()
    config["gene_references"] = {
        TAXON: {**config["gene_references"][TAXON], "sha256": "0" * 64}
    }
    with pytest.raises(ValueError, match="digest"):
        create(
            source, tmp_path / "store.zarr", config=config, refdata=tmp_path / "refdata"
        )


def test_an_admitted_dataset_needs_refdata(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    with pytest.raises(ValueError, match="refdata"):
        create(source, tmp_path / "store.zarr")


def test_select_counts_takes_raw_and_drops_it() -> None:
    adata = dataset(extras=True, raw=True)
    raw_x, raw_ids = counts(adata)
    selected = census2_dataset_writer.select_counts(adata)
    x: Any = selected.X
    assert selected.raw is None
    assert np.array_equal(x.toarray(), raw_x)
    assert list(selected.var.index) == raw_ids
    # These index the genes of the normalized X, not of raw.X. anndata 0.13
    # keeps X in layers[None].
    assert [k for k in selected.layers if k is not None] == []
    assert list(selected.varm) == []
    assert list(selected.obsm) == ["X_pca"]


def test_select_counts_keeps_a_dataset_without_raw() -> None:
    adata = dataset(raw=False)
    assert census2_dataset_writer.select_counts(adata) is adata


def test_project_genes_refuses_a_dataset_with_raw(refdata: Path) -> None:
    with pytest.raises(ValueError, match="select_counts"):
        census2_dataset_writer.project_genes(dataset(raw=True), refdata=refdata)


def test_default_references_pin_human_and_mouse() -> None:
    references = census2_dataset_writer.genes.REFERENCES
    assert set(references) == {"NCBITaxon:9606", "NCBITaxon:10090"}
    for spec in references.values():
        assert census2_dataset_writer.genes.CURATION_TAG in spec["url"]
        assert spec["url"].endswith(spec["file"])


def test_consolidated_metadata_is_present(tmp_path: Path) -> None:
    dest, _ = written(tmp_path)
    assert zarr.open_consolidated(dest, mode="r") is not None


# --- the summary record -----------------------------------------------------


def test_summary_record_is_in_the_root_attributes(tmp_path: Path) -> None:
    dest, result = written(tmp_path)
    expected = {
        "version": census2_dataset_writer.SUMMARY_VERSION,
        **IDS,
        "gene_reference_version": result["gene_reference_version"],
    }
    assert census2_dataset_writer.read_summary(dest) == expected
    root = json.loads((dest / "zarr.json").read_text())
    assert root["attributes"]["cellxgene-census2"]["summary"] == expected
    # anndata's own attributes stay beside the record.
    assert root["attributes"]["encoding-type"] == "anndata"


def test_summary_record_keeps_the_consolidated_metadata(tmp_path: Path) -> None:
    """The record rewrites the root zarr.json, which must keep every consolidated node."""
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    with h5py.File(source) as f:
        adata, result = build(f, refdata=tmp_path / "refdata")
        assert adata is not None
        summary = census2_dataset_writer.summary_record(result)
        census2_dataset_writer.write(adata, tmp_path / "store.zarr", summary=summary)
        adata.write_zarr(tmp_path / "plain.zarr")

    def nodes(path: Path) -> set[str]:
        root = json.loads((path / "zarr.json").read_text())
        return set(root["consolidated_metadata"]["metadata"])

    assert nodes(tmp_path / "store.zarr") == nodes(tmp_path / "plain.zarr")
    assert zarr.open_consolidated(tmp_path / "store.zarr", mode="r") is not None
    assert anndata.read_zarr(tmp_path / "store.zarr").n_obs == adata.n_obs


def test_a_store_without_a_summary_record_reads_as_none(tmp_path: Path) -> None:
    anndata.AnnData(X=np.zeros((2, 2))).write_zarr(tmp_path / "plain.zarr")
    assert census2_dataset_writer.read_summary(tmp_path / "plain.zarr") is None


GOOD_RECORD = {
    "version": 1,
    "dataset_id": "d",
    "dataset_version_id": "v",
    "gene_reference_version": "TEST v1",
}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"version": 2}, "version 2"),
        ({"version": True}, "version True"),
        ({"dataset_id": 7}, "dataset_id is 7"),
        ({"gene_reference_version": ""}, "gene_reference_version is ''"),
        ({"gene_reference_version": None}, "gene_reference_version is None"),
        ({"extra": 1}, "unknown \\['extra'\\]"),
    ],
)
def test_validate_summary_refuses_a_malformed_record(
    change: dict[str, Any], message: str
) -> None:
    with pytest.raises(census2_dataset_writer.SummaryRecordError, match=message):
        census2_dataset_writer.validate_summary({**GOOD_RECORD, **change})


def test_validate_summary_refuses_a_missing_field() -> None:
    record = {k: v for k, v in GOOD_RECORD.items() if k != "dataset_id"}
    with pytest.raises(
        census2_dataset_writer.SummaryRecordError,
        match="missing \\['dataset_id'\\]",
    ):
        census2_dataset_writer.validate_summary(record)


def test_read_summary_refuses_a_malformed_record(tmp_path: Path) -> None:
    dest, _ = written(tmp_path)
    root = zarr.open_group(dest, mode="r+")
    root.update_attributes(
        {"cellxgene-census2": {"summary": {**GOOD_RECORD, "version": 9}}}
    )
    with pytest.raises(census2_dataset_writer.SummaryRecordError, match="version 9"):
        census2_dataset_writer.read_summary(dest)
    # An open root group reads the same way.
    with pytest.raises(census2_dataset_writer.SummaryRecordError, match="version 9"):
        census2_dataset_writer.read_summary(zarr.open_group(dest, mode="r"))


def test_write_refuses_a_malformed_record_and_writes_nothing(tmp_path: Path) -> None:
    write: Any = census2_dataset_writer.write
    bad = {**GOOD_RECORD, "dataset_id": ""}
    with pytest.raises(census2_dataset_writer.SummaryRecordError, match="dataset_id"):
        write(anndata.AnnData(X=np.zeros((2, 2))), tmp_path / "store.zarr", summary=bad)
    assert not (tmp_path / "store.zarr").exists()


def test_write_needs_a_summary_record(tmp_path: Path) -> None:
    write: Any = census2_dataset_writer.write
    with pytest.raises(TypeError, match="summary"):
        write(anndata.AnnData(X=np.zeros((2, 2))), tmp_path / "store.zarr")


def test_a_rejected_dataset_has_no_summary_record() -> None:
    rejected: census2_dataset_writer.Result = {
        "dataset_id": "d",
        "dataset_version_id": "v",
        "admitted": False,
        "reason": "no cells pass the cell filters: assay (EFO:0030027)",
        "slots": [],
        "dropped_cells": {},
        "dropped_obs_columns": [],
        "dropped_var_features": [],
        "gene_reference_version": None,
    }
    with pytest.raises(ValueError, match="not admitted"):
        census2_dataset_writer.summary_record(rejected)


# --- slot policy ----------------------------------------------------------


def test_census_slot_policy_drops_extras(tmp_path: Path) -> None:
    dest, result = written(tmp_path, extras=True)
    store: Any = zarr.open_consolidated(dest, mode="r")

    assert result["slots"] == ["obs", "var", "X", "uns[2 keys]"]
    assert set(store["uns"]) == set(census2_dataset_writer.DEFAULTS["uns_keys"])
    for slot in census2_dataset_writer.OPTIONAL_SLOTS:
        assert slot not in store or len(list(store[slot])) == 0


def test_uns_keys_is_configurable(tmp_path: Path) -> None:
    """The carried uns keys are policy, not a fixed set in the code.

    The organism key stays, because the gene projection reads it.
    """
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset().write_h5ad(source)
    keys = ["organism_ontology_term_id", "title"]
    create(
        source,
        dest,
        config={"all_slots": False, "uns_keys": keys},
        refdata=tmp_path / "refdata",
    )

    store: Any = zarr.open_consolidated(dest, mode="r")
    assert set(store["uns"]) == set(keys)


def test_unwanted_uns_keys_are_never_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A spatial dataset holds a large image under uns; the policy drops it, so
    reading it would be paid for and thrown away."""
    source = tmp_path / "source.h5ad"
    adata = dataset()
    adata.uns["spatial"] = {"image": np.zeros((64, 64, 3), dtype="uint8")}
    adata.write_h5ad(source)

    seen: list[str] = []

    def spy(elem: Any, *args: Any, **kwargs: Any) -> Any:
        seen.append(getattr(elem, "name", "?"))
        return read_elem(elem, *args, **kwargs)

    # By name: read_elem is imported by the module, not exported from it.
    monkeypatch.setattr("census2_dataset_writer.read_elem", spy)
    with h5py.File(source) as f:
        built, _ = build(f, refdata=tmp_path / "refdata")

    assert built is not None
    assert "spatial" not in built.uns
    # Reading the group reads everything under it, so the group itself must
    # never be read: only the keys the policy keeps.
    assert "/uns" not in seen, seen
    assert "/uns/schema_version" in seen, seen


def test_all_slots_carries_the_cell_axis_slots(tmp_path: Path) -> None:
    """The gene projection drops the slots that index the source genes."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset(extras=True).write_h5ad(source)
    result = create(
        source, dest, config={"all_slots": True}, refdata=tmp_path / "refdata"
    )

    store: Any = zarr.open_consolidated(dest, mode="r")
    assert "obsm/X_pca" in result["slots"]
    assert "varm/gene_stuff" not in result["slots"]
    assert "layers/counts" not in result["slots"]
    # The full uns, so the key the Census set drops survives here.
    assert "title" in set(store["uns"])


def test_slots_report_what_harmonize_left(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The list describes the written object, not the one build assembled."""

    def rename_and_drop(
        adata: anndata.AnnData, config: Any = None, refdata: Any = None
    ) -> anndata.AnnData:
        assert adata.X is not None
        x: Any = adata.X  # the getter's union is wider than layers accepts
        adata.layers["harmonized"] = x
        del adata.raw
        return adata

    monkeypatch.setattr(census2_dataset_writer, "harmonize", rename_and_drop)
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)

    with h5py.File(source) as f:
        adata, result = build(f)

    assert adata is not None
    assert "layers/harmonized" in result["slots"]
    assert "raw" not in result["slots"]


# --- admission ------------------------------------------------------------


def test_not_admitted_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A rejection is a normal outcome: no store, a reason, and no exception."""
    monkeypatch.setattr(
        census2_dataset_writer,
        "admit",
        lambda adata, config=None, refdata=None: "no thanks",
    )
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset().write_h5ad(source)

    result = create(source, dest)

    assert result == {
        **IDS,
        "admitted": False,
        "reason": "no thanks",
        "slots": [],
        "dropped_cells": {},
        "dropped_obs_columns": [],
        "dropped_var_features": [],
        "gene_reference_version": None,
    }
    assert not dest.exists()


def test_an_organism_without_a_reference_is_rejected(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = dataset()
    adata.uns["organism_ontology_term_id"] = "NCBITaxon:7955"
    adata.write_h5ad(source)

    result = create(source, dest, refdata=tmp_path / "refdata")

    assert result["admitted"] is False
    assert "NCBITaxon:7955" in str(result["reason"])
    assert not dest.exists()


# --- the obs projection ---------------------------------------------------

# Both names are taken from the corpus: a cell2location factor on a Visium
# dataset, and a clinical unit on a 10x one. The second holds three slashes.
SLASH_COLS = ["T/NK_cycling", "eGFR_(ml/min/1.73m2)"]


def with_obs_columns(adata: anndata.AnnData, *names: str) -> anndata.AnnData:
    for i, name in enumerate(names):
        adata.obs[name] = np.full(adata.n_obs, float(i), dtype="float32")
    return adata


def write_source(adata: anndata.AnnData, path: Path) -> None:
    """Write a fixture h5ad that holds a slash in an obs column name.

    anndata 0.12 added `disallow_forward_slash_in_h5ad`, on by default, so
    anndata refuses to write such a name even though HDF5 permits it. The
    corpus datasets that carry one predate the setting. Turn it off to build
    the fixture; the reader never needs it.
    """
    with anndata.settings.override(disallow_forward_slash_in_h5ad=False):
        adata.write_h5ad(path)


def test_project_obs_drops_the_author_columns() -> None:
    """Names with a `/` go with every other author column."""
    adata = with_obs_columns(dataset(), "leiden", *SLASH_COLS)
    kept = list(census2_dataset_writer.project_obs(adata).obs.columns)
    assert kept == COPIED


def test_harmonize_projects_obs_and_genes(refdata: Path) -> None:
    """harmonize is the seam; project_obs, add_tissue_general, select_counts,
    and project_genes are what it does."""
    adata = with_obs_columns(dataset(), *SLASH_COLS)
    expected = projected(adata)
    harmonized = census2_dataset_writer.harmonize(adata, refdata=refdata)
    assert list(harmonized.obs.columns) == OBS_NAMES[1:]
    assert set(harmonized.obs["tissue_general_ontology_term_id"]) == {"UBERON:0002048"}
    assert list(harmonized.var.index) == REF_IDS
    assert harmonized.raw is None
    x: Any = harmonized.X
    assert np.array_equal(x.toarray(), expected)


def test_derived_obs_columns_take_their_types_from_the_list(
    refdata: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`OBS_COLUMNS` is the one source of the type of a column that the writer adds."""
    col_type = census2_dataset_writer.ColType
    types = census2_dataset_writer._OBS_TYPES
    assert types == dict(census2_dataset_writer.OBS_COLUMNS)
    monkeypatch.setitem(types, "nnz", col_type.FLOAT64)
    monkeypatch.setitem(types, "n_measured_vars", col_type.FLOAT64)
    obs = census2_dataset_writer.harmonize(dataset(), refdata=refdata).obs
    assert obs["nnz"].dtype == np.float64
    assert obs["n_measured_vars"].dtype == np.float64


def test_author_columns_are_dropped_and_reported(tmp_path: Path) -> None:
    """A name with a `/` would fail the Zarr write. It is not stored."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    write_source(with_obs_columns(dataset(), "leiden", *SLASH_COLS), source)

    result = create(source, dest, refdata=tmp_path / "refdata")

    assert result["admitted"] is True
    assert result["dropped_obs_columns"] == ["leiden", *SLASH_COLS]  # source order
    obs: Any = read_elem(zarr.open_consolidated(str(dest))["obs"])
    assert list(obs.columns) == OBS_NAMES


def test_dropped_obs_columns_is_empty_when_nothing_is_dropped(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    with h5py.File(source) as f:
        _, result = build(f, refdata=tmp_path / "refdata")
    assert result["dropped_obs_columns"] == []
    assert result["dropped_var_features"] == []


def test_a_rejected_dataset_reports_no_dropped_columns(tmp_path: Path) -> None:
    """A rejection short-circuits before harmonize, so there is nothing to drop."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    write_source(with_assay(with_obs_columns(dataset(), *SLASH_COLS), OFF_LIST), source)

    result = create(source, dest)

    assert result["admitted"] is False
    assert result["dropped_obs_columns"] == []


# --- the cell filters ----------------------------------------------------

ON_LIST = "EFO:0009922"  # 10x 3' v3
OFF_LIST = "EFO:0030027"  # snmC-Seq2, a DNA methylation assay


def with_assay(adata: anndata.AnnData, *terms: str) -> anndata.AnnData:
    """Give each cell an assay term, cycling through `terms`."""
    n = adata.n_obs
    adata.obs["assay_ontology_term_id"] = pd.Categorical(
        [terms[i % len(terms)] for i in range(n)]
    )
    return adata


def test_off_list_assay_is_rejected(tmp_path: Path) -> None:
    """The assay filter keeps dense methylation matrices out of the workflow. The
    reason names the filter and the assays, and holds no counts."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    with_assay(dataset(), OFF_LIST).write_h5ad(source)

    result = create(source, dest)

    assert result["admitted"] is False
    assert result["reason"] == f"no cells pass the cell filters: assay ({OFF_LIST})"
    assert result["dropped_cells"]["assay"] == 40
    assert not dest.exists()


def test_one_on_list_cell_admits_the_dataset(tmp_path: Path) -> None:
    """One cell admits the dataset, and the store keeps only the on-list cells,
    as Census 1 does."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    with_assay(dataset(30), ON_LIST, OFF_LIST, OFF_LIST).write_h5ad(source)

    result = create(source, dest, refdata=tmp_path / "refdata")

    assert result["admitted"] is True
    assert result["dropped_cells"]["assay"] == 20
    obs: Any = read_elem(zarr.open_consolidated(str(dest))["obs"])
    assert set(obs["assay_ontology_term_id"]) == {ON_LIST}


def test_admit_decides_no_assay(refdata: Path) -> None:
    """`cell_mask` alone decides assays, so `admit` admits an off-list dataset."""
    adata = with_assay(dataset(), OFF_LIST)
    assert census2_dataset_writer.admit(adata, refdata=refdata) is None


def test_empty_allowlist_turns_the_assay_filter_off(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    with_assay(dataset(), OFF_LIST).write_h5ad(source)

    config = census2_dataset_writer.load_config()
    config["assay_allowlist"] = []

    result = create(source, dest, config=config, refdata=tmp_path / "refdata")
    assert result["admitted"] is True
    assert result["dropped_cells"]["assay"] == 0


SPATIAL = "EFO:0022857"  # Visium Spatial Gene Expression


def test_cell_mask_applies_the_census_1_filters() -> None:
    """Each cell counts under the first filter that it fails."""
    obs = pd.DataFrame(
        {
            "tissue_type": pd.Categorical(
                ["tissue", "organoid", "cell culture", "primary cell culture"]
                + ["tissue"] * 4
            ),
            "assay_ontology_term_id": pd.Categorical(
                [ON_LIST, ON_LIST, OFF_LIST, ON_LIST, OFF_LIST]
                + [SPATIAL, SPATIAL, ON_LIST]
            ),
            "is_primary_data": [True] * 5 + [True, False, False],
        }
    )

    keep, dropped = census2_dataset_writer.cell_mask(obs)

    assert keep.tolist() == [True, True, False, False, False, True, False, True]
    assert dropped == {"tissue_type": 2, "assay": 1, "primary_data": 1}


def test_cell_mask_refuses_an_obs_without_a_filter_column() -> None:
    obs = pd.DataFrame({"tissue_type": ["tissue"], "is_primary_data": [True]})
    with pytest.raises(ValueError, match="assay_ontology_term_id"):
        census2_dataset_writer.cell_mask(obs)


@pytest.mark.parametrize("all_slots", [False, True])
def test_the_store_keeps_only_the_cells_that_pass(
    tmp_path: Path, all_slots: bool
) -> None:
    """The subset keeps `obs`, `X`, and the optional slots aligned."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = dataset(40, extras=True)
    culture = np.arange(40) % 4 == 0
    adata.obs["tissue_type"] = pd.Categorical(
        np.where(culture, "primary cell culture", "tissue")
    )
    adata.write_h5ad(source)
    config = census2_dataset_writer.load_config()
    config["all_slots"] = all_slots

    result = create(source, dest, config=config, refdata=tmp_path / "refdata")

    assert result["dropped_cells"] == {"tissue_type": 10, "assay": 0, "primary_data": 0}
    root = zarr.open_consolidated(str(dest))
    obs = stored_obs(dest)
    assert list(obs.index) == list(adata.obs["observation_joinid"][~culture])
    assert list(obs["tissue_type"].cat.categories) == ["tissue"]
    np.testing.assert_array_equal(stored_x(dest).toarray(), projected(adata)[~culture])
    if all_slots:
        obsm: Any = read_elem(root["obsm"])
        pca = obsm["X_pca"][source_positions(dest)]
        np.testing.assert_array_equal(pca, adata.obsm["X_pca"][~culture])


def test_a_dataset_with_no_cell_left_is_rejected(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = dataset(12)
    adata.obs["tissue_type"] = pd.Categorical(["cell culture"] * 12)
    adata.write_h5ad(source)

    result = create(source, dest, refdata=tmp_path / "refdata")

    assert result["admitted"] is False
    assert result["reason"] == "no cells pass the cell filters: tissue_type"
    assert result["dropped_cells"] == {"tissue_type": 12, "assay": 0, "primary_data": 0}
    assert not dest.exists()


# --- tissue_general --------------------------------------------------------


def test_tissue_general_rolls_up_as_census_1_does() -> None:
    assert census2_dataset_writer.tissues.tissue_general(
        ["UBERON:0008952", "UBERON:0000966", "UBERON:0002048"]
    ) == {
        "UBERON:0008952": ("UBERON:0002048", "lung"),  # upper lobe of left lung
        "UBERON:0000966": ("UBERON:0000970", "eye"),  # retina
        "UBERON:0002048": ("UBERON:0002048", "lung"),
    }


def test_tissue_general_refuses_a_term_outside_the_ontology() -> None:
    with pytest.raises(ValueError, match="UBERON:9999999"):
        census2_dataset_writer.tissues.tissue_general(["UBERON:9999999"])


def test_the_store_holds_tissue_general(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = dataset(20)
    retina = np.arange(20) % 2 == 0
    adata.obs["tissue_ontology_term_id"] = pd.Categorical(
        np.where(retina, "UBERON:0000966", "UBERON:0002048")
    )
    adata.write_h5ad(source)

    create(source, dest, refdata=tmp_path / "refdata")

    obs = stored_obs(dest)
    pair = ["tissue_general", "tissue_general_ontology_term_id"]
    assert list(obs.columns[-7:-5]) == pair
    assert list(obs["tissue_general"]) == list(np.where(retina, "eye", "lung"))
    assert list(obs["tissue_general"].cat.categories) == ["eye", "lung"]


# --- the statistics of the counts --------------------------------------------


def test_row_stats_follow_census_1() -> None:
    """Explicit zeros do not count, and a row with fewer than two values has a
    variance of 0, as in Census 1."""
    rows = [[0, 0, 0, 0], [5, 0, 0, 0], [1, 2, 0, 6], [3, 3, 0, 1]]
    x = sp.csr_matrix(np.array(rows, dtype=np.float32))
    x[1, 1] = 0  # an explicit zero
    assert x.nnz == 8

    stats = census2_dataset_writer._row_stats(x)

    raw_sum, nnz, mean, variance = stats.T
    assert raw_sum.tolist() == [0, 5, 9, 7]
    assert nnz.tolist() == [0, 1, 3, 3]
    assert mean.tolist() == [0, 5, 3, 7 / 3]
    np.testing.assert_allclose(
        variance, [0, 0, np.var([1, 2, 6], ddof=1), np.var([3, 3, 1], ddof=1)]
    )


def test_row_stats_merge_duplicates_and_keep_precision() -> None:
    """A duplicate entry adds to its gene, and counts that float32 cannot hold
    keep their precision."""
    duplicates = sp.csr_matrix(
        (np.array([1, 2, 3], dtype=np.float32), np.array([0, 0, 1]), np.array([0, 3])),
        shape=(1, 2),
    )
    _, nnz, mean, variance = census2_dataset_writer._row_stats(duplicates)[0]
    assert (nnz, mean, variance) == (2, 3, 0)

    wide = sp.csr_matrix(np.array([[16777216, 16777217]], dtype=np.float64))
    assert census2_dataset_writer._row_stats(wide)[0, 3] == 0.5


def test_the_store_holds_the_count_statistics(tmp_path: Path) -> None:
    dest, _ = written(tmp_path, raw=True)
    source: Any = anndata.read_h5ad(tmp_path / "source.h5ad")
    obs = stored_obs(dest)
    x = projected(source)

    np.testing.assert_array_equal(obs["raw_sum"], x.sum(axis=1, dtype=np.float64))
    np.testing.assert_array_equal(obs["nnz"], np.count_nonzero(x, axis=1))
    assert set(obs["n_measured_vars"]) == {source.raw.n_vars}


# --- the per-gene nnz ----------------------------------------------------------


def test_gene_nnz_counts_the_cells_with_a_nonzero_count(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An explicit zero does not count, and duplicate entries are one value."""
    source = dataset(n_obs=4, raw=False)
    # Row 0 holds gene 0 two times and an explicit zero. The two entries of
    # gene 0 in row 3 add up to zero. Row 2 is empty.
    data = np.array([1, 2, 0, 5, 0, 0, 0, 4], dtype=np.float32)
    indices = np.array([0, 0, 1, 1, 2, 0, 0, 3], dtype=np.int32)
    indptr = np.array([0, 3, 5, 5, 8], dtype=np.int32)
    source.X = sp.csr_matrix((data, indices, indptr), shape=(4, source.n_vars))
    source.write_h5ad(tmp_path / "source.h5ad")
    with h5py.File(tmp_path / "source.h5ad") as f:
        # The file holds the duplicates and the explicit zeros.
        assert values(f["X/data"]).tolist() == data.tolist()
        assert values(f["X/indices"]).tolist() == indices.tolist()
    dest = tmp_path / "store.zarr"
    create(tmp_path / "source.h5ad", dest, refdata=tmp_path / "refdata")
    stored = stored_x(dest)
    # The store holds one value for each duplicate pair, and the explicit zeros.
    assert stored.nnz == 6
    assert (stored.data == 0).sum() == 3

    nnz = census2_dataset_writer.gene_nnz(dest)

    want = np.zeros(len(REF_IDS), dtype=np.int64)
    for gene, cells in {0: 1, 1: 1, 3: 1}.items():
        want[REF_IDS.index(f"ENSG{gene:05d}")] = cells
    assert nnz.dtype == np.int64
    assert nnz.tolist() == want.tolist()
    obs: Any = read_elem(zarr.open_consolidated(dest, mode="r")["obs"])
    assert nnz.sum() == obs["nnz"].sum() == 3
    # A slice of one stored value gives the same counts.
    monkeypatch.setattr(census2_dataset_writer, "BLOCK_BYTES", 1)
    assert census2_dataset_writer.gene_nnz(dest).tolist() == want.tolist()


def test_gene_nnz_name_holds_the_version() -> None:
    name = census2_dataset_writer.gene_nnz_name("version-1")
    assert name == f"version-1.gene_nnz.v{census2_dataset_writer.GENE_NNZ_VERSION}.npy"


def test_default_allowlist_holds_rna_and_spatial() -> None:
    """The default is Census 1's two lists, merged."""
    allowlist = set(census2_dataset_writer.DEFAULTS["assay_allowlist"])
    assert ON_LIST in allowlist
    assert OFF_LIST not in allowlist
    assert "EFO:0022857" in allowlist  # Visium, from ALLOWED_SPATIAL_ASSAYS
    assert allowlist == set(census2_dataset_writer.assays.DEFAULT_ALLOWLIST)


# --- the write thread bound -----------------------------------------------


def test_threads_bounds_the_write_and_restores_the_setting(tmp_path: Path) -> None:
    """dask counts the host's CPUs unless told otherwise, and a container with
    a CPU share sets no cgroup quota for it to read."""
    import dask

    before = dask.config.get("num_workers", None)
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset().write_h5ad(source)

    result = create(source, dest, threads=2, refdata=tmp_path / "refdata")
    assert result["admitted"] is True
    assert dask.config.get("num_workers", None) == before


def test_a_failed_call_restores_the_thread_setting(tmp_path: Path) -> None:
    """The bound applies when its block starts, so a call that fails before the
    block leaves the setting as it was."""
    import dask

    before = dask.config.get("num_workers", None)
    with pytest.raises(FileNotFoundError):
        create(tmp_path / "missing.h5ad", tmp_path / "store.zarr", threads=2)
    with pytest.raises(census2_dataset_writer.SummaryRecordError):
        census2_dataset_writer.write(
            dataset(), tmp_path / "store.zarr", summary=cast(Any, {}), threads=2
        )
    assert dask.config.get("num_workers", None) == before


# --- the memory contract --------------------------------------------------


def test_build_leaves_the_matrix_lazy(tmp_path: Path) -> None:
    """`build` must not materialize X. A large dataset does not fit in memory."""
    import dask.array as da

    source = tmp_path / "source.h5ad"
    dataset(400, 20).write_h5ad(source)

    with h5py.File(source) as f:
        adata, _ = build(f, refdata=tmp_path / "refdata")
        assert adata is not None
        # The projected X too: blocked by rows, whole reference rows per block.
        assert isinstance(adata.X, da.Array), type(adata.X)
        assert adata.X.chunks[1] == (len(REF_IDS),)


@pytest.mark.parametrize(("n_ref", "dtype"), [(24, "uint8"), (70_000, "uint32")])
def test_indices_take_the_smallest_unsigned_type(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, n_ref: int, dtype: str
) -> None:
    """`X/indices` follows the gene count of the reference, in every row block."""
    ref_ids = [f"ENSG{j:05d}" for j in reversed(range(n_ref))]
    rows = "".join(f"{g},name{g},1,100,protein_coding\n" for g in ref_ids)
    data = gzip.compress(rows.encode())
    (tmp_path / "refdata" / "genes_wide.csv.gz").write_bytes(data)
    spec = {
        "file": "genes_wide.csv.gz",
        "version": "TEST wide",
        "sha256": hashlib.sha256(data).hexdigest(),
        "url": "https://example.invalid/genes_wide.csv.gz",
    }
    monkeypatch.setitem(
        census2_dataset_writer.DEFAULTS, "gene_references", {TAXON: spec}
    )
    # A small block size gives several row blocks, so anndata appends to the array.
    monkeypatch.setattr(census2_dataset_writer, "BLOCK_BYTES", 256)

    source = tmp_path / "source.h5ad"
    adata = dataset(400, 20)
    adata.write_h5ad(source)
    with h5py.File(source) as f:
        lazy, _ = build(f, refdata=tmp_path / "refdata")
        assert lazy is not None
        x_lazy: Any = lazy.X
        assert len(x_lazy.chunks[0]) > 1
    dest = tmp_path / "store.zarr"
    create(source, dest, refdata=tmp_path / "refdata")

    indices: Any = zarr.open_consolidated(dest, mode="r")["X/indices"]
    assert indices.dtype == np.dtype(dtype)
    # The fixture's gene j is at reference position n_ref - 1 - j.
    x = stored_x(dest)
    assert x.shape == (400, n_ref)
    expected, _ = counts(adata)
    assert np.array_equal(x[:, n_ref - 20 :].toarray()[:, ::-1], expected)
    assert x[:, : n_ref - 20].nnz == 0


def test_one_thread_at_a_time_writes(tmp_path: Path) -> None:
    """`write` changes a process-wide anndata setting, so a second write waits."""
    import threading

    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    dest = tmp_path / "store.zarr"
    writer = threading.Thread(
        target=create, args=(source, dest), kwargs={"refdata": tmp_path / "refdata"}
    )
    with census2_dataset_writer._WRITE_LOCK:
        writer.start()
        writer.join(timeout=1)
        assert writer.is_alive()
    writer.join(timeout=60)
    assert not writer.is_alive()
    assert census2_dataset_writer.read_summary(dest) is not None


def test_row_chunk_is_bounded_by_the_row_count(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dataset(40, 12).write_h5ad(source)
    with h5py.File(source) as f:
        assert census2_dataset_writer.row_chunk(f["X"], 40) == 40


# --- provenance -----------------------------------------------------------


def test_provenance_reports_the_code_that_wrote_a_store() -> None:
    p = census2_dataset_writer.provenance()
    assert p["recipe"] == census2_dataset_writer.RECIPE
    assert p["zarr_format"] == census2_dataset_writer.ZARR_FORMAT
    # Reported from the installed distributions.
    assert p["census2_dataset_writer_version"] == version("census2-dataset-writer")
    assert p["anndata_version"] == version("anndata")
    assert p["zarr_version"] == version("zarr")
    assert p["cellxgene_ontology_guide_version"] == version("cellxgene-ontology-guide")


def test_provenance_follows_the_slot_policy() -> None:
    assert census2_dataset_writer.provenance()["slot_policy"] == "census"
    assert (
        census2_dataset_writer.provenance({"all_slots": True})["slot_policy"] == "all"
    )


# --- destinations ---------------------------------------------------------


def test_is_remote_covers_every_scheme() -> None:
    for scheme in census2_dataset_writer.REMOTE_SCHEMES:
        assert census2_dataset_writer.is_remote(f"{scheme}bucket/key")
    assert not census2_dataset_writer.is_remote("/tmp/local.zarr")
    assert not census2_dataset_writer.is_remote(Path("/tmp/local.zarr"))
    assert not census2_dataset_writer.is_remote(None)


def test_as_store_passes_a_local_path_through(tmp_path: Path) -> None:
    assert census2_dataset_writer.as_store(tmp_path) is tmp_path


def test_as_store_adapts_a_remote_url() -> None:
    """A bare s3:// string would make zarr fall back to fsspec and fail."""
    pytest.importorskip("obstore")
    store = census2_dataset_writer.as_store("s3://bucket/prefix.zarr")
    assert isinstance(store, zarr.storage.ObjectStore)


# --- the dataset_id column ------------------------------------------------------


def test_store_obs_names_its_dataset(tmp_path: Path) -> None:
    dest, _ = written(tmp_path)
    obs = cast("pd.DataFrame", read_elem(zarr.open_consolidated(dest, mode="r")["obs"]))
    assert obs.columns[0] == "dataset_id"
    assert isinstance(obs["dataset_id"].dtype, pd.CategoricalDtype)
    assert list(obs["dataset_id"].cat.categories) == [IDS["dataset_id"]]
    assert (obs["dataset_id"] == IDS["dataset_id"]).all()


def test_a_source_dataset_id_column_fails_the_build(tmp_path: Path) -> None:
    """The name belongs to the store, so the writer refuses to guess."""
    source = tmp_path / "source.h5ad"
    adata = dataset()
    adata.obs["dataset_id"] = "curator-label"
    adata.write_h5ad(source)
    with pytest.raises(
        ValueError, match="unexpected dataset_id column in the source obs"
    ):
        create(source, tmp_path / "store.zarr", refdata=tmp_path / "refdata")
    assert not (tmp_path / "store.zarr").exists()


def test_add_dataset_id_refuses_an_existing_column() -> None:
    adata = anndata.AnnData(
        X=np.zeros((2, 2)), obs=pd.DataFrame({"dataset_id": ["a", "b"]})
    )
    with pytest.raises(ValueError, match="already has a dataset_id column"):
        census2_dataset_writer.add_dataset_id(adata, "d")


def test_build_returns_the_object_that_the_store_holds(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dataset().write_h5ad(source)
    with h5py.File(source) as f:
        adata, result = build(f, refdata=tmp_path / "refdata")
    assert adata is not None
    obs = cast("pd.DataFrame", adata.obs)
    assert obs.columns[0] == "dataset_id"
    assert set(obs["dataset_id"]) == {IDS["dataset_id"]}
    assert (result["dataset_id"], result["dataset_version_id"]) == (
        IDS["dataset_id"],
        IDS["dataset_version_id"],
    )


def test_write_refuses_obs_for_another_dataset(tmp_path: Path) -> None:
    adata = anndata.AnnData(
        X=np.zeros((2, 2)), obs=pd.DataFrame({"dataset_id": ["other", "other"]})
    )
    write: Any = census2_dataset_writer.write
    with pytest.raises(ValueError, match="must hold only the summary record's d"):
        write(adata, tmp_path / "store.zarr", summary=dict(GOOD_RECORD))
    assert not (tmp_path / "store.zarr").exists()


# --- the cell order -------------------------------------------------------------

ORDER_COLUMNS = {
    "cell_type_ontology_term_id": ["CL:0000236", "CL:0000624", "CL:0000084"],
    "tissue_ontology_term_id": ["UBERON:0002048", "UBERON:0000966"],
    "assay_ontology_term_id": ["EFO:0009922", "EFO:0009899"],
    "disease_ontology_term_id": ["PATO:0000461", "MONDO:0005011"],
    "donor_id": ["d2", "d10", "d1"],
}


def unordered_dataset(n_obs: int, **kwargs: Any) -> anndata.AnnData:
    """A dataset whose cells differ in each column of the cell order, with ties.

    The cell type labels sort in the opposite order of the term ids. A quarter
    of the cells are cell culture, and the cell filters drop them.
    """
    adata = dataset(n_obs, **kwargs)
    rng = np.random.default_rng(1)
    for name, terms in ORDER_COLUMNS.items():
        adata.obs[name] = pd.Categorical(rng.choice(terms, n_obs))
    labels = {"CL:0000084": "c", "CL:0000236": "b", "CL:0000624": "a"}
    adata.obs["cell_type"] = pd.Categorical(
        adata.obs["cell_type_ontology_term_id"].astype(str).map(labels)
    )
    adata.obs["tissue_type"] = pd.Categorical(
        np.where(np.arange(n_obs) % 4 == 0, "primary cell culture", "tissue")
    )
    return adata


def expected_order(obs: pd.DataFrame) -> np.ndarray[Any, Any]:
    """The source position of each kept cell, in the order that a store holds.

    A stable sort of the column values as strings, apart from the writer's code.
    """
    kept = obs[obs["tissue_type"].astype(str) == "tissue"]
    names = list(ORDER_COLUMNS)
    by_value = kept[names].astype(str).sort_values(names, kind="stable")
    return np.asarray(obs.index.get_indexer(by_value.index))


@pytest.mark.parametrize("dense", [False, True])
def test_the_store_holds_its_cells_in_cell_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, dense: bool
) -> None:
    """Design 1.4: cell type, tissue, assay, disease, donor, then source position."""
    # A small block size gives several source blocks and several output blocks.
    monkeypatch.setattr(census2_dataset_writer, "BLOCK_BYTES", 256)
    blocks: list[int] = []
    sorted_block = census2_dataset_writer._sorted_block

    def counted(scratch: Path, j: int, *args: Any) -> sp.csr_matrix:
        blocks.append(j)
        return sorted_block(scratch, j, *args)

    monkeypatch.setattr(census2_dataset_writer, "_sorted_block", counted)
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    adata = unordered_dataset(400, n_var=20, dense=dense, extras=True)
    adata.write_h5ad(source)
    order = expected_order(cast("pd.DataFrame", adata.obs))
    assert len(order) == 300
    assert not np.array_equal(order, np.sort(order))

    create(
        source,
        dest,
        config={"all_slots": True},
        refdata=tmp_path / "refdata",
        scratch=scratch,
    )

    root: Any = zarr.open_consolidated(dest, mode="r")
    obs: Any = read_elem(root["obs"])
    assert list(obs.index) == [f"j{i}" for i in order]
    # The ids give the order, and the labels do not.
    cell_types = list(obs["cell_type_ontology_term_id"].astype(str))
    assert cell_types == sorted(cell_types)
    assert list(obs["cell_type"].astype(str)) != sorted(obs["cell_type"].astype(str))
    # X and the other slots of a cell move with it.
    x: Any = read_elem(root["X"])
    np.testing.assert_array_equal(x.toarray(), projected(adata)[order])
    np.testing.assert_array_equal(obs["nnz"], np.count_nonzero(x.toarray(), axis=1))
    obsm: Any = read_elem(root["obsm"])
    np.testing.assert_array_equal(obsm["X_pca"], adata.obsm["X_pca"][order])
    # The sort went through several output blocks, and it deleted its files.
    assert len(set(blocks)) > 1
    assert list(scratch.iterdir()) == []


def test_cells_that_are_equal_in_the_order_columns_keep_the_source_order() -> None:
    obs = cxg_obs(6, np.random.default_rng(0))
    obs["cell_type_ontology_term_id"] = pd.Categorical(
        ["CL:2", "CL:10", "CL:2", "CL:10", "CL:2", "CL:10"]
    )
    obs["donor_id"] = ["d1", "d1", "d1", "d0", "d1", "d1"]
    # "CL:10" sorts before "CL:2" as a string, and donor d0 is first in its cell type.
    assert census2_dataset_writer.cell_order(obs).tolist() == [3, 1, 5, 0, 2, 4]


def test_an_output_block_is_bounded_in_values_and_in_rows() -> None:
    edges = census2_dataset_writer._block_edges
    # 20 rows hold 1 value and 5 rows hold 4, so each block reaches the mean of 10 values.
    values = np.array([1] * 20 + [4] * 5, dtype=np.int64)
    assert edges(values, 4, 100).tolist() == [0, 10, 20, 23, 25]
    # The row bound ends a block that the values do not fill.
    assert edges(values, 4, 6).tolist() == [0, 6, 12, 18, 22, 25]
    # Every value of this source is an explicit zero, so the rows alone bound a block.
    assert edges(np.zeros(25, dtype=np.int64), 4, 10).tolist() == [0, 10, 20, 25]


def test_a_block_of_the_sorted_write_holds_the_values_of_one_source_block(
    tmp_path: Path,
) -> None:
    """Explicit zeros do not count in `nnz`, and the sort still bounds a block."""
    n_genes = 50
    source_blocks = []
    for _ in range(6):
        # Two rows hold 40 explicit zeros each, and eight rows hold one count each.
        data = np.r_[np.zeros(80), np.ones(8)].astype(np.float32)
        indices = np.r_[np.tile(np.arange(40), 2), np.arange(8)]
        indptr = np.r_[0, 40, 80, 80 + np.arange(1, 9)]
        source_blocks.append(
            sp.csr_matrix((data, indices, indptr), shape=(10, n_genes))
        )
    lazy: Any = da
    x = lazy.concatenate(
        [
            lazy.from_delayed(
                delayed(lambda block=block: block)(),
                shape=block.shape,
                dtype=block.dtype,
                meta=sp.csr_matrix((0, 0), dtype=block.dtype),
            )
            for block in source_blocks
        ],
        axis=0,
    )
    whole = sp.vstack(source_blocks).tocsr()
    stored = np.diff(whole.indptr)
    obs = pd.DataFrame(
        {"nnz": np.where(stored == 40, 0, 1)}, index=[f"j{i}" for i in range(60)]
    )
    adata = anndata.AnnData(X=x, obs=obs)
    # The rows of explicit zeros come first, so they meet in the first blocks.
    order = np.argsort(stored != 40, kind="stable")

    result = census2_dataset_writer._sort_cells(adata, order, tmp_path)

    out: Any = result.X
    blocks = [sp.csr_matrix(out.blocks[i].compute()) for i in range(out.numblocks[0])]
    # A source block stores 88 values, and the twelve rows of zeros store 480 together.
    assert max(int(block.indptr[-1]) for block in blocks) <= 88
    got = sp.vstack(blocks).tocsr()
    expected = whole[order]
    np.testing.assert_array_equal(got.indptr, expected.indptr)
    np.testing.assert_array_equal(got.indices, expected.indices)
    np.testing.assert_array_equal(got.data, expected.data)
    assert list(result.obs_names) == [f"j{i}" for i in order]


def test_a_null_sorts_after_every_value() -> None:
    obs = cxg_obs(4, np.random.default_rng(0))
    obs["cell_type_ontology_term_id"] = pd.Categorical(["CL:2", None, "CL:1", None])
    assert census2_dataset_writer.cell_order(obs).tolist()[:2] == [2, 0]
    for name in census2_dataset_writer.CELL_ORDER:
        obs[name] = pd.Categorical([None] * 4)
    assert census2_dataset_writer.cell_order(obs).tolist() == [0, 1, 2, 3]


def test_a_dataset_in_cell_order_needs_no_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def spill(*args: Any) -> None:
        raise AssertionError("the cells are in order, so no row moves")

    monkeypatch.setattr(census2_dataset_writer, "_spill_rows", spill)
    source = tmp_path / "source.h5ad"
    adata = dataset()
    for name in census2_dataset_writer.CELL_ORDER:
        adata.obs[name] = pd.Categorical([adata.obs[name].iloc[0]] * adata.n_obs)
    adata.write_h5ad(source)
    dest = tmp_path / "store.zarr"
    create(source, dest, refdata=tmp_path / "refdata")
    obs: Any = read_elem(zarr.open_consolidated(dest, mode="r")["obs"])
    assert list(obs.index) == list(adata.obs["observation_joinid"])


def test_write_sorts_a_matrix_in_memory(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = unordered_dataset(40)
    adata.write_h5ad(source)
    with h5py.File(source) as f:
        built, result = build(f, refdata=tmp_path / "refdata")
        assert built is not None
        x: Any = built.X
        built.X = x.compute()
    summary = census2_dataset_writer.summary_record(result)
    census2_dataset_writer.write(built, dest, summary=summary)
    order = expected_order(cast("pd.DataFrame", adata.obs))
    root: Any = zarr.open_consolidated(dest, mode="r")
    obs: Any = read_elem(root["obs"])
    assert list(obs.index) == [f"j{i}" for i in order]
    stored: Any = read_elem(root["X"])
    np.testing.assert_array_equal(stored.toarray(), projected(adata)[order])


def test_write_needs_the_columns_of_the_cell_order(tmp_path: Path) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset().write_h5ad(source)
    with h5py.File(source) as f:
        adata, result = build(f, refdata=tmp_path / "refdata")
        assert adata is not None
        adata.obs = cast("pd.DataFrame", adata.obs).drop(columns="donor_id")
        summary = census2_dataset_writer.summary_record(result)
        with pytest.raises(ValueError, match="donor_id.*of the cell order"):
            census2_dataset_writer.write(adata, dest, summary=summary)
    assert not dest.exists()


# --- the obs schema --------------------------------------------------------------


def test_obs_columns_hold_their_kinds(tmp_path: Path) -> None:
    dest, _ = written(tmp_path)
    obs = cast("pd.DataFrame", read_elem(zarr.open_consolidated(dest, mode="r")["obs"]))
    for name, col_type in census2_dataset_writer.OBS_COLUMNS:
        column = obs[name]
        if col_type is census2_dataset_writer.ColType.CATEGORY:
            assert isinstance(column.dtype, pd.CategoricalDtype), name
            categories = list(column.cat.categories)
            assert categories == sorted(set(column.astype(str))), name
            assert all(isinstance(c, str) for c in categories), name
        elif col_type is census2_dataset_writer.ColType.BOOL:
            assert column.dtype == bool, name
        elif col_type is census2_dataset_writer.ColType.INT64:
            assert column.dtype == np.int64, name
        elif col_type is census2_dataset_writer.ColType.FLOAT64:
            assert column.dtype == np.float64, name
        else:
            raise AssertionError(f"{name} has the unknown type {col_type}")


def test_a_string_source_column_becomes_categorical() -> None:
    adata = dataset()
    obs = cast("pd.DataFrame", adata.obs)
    obs["donor_id"] = obs["donor_id"].astype(str)
    projected_obs = cast("pd.DataFrame", census2_dataset_writer.project_obs(adata).obs)
    assert isinstance(projected_obs["donor_id"].dtype, pd.CategoricalDtype)
    assert list(projected_obs["donor_id"].cat.categories) == ["d1", "d2"]


def test_unused_categories_are_removed() -> None:
    adata = dataset()
    obs = cast("pd.DataFrame", adata.obs)
    obs["sex"] = obs["sex"].cat.add_categories(["male"])
    projected_obs = cast("pd.DataFrame", census2_dataset_writer.project_obs(adata).obs)
    assert list(projected_obs["sex"].cat.categories) == ["female"]


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("missing", "lacks the schema columns \\['tissue_type'\\]"),
        ("null", "obs cell_type holds a null"),
        ("not bool", "obs is_primary_data is (object|str), not boolean"),
        ("duplicate", "obs observation_joinid is not unique"),
    ],
)
def test_project_obs_refuses_a_malformed_source(change: str, message: str) -> None:
    adata = dataset()
    obs = cast("pd.DataFrame", adata.obs)
    if change == "missing":
        adata.obs = obs.drop(columns="tissue_type")
    elif change == "null":
        obs.loc[obs.index[0], "cell_type"] = np.nan
    elif change == "not bool":
        obs["is_primary_data"] = ["yes"] * adata.n_obs
    else:
        obs["observation_joinid"] = ["j0"] * adata.n_obs
    with pytest.raises(ValueError, match=message):
        census2_dataset_writer.project_obs(adata)


def test_a_repeated_cell_key_fails_with_the_values_named(tmp_path: Path) -> None:
    """Design 1.6: the build and a direct write both refuse a repeated
    observation_joinid, and the error names the values."""
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    adata = dataset(12)
    adata.obs["observation_joinid"] = ["j0", "j1", "j1", "j3", "j3", "j3"] + [
        f"k{i}" for i in range(6)
    ]
    adata.write_h5ad(source)
    with pytest.raises(ValueError, match="2 values repeat, such as j1, j3"):
        create(source, dest, refdata=tmp_path / "refdata")
    assert not dest.exists()

    record = dict(GOOD_RECORD, dataset_id="dataset-1")
    census2_dataset_writer.add_dataset_id(adata, "dataset-1")
    obs = cast("pd.DataFrame", adata.obs)
    adata.obs = obs.set_index("observation_joinid")
    with pytest.raises(ValueError, match="such as j1, j3"):
        census2_dataset_writer.write(adata, dest, summary=cast(Any, record))
    assert not dest.exists()


def test_a_write_refuses_a_null_cell_key(tmp_path: Path) -> None:
    """One null is not a repeat, so the check looks for nulls first."""
    dest = tmp_path / "store.zarr"
    adata = dataset(6)
    census2_dataset_writer.add_dataset_id(adata, "dataset-1")
    keys = pd.Index(["j0", "j1", None, "j3", "j4", "j5"], name="observation_joinid")
    obs = cast("pd.DataFrame", adata.obs).drop(columns="observation_joinid")
    adata.obs = obs.set_index(keys)
    record = dict(GOOD_RECORD, dataset_id="dataset-1")
    with pytest.raises(ValueError, match="observation_joinid holds a null"):
        census2_dataset_writer.write(adata, dest, summary=cast(Any, record))
    assert not dest.exists()


def test_the_cell_key_is_the_one_string_array_of_a_cell(tmp_path: Path) -> None:
    """Design 1.6: `observation_joinid` is the index of `obs`, and no column repeats it."""
    dest, _ = written(tmp_path)
    source: Any = anndata.read_h5ad(tmp_path / "source.h5ad")
    obs: Any = zarr.open_consolidated(dest, mode="r")["obs"]
    assert (
        obs.attrs["_index"] == census2_dataset_writer.OBS_INDEX == "observation_joinid"
    )
    assert obs.attrs["column-order"] == OBS_NAMES
    # The store holds one array for each column and one for the index, and no
    # array for the cell names of the source.
    names = sorted(obs.keys())
    assert names == sorted([*OBS_NAMES, "observation_joinid"])
    assert obs["observation_joinid"].attrs["encoding-type"] == "nullable-string-array"
    strings = [
        name
        for name in names
        if obs[name].attrs["encoding-type"].endswith("string-array")
    ]
    assert strings == ["observation_joinid"]

    # anndata reads the store, and the result writes to h5ad.
    store = anndata.read_zarr(dest)
    assert store.obs.index.name == "observation_joinid"
    assert sorted(store.obs_names) == sorted(source.obs["observation_joinid"])
    assert not set(store.obs_names) & set(source.obs_names)
    store.write_h5ad(tmp_path / "store.h5ad")
    back = anndata.read_h5ad(tmp_path / "store.h5ad")
    assert list(back.obs_names) == list(store.obs_names)


@pytest.mark.parametrize("change", ["index name", "column"])
def test_write_needs_the_cell_key_as_the_index(tmp_path: Path, change: str) -> None:
    source = tmp_path / "source.h5ad"
    dest = tmp_path / "store.zarr"
    dataset().write_h5ad(source)
    with h5py.File(source) as f:
        adata, result = build(f, refdata=tmp_path / "refdata")
        assert adata is not None
        obs = cast("pd.DataFrame", adata.obs)
        if change == "index name":
            adata.obs = obs.rename_axis("barcode")
        else:
            adata.obs = obs.assign(observation_joinid=list(obs.index))
        summary = census2_dataset_writer.summary_record(result)
        with pytest.raises(ValueError, match="the index of obs must be observation"):
            census2_dataset_writer.write(adata, dest, summary=summary)
    assert not dest.exists()


def test_the_cell_key_is_not_a_dropped_column(tmp_path: Path) -> None:
    _, result = written(tmp_path)
    assert result["dropped_obs_columns"] == []
    assert "observation_joinid" not in OBS_NAMES


def test_obs_schema_names_are_unique_and_dataset_id_first() -> None:
    assert OBS_NAMES[0] == "dataset_id"
    assert len(set(OBS_NAMES)) == len(OBS_NAMES)
