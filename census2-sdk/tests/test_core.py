"""Tests for the untyped core over the test stores, and for the seams of its layers.

These tests build each selector from the untyped refs of `census2_sdk.A`, and they use
no part of the typed layer. Each capability of the SDK works for such a selector.
"""

import ast
import random
from pathlib import Path
from typing import Any, cast

import narwhals as nw
import pandas as pd
import pytest
import zarr
from anndata.io import read_elem
from test_sdk import (
    STORES,
    corpus,
    log_reads,
    make_store,
    one_store_catalog,
    read_arrays,
)

import census2_sdk
from census2_sdk import A, obs_read
from census2_sdk.selectors import Selector, SelectorLike, Truth
from census2_sdk.store_format import MULTIVALUE_SEP

__all__ = ["corpus"]  # the fixture of test_sdk

SRC = Path(census2_sdk.__file__).parent


def store_obs(corpus: dict[str, Path]) -> dict[str, pd.DataFrame]:
    """The whole `obs` of each test store, as anndata reads it, with plain strings.

    The categorical columns become strings, so that the pandas backend of Narwhals
    takes the string operations.
    """
    frames = {}
    for dataset_id in STORES:
        group = zarr.open_group(corpus["prefix"] / f"v-{dataset_id}.zarr", mode="r")
        obs = cast("pd.DataFrame", read_elem(cast("Any", group["obs"])))
        for name in obs.columns:
            if isinstance(obs[name].dtype, pd.CategoricalDtype):
                obs[name] = obs[name].astype(str)
        frames[dataset_id] = obs
    return frames


def scan(frames: dict[str, pd.DataFrame], selector: SelectorLike) -> set[str]:
    """The cell keys that `selector` selects in each whole `obs`, by Narwhals on pandas.

    This evaluates the compiled selector on the same cells with another backend, and
    without the catalog or the reads of the SDK. The test stores hold no null, so the
    null rules of pandas do not apply.
    """
    expr = census2_sdk.selectors.compile(selector, sep=MULTIVALUE_SEP)
    keys: set[str] = set()
    for dataset_id, obs in frames.items():
        kept = nw.from_native(obs, eager_only=True).filter(expr)
        keys |= {f"{dataset_id}_{j}" for j in kept["observation_joinid"].to_list()}
    return keys


def selected(census: census2_sdk.Census, selector: SelectorLike | None) -> set[str]:
    return set(census.get_anndata("homo_sapiens", selector).obs_names)


def candidates(census: census2_sdk.Census, selector: SelectorLike) -> pd.DataFrame:
    """The catalog rows that the catalog test keeps for `selector`, with `whole`."""
    return census._candidates("homo_sapiens", census2_sdk._plan(selector))


tissue, disease, joinid = A.obs["tissue"], A.obs["disease"], A.obs["observation_joinid"]

# Eight terms. The last two are on `observation_joinid`, which has no value set,
# so the catalog does not know them.
TERMS: list[Selector] = [
    tissue == "lung",
    tissue.is_in(["liver", "kidney"]),
    tissue.str.starts_with("li"),
    disease.has_any(["flu"]),
    Truth(A.obs["is_primary_data"]),
    A.obs["dataset_id"] == "ds-b",
    joinid.is_in(["ds-a-1", "ds-b-2", "ds-c-3"]),
    joinid != "ds-b-4",
]


def random_selector(rng: random.Random, terms: list[Selector]) -> Selector:
    """One to four terms, joined by `&` or `|`, each term perhaps negated."""
    selector = rng.choice(terms)
    for _ in range(rng.randint(0, 3)):
        other = rng.choice(terms)
        if rng.random() < 0.3:
            other = ~other
        selector = selector & other if rng.random() < 0.5 else selector | other
    return ~selector if rng.random() < 0.3 else selector


# --- selectors over the test stores ---------------------------------------------------


def test_random_selectors_equal_a_scan_of_every_store(corpus: dict[str, Path]) -> None:
    """Through the catalog and the reads, each selector selects the cells of the scan.

    A wrong exclusion drops cells, and a wrong whole verdict adds cells, so either
    shows here.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    frames = store_obs(corpus)
    rng = random.Random(1)
    for _ in range(40):
        selector = random_selector(rng, TERMS)
        assert selected(census, selector) == scan(frames, selector), selector


def test_count_cells_equals_the_n_obs_of_get_anndata(corpus: dict[str, Path]) -> None:
    """The counted columns take any selector, and the count is exact."""
    census = census2_sdk.open_census([corpus["catalog"]])
    counted = [*TERMS[:6], A.obs["assay_ontology_term_id"] == "EFO:0009922"]
    rng = random.Random(2)
    for _ in range(25):
        selector = random_selector(rng, counted)
        n = census.count_cells("homo_sapiens", selector)
        assert n == len(selected(census, selector)), selector


def test_the_value_sets_of_the_stores_prune_or_and_not(
    corpus: dict[str, Path],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])

    def ids(selector: Selector) -> list[str]:
        return list(candidates(census, selector)["dataset_id"])

    kidney = tissue == "kidney"
    assert ids(kidney | disease.has_any(["flu"])) == ["ds-b", "ds-c"]
    assert ids(~tissue.is_in(["lung", "liver"])) == ["ds-c"]
    assert ids(disease.has_all(["normal", "flu"])) == ["ds-b"]
    one = joinid == "ds-a-1"  # unknown in the catalog
    assert ids(one & kidney) == ["ds-c"]
    rows = candidates(census, kidney | one)
    assert len(rows) == 3  # null | false is null, so each row stays
    # True for every combination of ds-c, but a column is unknown: not whole.
    assert not rows["whole"].any()


def test_is_null_is_unknown_in_the_catalog_and_the_rest_still_prunes(
    corpus: dict[str, Path],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    blood = (tissue == "blood") & disease.is_null()
    assert candidates(census, blood).empty
    assert (
        census.get_anndata("homo_sapiens", blood).uns["census2"]["stores_opened"] == 0
    )
    kidney = (tissue == "kidney") & tissue.is_not_null()
    rows = candidates(census, kidney)
    assert list(rows["dataset_id"]) == ["ds-c"] and not rows["whole"].any()
    assert len(selected(census, kidney)) == 20


def test_whole_stores_read_no_selector_column(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """A store where the catalog proves every cell selected reads no selector column."""
    census = census2_sdk.open_census([corpus["catalog"]])
    lung_or_liver = tissue.is_in(["lung", "liver"])
    rows = candidates(census, lung_or_liver)
    assert dict(zip(rows["dataset_id"], rows["whole"], strict=True)) == {
        "ds-a": True,
        "ds-b": True,
    }
    keys = log_reads(monkeypatch)
    obs = census.get_obs("homo_sapiens", lung_or_liver, column_names=["dataset_id"])
    assert len(obs) == 30 + 25
    assert not [k for k in read_arrays(keys) if k.startswith("obs/tissue")]
    result = census.get_anndata("homo_sapiens", lung_or_liver)
    assert result.uns["census2"]["stores_whole"] == 2
    # A store is never whole for a column without a value set. The catalog's
    # is_primary_data summary is a value set: every cell of the test stores is
    # primary.
    some = joinid != "x"
    assert not candidates(census, lung_or_liver & some)["whole"].any()
    primary = lung_or_liver & A.obs["is_primary_data"]
    assert candidates(census, primary)["whole"].all()
    assert candidates(census, ~A.obs["is_primary_data"]).empty


def test_a_store_that_selects_no_cell_reads_nothing_more(
    corpus: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The early stop: no other `obs` column, and no `X`.

    The query reads the `var` of one store for the `var` of the result, before it
    reads the cells.
    """
    census = census2_sdk.open_census([corpus["catalog"]])
    read: list[str] = []
    original = obs_read.read_columns

    def spy(
        group: Any, names: Any, listed: Any
    ) -> Any:  # the arguments of read_columns
        read.extend(names)
        return original(group, names, listed)

    monkeypatch.setattr(obs_read, "read_columns", spy)
    keys = log_reads(monkeypatch)
    # The catalog keeps the two lung stores, and no cell holds the key "none".
    selector = (tissue == "lung") & (joinid == "none")
    result = census.get_anndata("homo_sapiens", selector)
    assert result.n_obs == 0 and result.uns["census2"]["stores_opened"] == 2
    assert sorted(read) == ["observation_joinid"] * 2 + ["tissue"] * 2
    assert not [k for k in read_arrays(keys) if k.startswith("X/")]


def test_categories_are_the_labels_in_use(corpus: dict[str, Path]) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    result = census.get_anndata("homo_sapiens", tissue == "lung")
    assert list(result.obs["tissue"].cat.categories) == ["lung"]
    assert list(result.obs["dataset_id"].cat.categories) == ["ds-a", "ds-b"]


def test_text_columns_are_decoded_in_the_stores(corpus: dict[str, Path]) -> None:
    """A string operation reads a categorical column of a store as its strings."""
    census = census2_sdk.open_census([corpus["catalog"]])
    starts = tissue.str.starts_with("li")
    rows = candidates(census, starts)
    assert list(rows["dataset_id"]) == ["ds-a"] and not rows["whole"].any()
    assert selected(census, starts) == scan(store_obs(corpus), starts)


def test_nulls_in_a_store_follow_three_valued_logic(tmp_path: Path) -> None:
    """A null tissue matches neither `== "lung"` nor its negation, as in SQL."""
    adata = make_store(
        "ds-n", 12, ["ENSG00000000000"], ["lung", "liver"], ["normal"], 3
    )
    values = adata.obs["tissue"].astype(object)
    values.iloc[:3] = None
    adata.obs["tissue"] = pd.Categorical(values)
    census = census2_sdk.open_census([one_store_catalog(tmp_path, adata, "ds-n")])
    lung = tissue == "lung"
    # The joinid term keeps the store from being whole, so the store evaluates.
    some = joinid != "x"
    cells = {f"ds-n_ds-n-{i}": t for i, t in enumerate(values)}
    for selector, want in [
        (lung, {"lung"}),
        (~lung, {"liver"}),
        (lung | ~lung, {"lung", "liver"}),
        (~(lung | ~lung), set()),
    ]:
        got = selected(census, selector & some)
        assert got == {k for k, t in cells.items() if t in want}, selector
    # is_null gives a definite answer for a null, so it selects the null cells.
    nulls = {k for k, t in cells.items() if t is None}
    assert selected(census, tissue.is_null()) == nulls
    assert selected(census, tissue.is_not_null()) == set(cells) - nulls


def test_a_missing_selector_column_raises_in_each_call(
    corpus: dict[str, Path],
) -> None:
    census = census2_sdk.open_census([corpus["catalog"]])
    donor = A.obs["donor_id"] == "d1"
    for call in (census.get_anndata, census.get_obs):
        with pytest.raises(ValueError, match=r"obs has no column \['donor_id'\]"):
            call("homo_sapiens", donor)
    with pytest.raises(ValueError, match="the catalog counts no"):
        census.count_cells("homo_sapiens", donor)
    # A column outside the store format raises before a store opens.
    with pytest.raises(ValueError, match="obs has no column 'leiden'"):
        census.get_anndata("homo_sapiens", A.obs["leiden"] == "3")


# --- the seams of the layers ------------------------------------------------------------


def imports(path: Path) -> set[str]:
    """The modules that the source file `path` imports, and the names it imports."""
    names: set[str] = set()
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.Import):
            names |= {alias.name for alias in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module:
            names.add(node.module)
            names |= {f"{node.module}.{alias.name}" for alias in node.names}
    return names


def test_no_module_of_the_sdk_reads_private_narwhals() -> None:
    """The SDK uses the public API of Narwhals only: no `narwhals._` and no `nw._`."""
    modules = sorted(SRC.glob("*.py"))
    assert len(modules) > 5
    for path in modules:
        private = [n for n in imports(path) if n.startswith("narwhals._")]
        assert not private, (path.name, private)
        tree = ast.parse(path.read_text())
        attributes = [
            node.attr
            for node in ast.walk(tree)
            if isinstance(node, ast.Attribute)
            and isinstance(node.value, ast.Name)
            and node.value.id in {"nw", "narwhals"}
            and node.attr.startswith("_")
        ]
        assert not attributes, (path.name, attributes)


def test_the_core_imports_nothing_of_the_sdk() -> None:
    """`selectors.py` holds nothing specific to Census: the SDK passes the facts in."""
    names = imports(SRC / "selectors.py")
    assert not [n for n in names if n.split(".")[0] == "census2_sdk"]
