"""Micro measures of the filter: its evaluation, and the catalog test.

`evaluate` times `filter_expr.evaluate`, which runs Narwhals on pyarrow, against a
direct pyarrow form of the same filter, on the same filter tables. The tables are
the ones that the SDK makes for a store: the filter columns, a categorical column as
a `DictionaryArray` over its codes. With `--catalog`, they come from the first
`--stores` stores of the catalog. Without it, they are synthetic tables of `--rows`
cells. The two forms must give the same cells, and the script checks that first.

`catalog-test` times the catalog test (`Census._candidates`) of each named query of
`bench.filters` on a catalog, such as the catalogs of 103, 1,086, and 2,060 rows of
`bench.catalogs`.

Each case prints one JSON line with the median time of `--repeats` runs.

    python -m bench.micro evaluate --rows 100000
    python -m bench.micro evaluate --catalog catalog-103.parquet --stores 10
    python -m bench.micro catalog-test catalog-2060.parquet
"""

import argparse
import functools
import json
import statistics
import time
from collections.abc import Callable
from typing import Any, cast

import narwhals as nw
import numpy as np
import pyarrow as pa  # type: ignore[import-untyped]  # pyarrow has no types
import pyarrow.compute as pc  # type: ignore[import-untyped]
import zarr

import census2_sdk
from bench.filters import LUNG, QUERIES
from census2_sdk import catalog as _catalog
from census2_sdk import filter_expr, obs_read
from census2_sdk.typed_columns import members_pattern, obs

ORGANISM = "homo_sapiens"
SEXES = ["female", "male", "unknown"]

# Each case: the filter, and the same filter in direct pyarrow on the filter table.
CASES: dict[str, tuple[nw.Expr, Callable[[Any], Any]]] = {
    "eq": (
        obs.cell_type == "neutrophil",
        lambda t: pc.equal(t["cell_type"], "neutrophil"),
    ),
    "isin": (
        obs.tissue.isin(LUNG),
        lambda t: pc.is_in(t["tissue"], value_set=pa.array(LUNG)),
    ),
    "numeric": (
        (obs.cell_type == "neutrophil") & (obs.nnz >= 1000),
        lambda t: pc.and_kleene(
            pc.equal(t["cell_type"], "neutrophil"), pc.greater_equal(t["nnz"], 1000)
        ),
    ),
    "negation": (
        ~obs.sex.isin(["female", "male"]) & ~obs.is_primary_data,
        lambda t: pc.and_kleene(
            pc.invert(pc.is_in(t["sex"], value_set=pa.array(["female", "male"]))),
            pc.invert(t["is_primary_data"]),
        ),
    ),
    "has_any": (
        obs.disease.has_any(["COVID-19"]),
        lambda t: pc.match_substring_regex(
            t["disease"].cast(pa.string()), members_pattern(["COVID-19"])
        ),
    ),
}


def _dictionary(rng: Any, labels: list[str], n: int) -> Any:
    codes = rng.integers(0, len(labels), n, dtype=np.int32)
    return pa.DictionaryArray.from_arrays(codes, pa.array(labels))


def synthetic_table(n: int, seed: int = 0) -> Any:
    """A filter table of `n` cells, with every column of `CASES`."""
    rng = np.random.default_rng(seed)
    cell_types = ["neutrophil", *(f"cell type {i}" for i in range(599))]
    tissues = [*LUNG, *(f"tissue {i}" for i in range(194))]
    diseases = [
        "normal",
        "COVID-19",
        "normal || COVID-19",
        *(f"d{i}" for i in range(47)),
    ]
    return pa.table(
        {
            "cell_type": _dictionary(rng, cell_types, n),
            "tissue": _dictionary(rng, tissues, n),
            "sex": _dictionary(rng, SEXES, n),
            "disease": _dictionary(rng, diseases, n),
            "is_primary_data": pa.array(rng.random(n) < 0.8),
            "nnz": pa.array(rng.integers(0, 5000, n)),
        }
    )


def store_table(row: dict[str, Any], names: list[str]) -> Any:
    """The filter table of one store, as the SDK makes it, of the `names` it holds."""
    group = _catalog.open_store(str(row["store_uri"]))
    obs_group = cast("zarr.Group", group["obs"])
    held = set(cast("list[str]", obs_group.attrs["column-order"]))
    present = [n for n in names if n in held]
    data = obs_read.read_columns(obs_group, present, census2_sdk._listed(row))
    return obs_read.table(data, census2_sdk._n_obs(obs_group))


def median_ms(call: Callable[[], Any], repeats: int) -> float:
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        call()
        times.append(time.perf_counter() - start)
    return round(statistics.median(times) * 1000, 4)


def _direct(direct: Callable[[Any], Any], table: Any) -> np.ndarray:
    """The direct pyarrow form on `table`, as `evaluate` gives its values."""
    return np.asarray(direct(table).fill_null(False), dtype=bool)


def evaluate(tables: list[tuple[str, Any]], repeats: int) -> None:
    for case, (expr, direct) in CASES.items():
        analysis = filter_expr.analyze(expr)
        for label, table in tables:
            if not (analysis.columns or set()) <= set(table.column_names):
                continue
            narwhals = functools.partial(filter_expr.evaluate, table, expr, analysis)
            pyarrow = functools.partial(_direct, direct, table)
            if not np.array_equal(narwhals()[0], pyarrow()):
                raise AssertionError(f"{case} on {label}: the two forms differ")
            record = {
                "measure": "evaluate",
                "case": case,
                "table": label,
                "rows": table.num_rows,
                "narwhals_ms": median_ms(narwhals, repeats),
                "pyarrow_ms": median_ms(pyarrow, repeats),
            }
            print(json.dumps(record), flush=True)


def catalog_test(catalog: str, repeats: int) -> None:
    census = census2_sdk.open_census([catalog])
    for name, query in QUERIES.items():
        expr = query.build(obs)
        analysis = census2_sdk._plan(expr)
        rows = census._candidates(ORGANISM, expr, analysis)
        record = {
            "measure": "catalog_test",
            "query": name,
            "catalog_rows": int((census.catalog["organism"] == ORGANISM).sum()),
            "kept": len(rows),
            "whole": int(rows["whole"].sum()),
            "ms": median_ms(
                functools.partial(census._candidates, ORGANISM, expr, analysis),
                repeats,
            ),
        }
        print(json.dumps(record), flush=True)


def main() -> int:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="measure", required=True)
    e = sub.add_parser("evaluate")
    e.add_argument("--catalog", default=None)
    e.add_argument("--stores", type=int, default=10)
    e.add_argument("--rows", type=int, default=100_000)
    e.add_argument("--repeats", type=int, default=20)
    c = sub.add_parser("catalog-test")
    c.add_argument("catalog")
    c.add_argument("--repeats", type=int, default=5)
    args = p.parse_args()
    if args.measure == "catalog-test":
        catalog_test(args.catalog, args.repeats)
        return 0
    if args.catalog is None:
        tables = [(f"synthetic-{args.rows}", synthetic_table(args.rows))]
    else:
        census = census2_sdk.open_census([args.catalog])
        rows = _catalog.organism_rows(census.catalog, ORGANISM).head(args.stores)
        names: set[str] = set()
        for expr, _ in CASES.values():
            names |= filter_expr.analyze(expr).columns or set()
        records = cast("list[dict[str, Any]]", rows.to_dict("records"))
        tables = [
            (str(r["dataset_id"]), store_table(r, sorted(names))) for r in records
        ]
    evaluate(tables, args.repeats)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
