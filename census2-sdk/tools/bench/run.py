"""Run one benchmark query in this process and print one JSON line.

Each run is a new process, so no connection or metadata cache carries over from
an earlier run. The shapes are:

- `single`: `get_anndata` for one dataset. It opens one store at any catalog size.
- `cell_type`: `get_anndata` for one cell type across the catalog. The cell type
  is the one whose share of the source datasets is nearest to 15 percent. The
  copies are not part of that share.
- `open`: open every store of the catalog and read nothing more.
- `corpus_obs`: open every store and read its whole `obs`.
- `corpus_x`: open every store and read all of `X`, one shard at a time, and keep
  nothing. This measures the time of a full read of `X` without a result in memory.
- `query`: one named query of `bench.filters` (`--query`). A query in the `anndata`
  mode runs `get_anndata`, and one in the `keys` mode runs `get_obs` for
  `dataset_id` only. `--mode` replaces the mode of the query. `--plan off` replaces
  the plan of the filter with the unknown plan, so the SDK skips the catalog test
  and reads every `obs` column of each store. The cells stay the same, and the
  record holds a SHA-256 of the sorted cell keys, so two runs can show that.
  `--api mapping` gives the SDK the mapping of the query in place of the
  expression. That is the filter of `main`'s SDK, which has no plan to turn off.

`--workers` is the largest number of stores read at the same time. The record
holds the elapsed time of the catalog read and of the query, and the CPU time of
the query. It also holds the number of stores and cells, the reads and the
payload, and the peak memory. The stores opened are the distinct stores that the
SDK opens, so each SDK gives the count in the same way.

`--max-rss-gb` is a memory limit. When the peak memory passes it, the process
prints a record with the status `memory_limit` and stops with exit code 3.

    python -m bench.run catalog-500.parquet --shape cell_type --workers 32
    python -m bench.run catalog-103.parquet --shape query --query or_columns --plan off
    python -m bench.run catalog-103.parquet --shape query --query liver --api mapping
"""

# The annotations name Narwhals and the filter module, which `main`'s SDK lacks.
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import resource
import sys
import threading
import time
from collections.abc import AsyncIterator, Callable, Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any, cast

import pandas as pd
import zarr
import zarr.storage
from anndata.io import read_elem
from zarr.abc.store import ByteRequest, Store
from zarr.core.buffer import Buffer, BufferPrototype

import census2_sdk
from bench.filters import QUERIES
from census2_sdk import catalog as _catalog

# The modules of this branch's SDK. `main`'s SDK has none of them, and its runs use
# `--api mapping`, which needs none.
try:
    import narwhals as nw

    from census2_sdk import filter_expr
    from census2_sdk.typed_columns import obs as typed_obs
except ImportError:
    pass

SHAPES = ("single", "cell_type", "open", "corpus_obs", "corpus_x", "query")
ORGANISM = "homo_sapiens"
MEMORY_LIMIT_EXIT = 3


class Counter:
    """The reads, the data, and the stores of every counting store in this process."""

    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.requests = 0
        self.nbytes = 0
        self.stores: set[str] = set()

    def add(
        self, buffers: Iterable[Buffer | None], requests: int | None = None
    ) -> None:
        """Count the data of `buffers`, and one request each unless `requests` is given."""
        sizes = [len(b) if b is not None else 0 for b in buffers]
        with self.lock:
            self.requests += len(sizes) if requests is None else requests
            self.nbytes += sum(sizes)


COUNTER = Counter()


class CountingStore(zarr.storage.WrapperStore[Store]):
    """A store that counts each read and its data in `COUNTER`.

    The count is at the zarr store interface. A sharded array reads parts of a
    shard through `get_ranges`. The wrapped store fetches each group of ranges
    together, so one group counts as one request. The payload is the data that
    zarr keeps. A group fetch also reads the gaps between its ranges, and the
    payload does not include those gaps.
    """

    async def get(
        self,
        key: str,
        prototype: BufferPrototype,
        byte_range: ByteRequest | None = None,
    ) -> Buffer | None:
        buffer = await self._store.get(key, prototype, byte_range)
        COUNTER.add([buffer])
        return buffer

    async def get_partial_values(
        self,
        prototype: BufferPrototype,
        key_ranges: Iterable[tuple[str, ByteRequest | None]],
    ) -> list[Buffer | None]:
        buffers = await self._store.get_partial_values(prototype, key_ranges)
        COUNTER.add(buffers)
        return buffers

    async def get_ranges(
        self,
        key: str,
        byte_ranges: Sequence[ByteRequest | None],
        *,
        prototype: BufferPrototype,
        max_concurrency: int | None = None,
        max_gap_bytes: int | None = None,
        max_coalesced_bytes: int | None = None,
    ) -> AsyncIterator[Sequence[tuple[int, Buffer | None]]]:
        groups = super().get_ranges(
            key,
            byte_ranges,
            prototype=prototype,
            max_concurrency=max_concurrency,
            max_gap_bytes=max_gap_bytes,
            max_coalesced_bytes=max_coalesced_bytes,
        )
        async for group in groups:
            COUNTER.add((buffer for _, buffer in group), requests=1)
            yield group


def open_counted(
    uri: str | os.PathLike[str], bucket_clients: _catalog.Clients | None = None
) -> zarr.Group:
    """`census2_sdk.catalog.open_store`, through a counting store."""
    with COUNTER.lock:
        COUNTER.stores.add(str(uri))
    if _catalog.is_remote(uri):
        bucket, path = _catalog.split_remote(str(uri)) or (str(uri), "")
        base: Store = (bucket_clients or {}).get(bucket) or _catalog.client(bucket)
        return zarr.open_group(CountingStore(base), path=path, mode="r")
    base = zarr.storage.LocalStore(str(uri), read_only=True)
    return zarr.open_group(CountingStore(base), mode="r")


def read_obs(uri: str) -> int:
    """Open a store, read its whole `obs`, and return the number of cells."""
    return len(cast("pd.DataFrame", read_elem(open_counted(uri)["obs"])))


def read_x(uri: str) -> int:
    """Open a store and read all of `X`, one shard at a time. Return the cells."""
    group = open_counted(uri)
    x = group["X"]
    assert isinstance(x, zarr.Group), "X must be an encoded sparse matrix"
    rows = 0
    for name in ("indptr", "indices", "data"):
        array = x[name]
        assert isinstance(array, zarr.Array)
        step = (array.shards or array.chunks)[0]
        for start in range(0, array.shape[0], step):
            array[start : start + step]
        if name == "indptr":
            rows = array.shape[0] - 1
    return rows


def open_only(uri: str) -> int:
    """Open a store and read nothing more."""
    open_counted(uri)
    return 0


def source_rows(rows: pd.DataFrame) -> pd.DataFrame:
    """The rows of the source stores, without the copies that `catalogs` adds."""
    return rows[rows["copy"] == 0] if "copy" in rows.columns else rows


def pick_cell_type(rows: pd.DataFrame, share: float = 0.15) -> str:
    """The cell type whose share of the datasets is nearest to `share`."""
    counts: dict[str, int] = {}
    for values in rows["cell_type"]:
        for value in set(values):
            counts[str(value)] = counts.get(str(value), 0) + 1
    return min(counts, key=lambda c: (abs(counts[c] / len(rows) - share), c))


def peak_rss_mb() -> float:
    """The peak resident memory of this process. macOS reports bytes, Linux KiB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(peak / (2**20 if sys.platform == "darwin" else 2**10), 1)


PUBLISH_LOCK = threading.Lock()
PUBLISHED = threading.Event()


def publish(record: dict[str, Any], exit_code: int | None = None) -> bool:
    """Print the one terminal record of this process. Return False if a record exists.

    The first caller prints, and later callers print nothing. With `exit_code`,
    the process stops after the print, while it still holds the lock.
    """
    with PUBLISH_LOCK:
        if PUBLISHED.is_set():
            return False
        PUBLISHED.set()
        print(json.dumps(record), flush=True)
        if exit_code is not None:
            os._exit(exit_code)
    return True


def guard_memory(
    limit_mb: float, record: dict[str, Any], interval: float = 0.5
) -> None:
    """Stop this process when its peak memory passes `limit_mb`.

    A thread checks the peak memory at each `interval`. Above the limit, it prints
    `record` with the status `memory_limit` and stops the process at once.
    """

    def watch() -> None:
        while True:
            peak = peak_rss_mb()
            if peak > limit_mb:
                over = {**record, "status": "memory_limit", "peak_rss_mb": peak}
                publish({**over, "limit_mb": limit_mb}, MEMORY_LIMIT_EXIT)
                return
            time.sleep(interval)

    threading.Thread(target=watch, daemon=True).start()


def final_record(
    record: dict[str, Any], limit_mb: float | None
) -> tuple[dict[str, Any], int | None]:
    """The record of a finished run, and its exit code when the run passed the limit.

    The watchdog checks at intervals, so a run can pass the limit and finish between
    two checks. This check of the final peak catches that run.
    """
    if limit_mb is None or record["peak_rss_mb"] <= limit_mb:
        return record, None
    return {**record, "status": "memory_limit", "limit_mb": limit_mb}, MEMORY_LIMIT_EXIT


def keys_digest(keys: Iterable[str]) -> str:
    """The SHA-256 of the sorted cell keys, one on each line."""
    return hashlib.sha256("\n".join(sorted(keys)).encode()).hexdigest()


def unknown_plan(expr: nw.Expr) -> filter_expr.Analysis:
    """The plan of a filter when `--plan off`: unknown columns, and no catalog test."""
    return filter_expr.UNKNOWN


def run_query(
    census: census2_sdk.Census,
    name: str,
    workers: int,
    plan: bool,
    api: str = "expr",
    mode: str | None = None,
) -> tuple[dict[str, Any], float, float]:
    """Run one named query. Give the fields of its record, and the end of the call.

    The end of the call is its elapsed time and its CPU time. `api` is `expr` for
    the Narwhals expression of this branch, or `mapping` for the mapping of `main`.
    """
    query = QUERIES[name]
    mode = mode or query.mode
    obs_filter: Any
    if api == "mapping":
        if query.mapping is None or not plan:
            raise ValueError(f"{name}: --api mapping needs a mapping and the plan on")
        obs_filter = query.mapping
    else:
        obs_filter = query.build(typed_obs)
        analyze = filter_expr.analyze
        if not plan:
            filter_expr.analyze = unknown_plan
    try:
        if mode == "anndata":
            adata = census.get_anndata(ORGANISM, obs_filter, max_workers=workers)
            keys = [] if adata is None else list(adata.obs_names)
        else:
            frame = census.get_obs(
                ORGANISM, obs_filter, column_names=["dataset_id"], max_workers=workers
            )
            keys = [] if frame is None else list(frame.index)
        end, cpu_end = time.monotonic(), time.process_time()
        # After the timed call: the stores that the catalog proves whole. `main`'s
        # SDK proves no store whole, and its record holds null.
        whole = None
        if api != "mapping":
            analysis = census2_sdk._plan(obs_filter)
            rows = census._candidates(ORGANISM, obs_filter, analysis)
            whole = int(rows["whole"].sum())
    finally:
        if api != "mapping":
            filter_expr.analyze = analyze
    return (
        {
            "query": name,
            "api": api,
            "mode": mode,
            "plan": "on" if plan else "off",
            "stores_opened": len(COUNTER.stores),
            "stores_whole": whole,
            "cells": len(keys),
            "keys_sha256": keys_digest(keys),
        },
        end,
        cpu_end,
    )


def run(
    catalog: str,
    shape: str,
    workers: int,
    cell_type: str | None,
    query: str | None = None,
    plan: bool = True,
    api: str = "expr",
    mode: str | None = None,
) -> dict[str, Any]:
    t0 = time.monotonic()
    census = census2_sdk.open_census([catalog])
    rows = census.catalog[census.catalog["organism"] == ORGANISM]
    t1, c1 = time.monotonic(), time.process_time()
    record: dict[str, Any] = {
        "catalog": catalog,
        "catalog_stores": len(rows),
        "shape": shape,
        "workers": workers,
    }

    if shape == "query":
        if query is None:
            raise ValueError("the query shape needs --query")
        original = _catalog.open_store
        census2_sdk.__dict__["open_store"] = open_counted
        _catalog.open_store = open_counted
        try:
            fields, t2, c2 = run_query(census, query, workers, plan, api, mode)
        finally:
            census2_sdk.__dict__["open_store"] = original
            _catalog.open_store = original
        record.update(fields)
    elif shape in ("single", "cell_type"):
        if shape == "single":
            obs_filter = nw.col("dataset_id") == str(rows["dataset_id"].iloc[0])
        else:
            cell_type = cell_type or pick_cell_type(source_rows(rows))
            obs_filter = nw.col("cell_type") == cell_type
            record["cell_type"] = cell_type
        # The SDK imports open_store by name, so patch both names, and restore them.
        original = _catalog.open_store
        census2_sdk.__dict__["open_store"] = open_counted
        _catalog.open_store = open_counted
        try:
            adata = census.get_anndata(ORGANISM, obs_filter, max_workers=workers)
        finally:
            census2_sdk.__dict__["open_store"] = original
            _catalog.open_store = original
        t2, c2 = time.monotonic(), time.process_time()
        opened = 0 if adata is None else int(adata.uns["census2"]["stores_opened"])
        record["stores_opened"] = opened
        record["cells"] = 0 if adata is None else int(adata.n_obs)
    else:
        read: Callable[[str], int] = {
            "open": open_only,
            "corpus_obs": read_obs,
            "corpus_x": read_x,
        }[shape]
        uris = [str(u) for u in rows["store_uri"]]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            cells = sum(pool.map(read, uris))
        t2, c2 = time.monotonic(), time.process_time()
        record["stores_opened"] = len(uris)
        record["cells"] = cells

    record.update(
        catalog_seconds=round(t1 - t0, 3),
        query_seconds=round(t2 - t1, 3),
        cpu_seconds=round(c2 - c1, 3),
        requests=COUNTER.requests,
        mb_payload=round(COUNTER.nbytes / 2**20, 2),
        peak_rss_mb=peak_rss_mb(),
        host=platform.node(),
        versions={m: importlib.metadata.version(m) for m in ("anndata", "zarr")},
        status="ok",
    )
    return record


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("catalog")
    p.add_argument("--shape", choices=SHAPES, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--cell-type", default=None)
    p.add_argument("--query", choices=sorted(QUERIES), default=None)
    p.add_argument("--plan", choices=("on", "off"), default="on")
    p.add_argument("--api", choices=("expr", "mapping"), default="expr")
    p.add_argument(
        "--mode", choices=("anndata", "keys"), default=None, help="default: the query's"
    )
    p.add_argument("--max-rss-gb", type=float, default=None)
    args = p.parse_args()
    limit_mb = None if args.max_rss_gb is None else args.max_rss_gb * 1024
    if limit_mb is not None:
        base = {"catalog": args.catalog, "shape": args.shape, "workers": args.workers}
        guard_memory(limit_mb, base)
    record = run(
        args.catalog,
        args.shape,
        args.workers,
        args.cell_type,
        args.query,
        args.plan == "on",
        args.api,
        args.mode,
    )
    publish(*final_record(record, limit_mb))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
