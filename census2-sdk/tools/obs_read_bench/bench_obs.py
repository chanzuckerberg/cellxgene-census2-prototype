"""Time the read of `obs` from many AnnData-Zarr stores with a thread pool or with `read_elem_async`.

Each process runs one variant, so each run starts in a new Python interpreter. The script prints one
JSON line with the wall time, the CPU time (user and system, all threads), and the peak RSS.

    python bench_obs.py VARIANT --stores FILE [--n N] [--open] [--latency MS]

`--stores` names a file with one store path or `s3://` URI on each line. An `s3://` store opens
through the `ObjectStore` of zarr on an obstore client.

`--open` includes the open of the stores in the timed part.
`--latency` puts each store in the `LatencyStore` of zarr, which waits MS milliseconds before each
`get`. This delay is a model of the latency of an object store. It is not a measurement of S3.

Environment variables:
  THREADS  the size of the thread pool, and the store limit of `async-gather-32` and
           `async-cols-32` (default 32)
  COLS     the column selection: all, nostrings, sdk0, sdk1, or sdk2
  READ     plain or codes
  LISTED   the file that make_listed.py writes, for READ=codes
  CHECK    1 adds a digest of the dataframes to the JSON line
"""

from __future__ import annotations

import argparse
import asyncio
import json
import resource
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import anndata as ad
import pandas as pd
import zarr
import zarr.api.asynchronous as za
from anndata.compat import _read_attr
from zarr.core.sync import sync
from zarr.storage import LocalStore

THREADS = int(__import__("os").environ.get("THREADS", "32"))
LATENCY_S = 0.0  # set from --latency


def store_of(p: Path | str):
    if str(p).startswith("s3://"):
        import obstore.store

        store = zarr.storage.ObjectStore(obstore.store.from_url(str(p)), read_only=True)
    else:
        store = LocalStore(p, read_only=True)
    if not LATENCY_S:
        return store
    from zarr.testing.store import LatencyStore  # needs pytest

    return LatencyStore(store, get_latency=LATENCY_S)


def open_sync(p: Path | str) -> zarr.Group:
    return zarr.open_group(store_of(p), mode="r", zarr_format=3)


def sync_threads(
    paths: list[Path], groups: list[zarr.Group] | None
) -> list[pd.DataFrame]:
    """Read each column in its own task, then build the dataframe of each store."""
    with ThreadPoolExecutor(THREADS) as pool:
        if groups is None:
            groups = list(pool.map(open_sync, paths))
        obs_groups = [g["obs"] for g in groups]
        jobs = []
        for obs in obs_groups:
            cols = list(_read_attr(obs.attrs, "column-order"))
            idx = _read_attr(obs.attrs, "_index")
            futs = {k: pool.submit(ad.io.read_elem, obs[k]) for k in [*cols, idx]}
            jobs.append((cols, idx, futs))
        out = []
        for cols, idx, futs in jobs:
            df = pd.DataFrame(
                {k: futs[k].result() for k in cols}, index=futs[idx].result()
            )
            if idx != "_index":
                df.index.name = idx
            out.append(df)
        return out


def sync_threads_df(
    paths: list[Path], groups: list[zarr.Group] | None
) -> list[pd.DataFrame]:
    """Read `obs` of each store in one task with the sync `read_elem`."""
    with ThreadPoolExecutor(THREADS) as pool:
        if groups is None:
            return list(pool.map(lambda p: ad.io.read_elem(open_sync(p)["obs"]), paths))
        return list(pool.map(lambda g: ad.io.read_elem(g["obs"]), groups))


def async_gather(
    paths: list[Path], groups: list[zarr.Group] | None, bound: int | None = None
) -> list[pd.DataFrame]:
    """Read `obs` of each store in one coroutine, with at most `bound` stores at one time."""
    # The sync lookups run here, before the coroutines start on the loop of zarr.
    obs = None if groups is None else [g["obs"] for g in groups]

    async def main():
        sem = asyncio.Semaphore(bound or len(paths))

        async def one(i: int) -> pd.DataFrame:
            async with sem:
                if obs is not None:
                    return await ad.experimental.read_elem_async(obs[i])
                g = await za.open_group(store_of(paths[i]), mode="r", zarr_format=3)
                return await ad.experimental.read_elem_async(await g.getitem("obs"))

        return await asyncio.gather(*map(one, range(len(paths))))

    return sync(main())


def async_gather_32(
    paths: list[Path], groups: list[zarr.Group] | None
) -> list[pd.DataFrame]:
    """Read as `async_gather`, with at most THREADS stores at one time."""
    return async_gather(paths, groups, bound=THREADS)


import hashlib
import os

COLS = os.environ.get("COLS", "all")
STRINGS = ("string", "string-array", "nullable-string-array")
DROPPED: set = set()


def names_of(obs) -> list:
    """Return `column-order` and the index column, without the string columns for COLS=nostrings."""
    names = [*_read_attr(obs.attrs, "column-order"), _read_attr(obs.attrs, "_index")]
    if COLS == "all":
        return names
    keep = [k for k in names if obs[k].attrs.get("encoding-type") not in STRINGS]
    DROPPED.update(set(names) - set(keep))
    return keep


def sync_cols(paths, groups):
    """Read each column in its own task. The dataframe of each store keeps the default index."""
    with ThreadPoolExecutor(THREADS) as pool:
        jobs = []
        for g in groups:
            obs = g["obs"]
            jobs.append(
                {k: pool.submit(ad.io.read_elem, obs[k]) for k in names_of(obs)}
            )
        return [pd.DataFrame({k: f.result() for k, f in futs.items()}) for futs in jobs]


def async_cols_32(paths, groups):
    """Read each store in one coroutine, at most THREADS at one time, with one call for each column."""
    nodes = []
    for g in groups:
        obs = g["obs"]
        # The sync lookups run here, before the coroutines start on the loop of zarr.
        nodes.append([(k, obs[k]) for k in names_of(obs)])

    async def main():
        sem = asyncio.Semaphore(THREADS)

        async def one(i):
            async with sem:
                vals = await asyncio.gather(
                    *(ad.experimental.read_elem_async(n) for _, n in nodes[i])
                )
                return pd.DataFrame(dict(zip((k for k, _ in nodes[i]), vals)))

        return await asyncio.gather(*map(one, range(len(nodes))))

    return sync(main())


def frames_digest(dfs) -> str:
    h = hashlib.sha256()
    for df in dfs:
        h.update(",".join(f"{c}:{df[c].dtype}" for c in df.columns).encode())
        h.update(pd.util.hash_pandas_object(df, index=True).to_numpy().tobytes())
    return h.hexdigest()[:16]


# The `sdk` variants read the columns of `column-order`, so the dataframe keeps the default index.
# For a categorical column that the file of make_listed.py lists, READ=codes reads only the codes
# and takes the categories from that file. COLS selects the read of `observation_joinid`:
#   sdk0  the variant leaves the column out
#   sdk1  anndata reads the string array
#   sdk2  pyarrow builds the string array from `values` and `mask`
import numpy as np
import pyarrow as pa

READ = os.environ.get("READ", "plain")
JOINID = "observation_joinid"
_LISTED = None


def listed_of(uri: str) -> dict:
    global _LISTED
    if READ != "codes":  # a plain read takes the categories from the store
        return {}
    if _LISTED is None:
        with open(os.environ["LISTED"]) as f:
            _LISTED = json.load(f)
    return _LISTED[str(uri)]


def sdk_names(obs) -> list:
    names = list(_read_attr(obs.attrs, "column-order"))
    return names if COLS in ("sdk1", "sdk2") else [k for k in names if k != JOINID]


def is_codes(node, name, listed) -> bool:
    return (
        READ == "codes"
        and name in listed
        and isinstance(node, zarr.Group)
        and node.attrs.get("encoding-type") == "categorical"
        and node["categories"].shape == (len(listed[name]),)
    )


def from_codes(codes, node, values):
    return pd.Categorical.from_codes(
        np.asarray(codes),
        categories=pd.Index(values),
        ordered=bool(node.attrs.get("ordered", False)),
    )


def string_pa(values, mask, node):
    na = np.nan if node.attrs.get("na-value", "NA") == "NaN" else pd.NA
    return pd.array(pa.array(values, mask=mask), dtype=pd.StringDtype(na_value=na))


def pa_joinid(node, name) -> bool:
    """The pyarrow route reads `values` and `mask`, which only a nullable string array has."""
    return (
        name == JOINID
        and COLS == "sdk2"
        and node.attrs.get("encoding-type") == "nullable-string-array"
    )


def read_one_sync(node, name, listed):
    if is_codes(node, name, listed):
        return from_codes(node["codes"][:], node, listed[name])
    if pa_joinid(node, name):
        return string_pa(
            ad.io.read_elem(node["values"]), ad.io.read_elem(node["mask"]), node
        )
    return ad.io.read_elem(node)


def plan(node, name, listed):
    """Return what to read for one column. The sync lookups run here, outside the loop of zarr."""
    if is_codes(node, name, listed):
        return (
            "codes",
            node["codes"],
            listed[name],
            bool(node.attrs.get("ordered", False)),
        )
    if pa_joinid(node, name):
        return (
            "pa",
            node["values"],
            node["mask"],
            np.nan if node.attrs.get("na-value", "NA") == "NaN" else pd.NA,
        )
    return ("elem", node)


async def read_one_async(p):
    if p[0] == "codes":
        arr = getattr(p[1], "async_array", None) or p[1]._async_array
        codes = await arr.getitem(slice(None))
        return pd.Categorical.from_codes(
            np.asarray(codes), categories=pd.Index(p[2]), ordered=p[3]
        )
    if p[0] == "pa":
        values, mask = await asyncio.gather(
            ad.experimental.read_elem_async(p[1]), ad.experimental.read_elem_async(p[2])
        )
        return pd.array(
            pa.array(values, mask=mask), dtype=pd.StringDtype(na_value=p[3])
        )
    return await ad.experimental.read_elem_async(p[1])


def sync_sdk(paths, groups):
    """Read each store in one task and its columns one after the other, as `get_obs` of the SDK does."""

    def one(i):
        obs, listed = groups[i]["obs"], listed_of(paths[i])
        return pd.DataFrame(
            {k: read_one_sync(obs[k], k, listed) for k in sdk_names(obs)}
        )

    with ThreadPoolExecutor(THREADS) as pool:
        return list(pool.map(one, range(len(paths))))


def async_sdk_32(paths, groups):
    """Read each store in one coroutine, at most THREADS at one time, and its columns together."""
    nodes = []
    for i, g in enumerate(groups):
        obs, listed = g["obs"], listed_of(paths[i])
        nodes.append([(k, plan(obs[k], k, listed)) for k in sdk_names(obs)])

    async def main():
        sem = asyncio.Semaphore(THREADS)

        async def one(i):
            async with sem:
                vals = await asyncio.gather(*(read_one_async(n) for _, n in nodes[i]))
                return pd.DataFrame(dict(zip((k for k, _ in nodes[i]), vals)))

        return await asyncio.gather(*map(one, range(len(nodes))))

    return sync(main())


VARIANTS = {
    f.__name__.replace("_", "-"): f
    for f in (
        sync_threads,
        sync_threads_df,
        async_gather,
        async_gather_32,
        sync_cols,
        async_cols_32,
        sync_sdk,
        async_sdk_32,
    )
}


COLS_OF = {
    "threads": ("all",),
    "gather": ("all",),
    "cols": ("all", "nostrings"),
    "sdk": ("sdk0", "sdk1", "sdk2"),
}


def cpu_s() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def peak_mb() -> float:
    # `ru_maxrss` is in bytes on macOS and in KiB on Linux.
    scale = 1 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale / 1e6


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("variant", choices=VARIANTS)
    ap.add_argument("--n", type=int, default=None, help="first N stores (default: all)")
    ap.add_argument(
        "--stores", type=Path, required=True, help="file of store paths or URIs"
    )
    ap.add_argument("--open", action="store_true", help="time the store open too")
    ap.add_argument("--latency", type=float, default=0.0, help="ms before every get")
    args = ap.parse_args()
    global LATENCY_S
    LATENCY_S = args.latency / 1000
    if args.open and not args.variant.startswith(("sync-threads", "async-gather")):
        raise SystemExit(f"{args.variant} opens the stores before the timed part")
    kind = args.variant.split("-")[1]  # threads | gather | cols | sdk
    if COLS not in COLS_OF[kind]:
        raise SystemExit(f"{args.variant} takes COLS of {COLS_OF[kind]}, not {COLS}")

    paths = [ln.strip() for ln in args.stores.read_text().splitlines() if ln.strip()][
        : args.n
    ]
    if not paths or (args.n is not None and len(paths) != args.n):
        raise SystemExit(f"{args.stores} gives {len(paths)} stores")
    sync(asyncio.sleep(0))  # starts the loop thread of zarr before the timed part
    if kind == "sdk":
        listed_of(paths[0])  # loads the category file before the timed part
    if args.open:
        groups = None
    else:
        # This open is outside the timed part. The thread pool only shortens the open of S3 stores.
        with ThreadPoolExecutor(THREADS) as pool:
            groups = list(pool.map(open_sync, paths))
    rss0 = peak_mb()

    cpu0, t0 = cpu_s(), time.perf_counter()
    dfs = VARIANTS[args.variant](paths, groups)
    wall, cpu = time.perf_counter() - t0, cpu_s() - cpu0

    if len(dfs) != len(paths):
        raise SystemExit(f"{len(dfs)} frames for {len(paths)} stores")
    print(
        json.dumps(
            {
                "variant": args.variant,
                "n": len(paths),
                "stores": args.stores.name,
                "open": args.open,
                "latency_ms": args.latency,
                "wall_s": round(wall, 3),
                "cpu_s": round(cpu, 3),
                "peak_mb": round(peak_mb(), 1),
                "peak_before_mb": round(rss0, 1),
                "cells": int(sum(len(df) for df in dfs)),
                "cols": COLS,
                "read": READ,
                "threads": THREADS,
                "columns": sorted({df.shape[1] for df in dfs}),
                "dropped": sorted(DROPPED),
                "digest": frames_digest(dfs) if os.environ.get("CHECK") else None,
            }
        )
    )


if __name__ == "__main__":
    main()
