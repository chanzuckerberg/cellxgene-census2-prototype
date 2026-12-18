"""Read `obs` of all stores of one organism into one dataframe, without a dataframe for each store.

This file is a measurement script and is not part of the SDK. For a query with no cell
filter, `direct_obs` returns the dataframe that `Census.get_obs(organism)` returns:

- It allocates one array for each `obs` column before the read. The catalog gives
  the number of cells of each store, so each store has a fixed slice.
- A worker reads the arrays of one store into the slices of that store. For a
  categorical column, the worker reads the codes. It takes the categories from the
  catalog when the catalog lists them for the dataset, and from the store when not.
- After the read, one pass maps the codes of each store onto one category list.
- It does not check that the cell key is unique or present, because the writer
  checks the key of each store on each write.

    python direct_obs.py CATALOG --mode direct --workers 32
    python direct_obs.py CATALOG --mode get_obs --workers 32
"""

import argparse
import resource
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Any, cast

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import zarr
from anndata.io import read_elem
from natsort import natsorted

import census2_sdk
from census2_sdk import catalog

KEY = "observation_joinid"
STRING_ENCODINGS = ("string-array", "nullable-string-array")


def _strings(node: zarr.Array[Any] | zarr.Group) -> tuple[pa.Array, object]:
    """Return one string column of a store as a pyarrow array, with the null value of its dtype."""
    if node.attrs["encoding-type"] == "string-array":
        return pa.array(
            np.asarray(cast("zarr.Array[Any]", node)[:]).astype(object)
        ), np.nan
    group = cast("zarr.Group", node)
    values = np.asarray(cast("zarr.Array[Any]", group["values"])[:])
    nulls = np.asarray(cast("zarr.Array[Any]", group["mask"])[:])
    na_value = np.nan if node.attrs.get("na-value", "NA") == "NaN" else pd.NA
    try:
        return pa.array(values, mask=nulls), na_value
    except pa.ArrowNotImplementedError:  # pyarrow before 26
        return pa.array(values.astype(object), mask=nulls), na_value


def direct_obs(
    census: census2_sdk.Census, organism: str, *, max_workers: int = 1
) -> pd.DataFrame:
    """Return `obs` of every cell of `organism`, equal to `census.get_obs(organism)`."""
    rows = catalog.exclude(census.catalog, organism, None)
    records = cast("list[dict[str, Any]]", rows.to_dict("records"))
    if not records:
        raise ValueError(f"the sources hold no store of {organism}")
    sizes = np.array([int(r["n_obs"]) for r in records])
    ends = np.cumsum(sizes)
    starts = ends - sizes
    total = int(ends[-1])
    clients = catalog.clients(rows["store_uri"].astype(str))

    lock = threading.Lock()
    columns: list[str] = []
    kinds: dict[str, str] = {}
    arrays: dict[str, np.ndarray] = {}
    ordered: dict[str, bool] = {}
    # For each categorical column, the category list of each store.
    categories: dict[str, list[list[str] | None]] = {}
    strings: dict[str, list[pa.Array | None]] = {}
    nulls: dict[str, object] = {}
    keys: list[pa.Array | None] = [None] * len(records)

    def kind(node: zarr.Array[Any] | zarr.Group) -> str:
        encoding = node.attrs.get("encoding-type")
        if encoding == "categorical":
            return "category"
        if encoding in STRING_ENCODINGS:
            return "string"
        return str(cast("zarr.Array[Any]", node).dtype)

    def allocate(obs: zarr.Group) -> None:
        """Allocate the result arrays from the columns of the first store that a worker reads."""
        with lock:
            if columns:
                return
            for name in cast("list[str]", obs.attrs["column-order"]):
                kinds[name] = kind(obs[name])
                if kinds[name] == "category":
                    arrays[name] = np.empty(total, dtype=np.int32)
                    categories[name] = [None] * len(records)
                    ordered[name] = bool(obs[name].attrs.get("ordered", False))
                elif kinds[name] == "string":
                    strings[name] = [None] * len(records)
                else:
                    arrays[name] = np.empty(total, dtype=kinds[name])
            columns.extend(kinds)

    def read(position: int) -> None:
        row = records[position]
        uri = str(row["store_uri"])
        obs = catalog.open_store(uri, clients)["obs"]
        if not isinstance(obs, zarr.Group):
            raise TypeError(f"{uri}: obs must be an encoded dataframe")
        allocate(obs)
        found = {n: kind(obs[n]) for n in cast("list[str]", obs.attrs["column-order"])}
        if found != kinds:
            raise ValueError(f"{uri}: the obs columns differ from the first store read")
        part = slice(int(starts[position]), int(ends[position]))
        for name in columns:
            node = obs[name]
            if kinds[name] == "category":
                group = cast("zarr.Group", node)
                codes = cast("zarr.Array[Any]", group["codes"])
                if codes.shape != (sizes[position],):
                    raise ValueError(f"{uri}: {name} holds {codes.shape[0]} cells")
                arrays[name][part] = codes[:]
                listed = row.get(name)
                stored = cast("zarr.Array[Any]", group["categories"])
                if (
                    name in catalog.INDEXED
                    and not catalog.unrecorded(listed)
                    and stored.shape == (len(listed),)
                ):
                    values = sorted(str(v) for v in listed)
                else:
                    values = [str(v) for v in np.asarray(read_elem(stored))]
                categories[name][position] = values
            elif kinds[name] == "string":
                column, nulls[name] = _strings(node)
                if len(column) != sizes[position]:
                    raise ValueError(f"{uri}: {name} holds {len(column)} cells")
                strings[name][position] = column
                if name == KEY:
                    keys[position] = pc.binary_join_element_wise(
                        pa.scalar(str(row["dataset_id"])), column.cast(pa.string()), "_"
                    )
            else:
                values_node = cast("zarr.Array[Any]", node)
                if values_node.shape != (sizes[position],):
                    raise ValueError(
                        f"{uri}: {name} holds {values_node.shape[0]} cells"
                    )
                arrays[name][part] = values_node[:]
        if categories["dataset_id"][position] != [str(row["dataset_id"])]:
            raise ValueError(f"{uri}: obs dataset_id differs from the catalog row")

    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        list(pool.map(read, range(len(records))))

    data: dict[str, Any] = {}
    for name in columns:
        if kinds[name] == "category":
            # The organism gets one category list, by the rule of `anndata.concat`. When
            # every store holds the same list, that list stays unchanged. If not, the code
            # sorts the union of the store lists, then applies a stable natural sort.
            lists = cast("list[list[str]]", categories[name])
            if all(values == lists[0] for values in lists):
                union = lists[0]
            else:
                union = natsorted(sorted({v for values in lists for v in values}))
            merged = {value: code for code, value in enumerate(union)}
            codes = arrays[name]
            for position, values in enumerate(categories[name]):
                lookup = np.array(
                    [merged[v] for v in cast("list[str]", values)] + [-1],
                    dtype=np.int32,
                )
                part = slice(int(starts[position]), int(ends[position]))
                codes[part] = lookup[codes[part]]  # the code -1 of a null stays -1
            data[name] = pd.Categorical.from_codes(
                cast("Any", codes), categories=pd.Index(union), ordered=ordered[name]
            )
        elif kinds[name] == "string":
            chunks = pa.chunked_array(cast("list[pa.Array]", strings[name]))
            data[name] = pd.array(chunks, dtype=pd.StringDtype(na_value=nulls[name]))
        else:
            data[name] = arrays[name]
    index = pd.Index(
        pd.array(
            pa.chunked_array(cast("list[pa.Array]", keys)),
            dtype=pd.StringDtype(na_value=np.nan),
        )
    )
    return pd.DataFrame(data, index=index, copy=False)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("catalog")
    p.add_argument("--organism", default="homo_sapiens")
    p.add_argument("--mode", choices=("direct", "get_obs", "both"), default="direct")
    p.add_argument("--workers", type=int, default=32)
    p.add_argument("--digest", action="store_true", help="print a hash of each frame")
    args = p.parse_args()
    census = census2_sdk.open_census([args.catalog])
    stores = int((census.catalog["organism"] == args.organism).sum())
    frames = {}
    for mode in ("get_obs", "direct") if args.mode == "both" else (args.mode,):
        start = time.monotonic()
        if mode == "direct":
            frame = direct_obs(census, args.organism, max_workers=args.workers)
        else:
            frame = census.get_obs(args.organism, max_workers=args.workers)
        wall = time.monotonic() - start
        cpu = sum(resource.getrusage(resource.RUSAGE_SELF)[:2])
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_gib = peak / 2**30 if sys.platform == "darwin" else peak / 2**20
        print(
            f"{mode}: {stores} stores, {len(frame)} cells, {len(frame.columns)} columns, "
            f"wall {wall:.1f} s, process CPU so far {cpu:.1f} s, peak RSS {peak_gib:.2f} GiB",
            flush=True,
        )
        if args.digest:
            # Equal dataframes give equal sums. The hash of a categorical column uses
            # its values, so the category codes do not change the sum.
            start = time.monotonic()
            rows = pd.util.hash_pandas_object(frame, index=True).to_numpy()
            total = int(rows.sum(dtype=np.uint64))
            print(
                f"{mode}: digest {total} in {time.monotonic() - start:.0f} s",
                flush=True,
            )
        frames[mode] = frame
    if len(frames) == 2:
        pd.testing.assert_frame_equal(frames["direct"], frames["get_obs"])
        print("the two frames are equal")
    return 0


if __name__ == "__main__":
    sys.exit(main())
