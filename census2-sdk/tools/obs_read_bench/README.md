# Benchmark scripts for the read of `obs` from many AnnData-Zarr stores

These scripts time the read of all `obs` columns from many AnnData-Zarr stores on S3. They compare a
thread pool with `anndata.experimental.read_elem_async`, which the draft pull request
[scverse/anndata#2748](https://github.com/scverse/anndata/pull/2748) adds. They are the source of
the figures in that pull request and in
[issue #68](https://github.com/chanzuckerberg/cellxgene-census2-prototype/issues/68).

A second script, `direct_obs.py`, times a read of `obs` into one dataframe without `anndata.concat`.
It has its own section at the end, because it needs the Census 2 SDK and a different environment.

## Files

| File | Purpose |
|---|---|
| `bench_obs.py` | Reads `obs` of each store with one variant and prints one JSON line with the wall time, the CPU time, and the peak RSS. |
| `catch.py` | Wraps `bench_obs.py`. It counts the requests, sets the request limit, shares one obstore client, and logs each fetch error. |
| `run.py` | Runs the arms of one set, each in a new process, in a random order for each repetition. |
| `make_listed.py` | Writes `stores.txt` and `listed.json` from a Census 2 catalog. |
| `datasets-103.txt` | The `dataset_id` of each of the 103 datasets of the published figures. |
| `direct_obs.py` | Reads `obs` of all stores of one organism into one dataframe through preallocated arrays. |

## Environment

The async arms need the branch of the pull request. The commands use Python 3.13 or later, because the
branch needs it.

```bash
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python \
  "anndata @ git+https://github.com/kaloster/anndata@27af5909016ad13eafdf38a0a67b83c3c901a87d" \
  obstore pyarrow
```

The scripts read the AWS credentials and `AWS_REGION` from the environment.

| Library | Published figures | Check of these scripts on 2026-12-16 |
|---|---|---|
| Python | 3.14.10 | 3.13.15 |
| anndata | `96f9311a`, an earlier commit of the same branch | `27af5909`, the head of the pull request |
| zarr | 3.4.2 | 3.4.2 |
| obstore | 0.12.1 | 0.12.1 |
| pandas | 3.1.1 | 3.1.2 |
| numpy | 2.5.4 | 2.5.5 |
| pyarrow | 26.0.1 | 26.0.1 |
| numcodecs | 0.17.1 | 0.17.1 |

## Inputs

`run.py` takes a file with one store path or `s3://` URI on each line. `make_listed.py` writes that
file from a Census 2 catalog, which has the `store_uri` and the `dataset_id` of each dataset.

```bash
.venv/bin/python make_listed.py CATALOG.parquet datasets-103.txt   # the 103 datasets of the figures
.venv/bin/python make_listed.py CATALOG.parquet 8                  # the 8 datasets with the fewest cells
```

The command writes the store list to `stores.txt` in the current directory. It also writes
`listed.json` there, which only the `sdk` set uses. `listed.json` holds the category list of each
`obs` column that the catalog records for a dataset. `run.py` reads `listed.json` from the directory
of the store list.

## Commands

```bash
.venv/bin/python run.py 1 check SET stores.txt   # one pass, with a digest of the frames of each arm
.venv/bin/python run.py 5 time SET stores.txt    # five timed repetitions
```

`SET` is one of `all`, `cols`, `nostrings`, and `sdk`. `run.py` appends one JSON line for each run
to `results/SET-check.jsonl` or `results/SET-runs.jsonl`. The `results/` directory is next to
`run.py`. In a `check` pass, arms that read the same columns give the same digest.

Each published figure is the median `wall_s` of the repetitions of one arm.

| Figure | Where | Set | Arm |
|---|---|---|---|
| All `obs` columns, thread pool, 13.8 s | pull request | `all` | `sync` |
| All `obs` columns, async with a limit of 64 and one client, 13.1 s | pull request | `all` | `s-async-req64` |
| No request limit, 23 to 26 s, about 1,700 requests in flight | pull request, issue | `all` | `async` |
| Without the string columns, thread pool, 6.7 s | pull request, issue | `nostrings` | `s-sync-t32`, `s-sync-t64`, `s-sync-t128` |
| Without the string columns, async with one client, 5.3 to 5.9 s | pull request, issue | `nostrings` | `s-async-lim32` to `s-async-lim256` |
| String columns included, thread pool 13.7 s and async 13.4 s | issue | `cols` | `sync-all`, `s-async64-all` |
| Async with one client for each store, 13.9 s | issue | `nostrings` | `async-lim64` |

The `sdk` set has no published figure. It combines three changes: the read of category codes only,
the async read, and an `observation_joinid` string array that pyarrow builds.

In the `all` set, the thread pool arm reads each column in its own task and then builds the
dataframe of each store. The async arms of that set read each dataframe with one `read_elem_async`
call. In the `cols` and `nostrings` sets, every arm reads each column with its own call, so an arm
can leave out the string columns.

## Conditions of the published figures

- The runs were in `us-west-2`, on one m7i.4xlarge instance (16 vCPU), in the region of the bucket.
- The 103 stores hold 13,316,710 cells. The published runs read an earlier write of the datasets in
  `datasets-103.txt`. Thus the times on the current stores can differ from the published times.
- Each arm opens the stores before the timed part.
- The figures of the pull request for all `obs` columns have two repetitions for each arm. The other
  figures are medians of five repetitions.
- `run.py` reads the ENA counters of an EC2 instance through `ethtool`, and it records the DNS drops
  of each run in `drops`. On other computers, `drops` is empty.
- The figures for the concat cost and for the whole corpus in the issue come from a run through the
  Census 2 SDK. That run is not part of these scripts.

The check of 2026-12-16 ran the four sets on 8 small stores from a laptop. It shows that the
scripts run from a new environment. It does not repeat the published times.

## The direct read (`direct_obs.py`)

`direct_obs.py` reads `obs` of all stores of one organism into one dataframe. It allocates one array
for each column from the cell counts of the catalog. Each store writes its part into the arrays, and
the script maps the category codes of each store onto one category list. For comparison, `get_obs`
of the SDK reads one dataframe for each store and joins the dataframes with `anndata.concat`.

The script needs the Census 2 SDK, which needs anndata 0.13. Thus it runs in its own environment.

```bash
uv run --isolated --no-project --python 3.12 \
  --with "census2-sdk[s3] @ git+https://github.com/chanzuckerberg/cellxgene-census2-prototype@3580702#subdirectory=census2-sdk" \
  --with natsort \
  python direct_obs.py CATALOG.parquet --mode direct --workers 32 --digest
```

`--mode get_obs` times `get_obs` of the SDK on the same catalog. `--digest` prints a hash of the
dataframe, and the two modes give the same hash. `--mode both` runs the two reads in one process and
compares the dataframes cell by cell. That comparison takes more than ten minutes for 13 million
cells.
