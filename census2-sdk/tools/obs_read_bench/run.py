"""Run the arms of one set in fresh processes, in a random order per repetition.

    python run.py REPS check|time SET STORES_FILE

`check` adds a digest of the frames to each row, so the arms of a set can be compared.
Rows go to results/SET-check.jsonl or results/SET-runs.jsonl, and the stderr of each run to results/.
Each arm is (variant of bench_obs.py, environment of the run). The AWS settings come from the environment.

Sets:
  all        every `obs` column and the index: thread pool, async with a limit and a shared client, async as is
  cols       one task per column, with and without the string columns, client per store and shared
  nostrings  without the string columns: thread pool at 32/64/128 threads, async at limits 32 to 256
  sdk        plain or codes-only read, thread pool or async, joinid none / anndata / pyarrow; needs listed.json next to STORES_FILE
"""

import json
import os
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).parent
OUT = HERE / "results"
ARM_KEYS = (
    "REQ_LIMIT",
    "SHARED_CLIENT",
    "COLS",
    "CHECK",
    "READ",
    "THREADS",
    "LISTED",
    "OBS_TIMEOUT",
)

SETS: dict[str, dict[str, tuple[str, dict[str, str]]]] = {}
SETS["all"] = {
    "sync": ("sync-threads", {}),
    "s-async-req64": ("async-gather-32", {"SHARED_CLIENT": "1", "REQ_LIMIT": "64"}),
    "async": (
        "async-gather-32",
        {},
    ),  # no request limit: about 1,700 requests in flight on 103 stores
}
cols = {}
for c in ("all", "nostrings"):
    cols[f"sync-{c}"] = ("sync-cols", {"COLS": c})
    cols[f"async-{c}"] = ("async-cols-32", {"COLS": c})
    cols[f"async64-{c}"] = ("async-cols-32", {"COLS": c, "REQ_LIMIT": "64"})
    cols[f"s-sync-{c}"] = ("sync-cols", {"COLS": c, "SHARED_CLIENT": "1"})
    cols[f"s-async64-{c}"] = (
        "async-cols-32",
        {"COLS": c, "REQ_LIMIT": "64", "SHARED_CLIENT": "1"},
    )
SETS["cols"] = cols
nostrings = {}
for t in (32, 64, 128):
    nostrings[f"s-sync-t{t}"] = (
        "sync-cols",
        {"COLS": "nostrings", "SHARED_CLIENT": "1", "THREADS": str(t)},
    )
for lim in (32, 64, 128, 256):
    nostrings[f"s-async-lim{lim}"] = (
        "async-cols-32",
        {"COLS": "nostrings", "SHARED_CLIENT": "1", "REQ_LIMIT": str(lim)},
    )
nostrings["sync-t32"] = ("sync-cols", {"COLS": "nostrings"})
nostrings["async-lim64"] = ("async-cols-32", {"COLS": "nostrings", "REQ_LIMIT": "64"})
SETS["nostrings"] = nostrings
sdk = {}
for read in ("plain", "codes"):
    for j in (0, 1, 2):
        e = {
            "COLS": f"sdk{j}",
            "READ": read,
            "SHARED_CLIENT": "1",
        }
        sdk[f"threads-{read}-j{j}"] = ("sync-sdk", e)
        sdk[f"async-{read}-j{j}"] = ("async-sdk-32", e | {"REQ_LIMIT": "64"})
SETS["sdk"] = sdk


def counters() -> dict:
    """ENA allowance counters of an EC2 instance (cumulative): DNS and other link-local drops, bandwidth, pps."""
    try:
        iface = subprocess.run(
            ["ip", "-o", "route", "get", "8.8.8.8"],
            check=False,
            capture_output=True,
            text=True,
        ).stdout.split()[4]
        out = subprocess.run(
            ["ethtool", "-S", iface], check=False, capture_output=True, text=True
        ).stdout
    except (OSError, IndexError):
        return {}
    return {
        k.strip(): int(v)
        for k, v in (
            ln.split(":") for ln in out.splitlines() if "allowance_exceeded" in ln
        )
    }


if (
    len(sys.argv) != 5
    or sys.argv[2] not in ("check", "time")
    or sys.argv[3] not in SETS
):
    raise SystemExit(__doc__)
reps, check, tag, stores = (
    int(sys.argv[1]),
    sys.argv[2] == "check",
    sys.argv[3],
    str(Path(sys.argv[4]).resolve()),
)
arms = SETS[tag]
base = {k: v for k, v in os.environ.items() if k not in ARM_KEYS}
# make_listed.py writes the category file next to the store list.
base["LISTED"] = str(Path(stores).with_name("listed.json"))
OUT.mkdir(exist_ok=True)
for rep in range(reps):
    for arm in random.Random(rep).sample(sorted(arms), len(arms)):
        variant, extra = arms[arm]
        err = OUT / f"{tag}-{arm}-{'check' if check else rep}.err"
        c0 = counters()
        t0 = time.perf_counter()
        with err.open("w") as f:
            try:
                p = subprocess.run(
                    [
                        sys.executable,
                        "-W",
                        "ignore",
                        str(HERE / "catch.py"),
                        variant,
                        "--stores",
                        stores,
                    ],
                    check=False,
                    stdout=subprocess.PIPE,
                    stderr=f,
                    text=True,
                    env=base | extra | ({"CHECK": "1"} if check else {}),
                    timeout=900,
                )
            except (
                subprocess.TimeoutExpired
            ) as e:  # a hung run is a finding: record it and go on
                p = subprocess.CompletedProcess(e.cmd, -9, stdout="")
        lines = err.read_text().splitlines()
        stats = next(
            (json.loads(ln[6:]) for ln in lines if ln.startswith("STATS ")), {}
        )
        c1 = counters()
        drops = {k.replace("_allowance_exceeded", ""): c1[k] - c0.get(k, 0) for k in c1}
        row = {
            "arm": arm,
            "rep": rep,
            "set": tag,
            "drops": drops,
            "check": check,
            "rc": p.returncode,
            "process_s": round(time.perf_counter() - t0, 1),
            "stats": {
                k: stats.get(k)
                for k in (
                    "gets",
                    "inflight_max",
                    "request_max_s",
                    "over_5s",
                    "errors",
                    "loop_lag_max_s",
                    "tcp_inuse_max",
                )
            },
        }
        if p.returncode == 0:
            row |= json.loads(p.stdout.strip().splitlines()[-1])
        with (OUT / (f"{tag}-check.jsonl" if check else f"{tag}-runs.jsonl")).open(
            "a"
        ) as f:
            f.write(json.dumps(row) + "\n")
        print(
            arm,
            rep,
            "rc",
            p.returncode,
            row.get("wall_s"),
            row.get("digest"),
            flush=True,
        )
