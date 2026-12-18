"""Run bench_obs.py with a count of the requests and a log of each fetch error.

    python catch.py VARIANT [bench_obs options]

The script writes these lines to stderr and flushes each line at once:
  ERROR t=... where=... <traceback>  for each obstore error and each exception from read_elem_async
  STATS {...}                        at exit: the requests, the peak of requests in flight, the
                                     longest request, the loop lag, the peak of fds and TCP sockets,
                                     and the fd limit

Environment variables:
  REQ_LIMIT=N       at most N requests in flight
  SHARED_CLIENT=1   one obstore client for each bucket or HTTP host (default: one for each store)
  RAISE_NOFILE=1    the soft fd limit goes up to the hard limit
  OBS_TIMEOUT=120s  the request timeout of obstore (default 30 s)

The request timeout of obstore runs from the start of the request until the body is read. zarr reads
the body only when the loop resumes the coroutine, so a late resume can fail the request.
"""

import atexit
import json
import os
import resource
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import obstore

T0 = time.perf_counter()
S = {
    "gets": 0,
    "inflight": 0,
    "inflight_max": 0,
    "request_max_s": 0.0,
    "head_max_s": 0.0,
    "body_max_s": 0.0,
    "over_5s": 0,
    "over_30s": 0,
    "errors": 0,
}


def done(t0: float) -> None:
    d = time.perf_counter() - t0
    S["request_max_s"] = max(S["request_max_s"], d)
    S["over_5s"] += d > 5
    S["over_30s"] += d > 30


def sockstat() -> str:
    try:
        with open("/proc/net/sockstat") as f:
            return " | ".join(f.read().split("\n")[:2])
    except OSError:
        return ""


def nfds() -> int:
    try:
        return len(os.listdir("/proc/self/fd"))
    except OSError:
        return -1


def log_error(where: str, e: BaseException, req_s: float = -1.0) -> None:
    S["errors"] += 1
    sys.stderr.write(
        f"ERROR t={time.perf_counter() - T0:.3f} where={where} request_s={req_s:.3f} inflight={S['inflight']} fds={nfds()} "
        f"sock={sockstat()}\n{''.join(traceback.format_exception(e))}END\n"
    )
    sys.stderr.flush()


class Resp:
    def __init__(self, r, t0):
        self._r, self._t0 = r, t0

    def __getattr__(self, k):
        return getattr(self._r, k)

    async def bytes_async(self):
        tb = time.perf_counter()
        try:
            return await self._r.bytes_async()
        except Exception as e:
            log_error("bytes_async", e, time.perf_counter() - self._t0)
            raise
        finally:
            S["inflight"] -= 1
            release()
            S["body_max_s"] = max(S["body_max_s"], time.perf_counter() - tb)
            done(self._t0)


def counted(name, wrap_resp):
    orig = getattr(obstore, name)

    async def f(*a, **kw):
        await acquire()
        t0 = time.perf_counter()
        S["gets"] += 1
        S["inflight"] += 1
        S["inflight_max"] = max(S["inflight_max"], S["inflight"])
        handed_off = False
        try:
            r = await orig(*a, **kw)
            S["head_max_s"] = max(S["head_max_s"], time.perf_counter() - t0)
            if wrap_resp:
                handed_off = True  # Resp.bytes_async releases
                return Resp(r, t0)
            return r
        except FileNotFoundError:
            raise
        except Exception as e:
            log_error(name, e, time.perf_counter() - t0)
            raise
        finally:
            if not handed_off:
                S["inflight"] -= 1
                release()
                done(t0)

    setattr(obstore, name, f)


if os.environ.get("RAISE_NOFILE"):
    resource.setrlimit(
        resource.RLIMIT_NOFILE, (resource.getrlimit(resource.RLIMIT_NOFILE)[1],) * 2
    )
REQ_LIMIT = int(os.environ.get("REQ_LIMIT", "0"))
_sem = None


async def acquire():
    global _sem
    if REQ_LIMIT:
        if _sem is None:
            import asyncio

            _sem = asyncio.Semaphore(REQ_LIMIT)
        await _sem.acquire()


def release():
    if REQ_LIMIT:
        _sem.release()


def tcp_inuse() -> int:
    for ln in sockstat().split(" | "):
        if ln.startswith("TCP:"):
            return int(ln.split()[2])
    return -1


def sampler() -> None:  # every 50 ms
    while True:
        S["fds_max"] = max(S.get("fds_max", 0), nfds())
        S["tcp_inuse_max"] = max(S.get("tcp_inuse_max", 0), tcp_inuse())
        time.sleep(0.05)


# The loop lag is the delay of a 100 ms timer on the loop of zarr.
def heartbeat() -> None:
    from zarr.core.sync import _get_loop

    loop = _get_loop()

    def tick(due):
        S["loop_lag_max_s"] = max(
            S.get("loop_lag_max_s", 0.0), time.perf_counter() - due
        )
        loop.call_later(0.1, tick, time.perf_counter() + 0.1)

    loop.call_soon_threadsafe(tick, time.perf_counter())


import threading

threading.Thread(target=sampler, daemon=True).start()
counted("get_async", True)
counted("get_range_async", False)
counted("get_ranges_async", False)

import anndata as ad

_rea = ad.experimental.read_elem_async


async def read_elem_async(elem):
    try:
        return await _rea(elem)
    except Exception as e:
        log_error("read_elem_async", e)
        raise


ad.experimental.read_elem_async = read_elem_async

import bench_obs

_store_of = bench_obs.store_of


# An `http://` URI is a local test server, so its client must allow HTTP.
def store_of(p):
    import zarr

    opts = {"allow_http": True} if str(p).startswith("http") else {}
    if os.environ.get("OBS_TIMEOUT"):
        opts["timeout"] = os.environ["OBS_TIMEOUT"]
    if not opts:
        return _store_of(p)
    store = zarr.storage.ObjectStore(
        obstore.store.from_url(str(p), client_options=opts), read_only=True
    )
    if not bench_obs.LATENCY_S:
        return store
    from zarr.testing.store import LatencyStore  # needs pytest

    return LatencyStore(store, get_latency=bench_obs.LATENCY_S)


bench_obs.store_of = store_of

# With SHARED_CLIENT=1, each store opens at its prefix through the `path=` of zarr. Thus the
# stores of a bucket share the connections of one client.
SHARED = bool(os.environ.get("SHARED_CLIENT"))
if SHARED:
    # argparse accepts a prefix of an option name and the form `--latency=MS`.
    if any(arg.startswith(("--o", "--l")) for arg in sys.argv[1:]):
        raise SystemExit("SHARED_CLIENT=1 takes no --open and no --latency")
    _shared, _lock = {}, threading.Lock()

    _open_local = bench_obs.open_sync

    def open_shared(p):
        import zarr

        if "://" not in str(p):  # a local path has no client to share
            return _open_local(p)
        scheme, rest = str(p).split("://", 1)
        netloc, _, path = rest.partition("/")
        base = f"{scheme}://{netloc}/"
        with _lock:
            if base not in _shared:
                opts = {"allow_http": True} if scheme == "http" else {}
                if os.environ.get("OBS_TIMEOUT"):
                    opts["timeout"] = os.environ["OBS_TIMEOUT"]
                _shared[base] = zarr.storage.ObjectStore(
                    obstore.store.from_url(base, client_options=opts), read_only=True
                )
        return zarr.open_group(
            _shared[base], path=path.rstrip("/"), mode="r", zarr_format=3
        )

    bench_obs.open_sync = open_shared
START = {
    "fds": nfds(),
    "sock": sockstat(),
    "nofile": resource.getrlimit(resource.RLIMIT_NOFILE),
    "req_limit": REQ_LIMIT,
    "obs_timeout": os.environ.get("OBS_TIMEOUT"),
    "shared_client": SHARED,
}
heartbeat()
atexit.register(
    lambda: sys.stderr.write(
        "STATS "
        + json.dumps(S | {"fds_end": nfds(), "start": START, "sock_end": sockstat()})
        + "\n"
    )
)
bench_obs.main()
