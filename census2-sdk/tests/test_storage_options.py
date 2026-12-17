"""Tests for the storage options: anonymous access and access with credentials.

A local HTTP server stands in for S3. It serves the objects of one directory for each
bucket, and it records the access key that signed each request. The public bucket
refuses a signed request. The private bucket refuses a request without its key. The
tests need no network and no AWS credentials.
"""

import os
import re
import shutil
import threading
import urllib.parse
from collections.abc import Iterator
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

import build_catalog
import pandas as pd
import pytest
from test_sdk import STORES, make_store, write_one

import census2_sdk
from census2_sdk import catalog

KEY = "PRIVATEKEY"
# The access key that each bucket accepts. None is a request without a signature.
BUCKETS: dict[str, str | None] = {"public": None, "private": KEY}


class FakeS3(ThreadingHTTPServer):
    """An S3 endpoint over the directories of `root`, one for each bucket."""

    def __init__(self, root: Path) -> None:
        super().__init__(("127.0.0.1", 0), Handler)
        self.root = root
        self.seen: set[tuple[str, str | None]] = set()

    @property
    def endpoint(self) -> str:
        return f"http://127.0.0.1:{self.server_port}"


class Handler(BaseHTTPRequestHandler):
    server: FakeS3
    protocol_version = "HTTP/1.1"

    def log_message(self, format: str, *args: object) -> None:
        """Keep the test output clean."""

    def reply(self, status: int, body: bytes, **headers: str) -> None:
        self.send_response(status)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Last-Modified", "Thu, 01 Jan 2026 00:00:00 GMT")
        self.send_header("ETag", '"0"')
        for name, value in headers.items():
            self.send_header(name.replace("_", "-"), value)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def do_HEAD(self) -> None:
        self.do_GET()

    def do_GET(self) -> None:
        url = urllib.parse.urlsplit(self.path)
        bucket, _, key = urllib.parse.unquote(url.path).lstrip("/").partition("/")
        signed = re.search(
            r"Credential=([^/]+)/", self.headers.get("Authorization", "")
        )
        access_key = signed[1] if signed else None
        self.server.seen.add((bucket, access_key))
        if access_key != BUCKETS[bucket]:
            self.reply(403, b"<Error><Code>AccessDenied</Code></Error>")
            return
        query = urllib.parse.parse_qs(url.query)
        if "list-type" in query:
            self.reply(200, self.listing(bucket, query.get("prefix", [""])[0]))
            return
        path = self.server.root / bucket / key
        if not path.is_file():
            self.reply(404, b"<Error><Code>NoSuchKey</Code></Error>")
            return
        data = path.read_bytes()
        span = re.fullmatch(r"bytes=(\d*)-(\d*)", self.headers.get("Range", ""))
        if span is None:
            self.reply(200, data)
            return
        start = int(span[1]) if span[1] else len(data) - int(span[2])
        end = int(span[2]) + 1 if span[1] and span[2] else len(data)
        part = data[start:end]
        content_range = f"bytes {start}-{start + len(part) - 1}/{len(data)}"
        self.reply(206, part, Content_Range=content_range)

    def listing(self, bucket: str, prefix: str) -> bytes:
        """One level of a bucket, as `ListObjectsV2` with the delimiter `/` gives it."""
        found = sorted((self.server.root / bucket / prefix).iterdir())
        folders = "".join(
            f"<CommonPrefixes><Prefix>{prefix}{p.name}/</Prefix></CommonPrefixes>"
            for p in found
            if p.is_dir()
        )
        return (
            f"<ListBucketResult><Name>{bucket}</Name><Prefix>{prefix}</Prefix>"
            f"<IsTruncated>false</IsTruncated>{folders}</ListBucketResult>"
        ).encode()


@pytest.fixture
def s3(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[FakeS3]:
    """The public bucket holds `ds-a` and `ds-c`, and the private bucket holds `ds-b`."""
    for name in [n for n in os.environ if n.startswith("AWS_")]:
        monkeypatch.delenv(name)
    # A proxy of the environment does not serve the local server.
    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    for seed, (dataset_id, store) in enumerate(STORES.items()):
        prefix = tmp_path / ("private" if dataset_id == "ds-b" else "public") / "out"
        prefix.mkdir(parents=True, exist_ok=True)
        write_one(prefix, make_store(dataset_id, *store, seed=seed), dataset_id)
    server = FakeS3(tmp_path)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server
    server.shutdown()
    server.server_close()
    thread.join()


def credentials() -> dict[str, Any]:
    """An obstore credential provider, in place of the provider of an AWS profile."""
    return {"access_key_id": KEY, "secret_access_key": "secret", "expires_at": None}


def options(server: FakeS3) -> dict[str, dict[str, Any]]:
    local = {
        "endpoint": server.endpoint,
        "region": "us-west-2",
        "client_options": {"allow_http": True},
    }
    return {
        "s3://public": {**local, "skip_signature": True},
        "s3://private": {**local, "credential_provider": credentials},
    }


def build(server: FakeS3, bucket: str) -> str:
    """Build the catalog of a bucket through S3, and put it in the bucket."""
    out = server.root / bucket / "catalog.parquet"
    build_catalog.build(f"s3://{bucket}/out/", out, storage_options=options(server))
    return f"s3://{bucket}/catalog.parquet"


@pytest.mark.parametrize("bucket", list(BUCKETS))
def test_each_access_mode_reads_the_catalog_and_the_stores(
    s3: FakeS3, bucket: str
) -> None:
    """The builder and each query use the access mode of the bucket in every request."""
    source = build(s3, bucket)
    census = census2_sdk.open_census([source], storage_options=options(s3))
    local = pd.read_parquet(s3.root / bucket / "catalog.parquet")
    result = census.get_anndata("homo_sapiens")
    assert result.n_obs == local["n_obs"].sum()
    assert len(census.get_obs("homo_sapiens")) == result.n_obs
    assert list(census.get_presence_matrix("homo_sapiens").index) == list(
        local["dataset_id"]
    )
    assert s3.seen == {(bucket, BUCKETS[bucket])}


def test_one_query_reads_a_public_and_a_private_bucket(s3: FakeS3) -> None:
    """The result equals that of a query over copies of the stores on the local disk."""
    sources = [build(s3, bucket) for bucket in BUCKETS]
    census = census2_sdk.open_census(sources, storage_options=options(s3))
    remote = census.get_anndata("homo_sapiens", {"tissue": "lung"}, max_workers=3)
    assert s3.seen == set(BUCKETS.items())

    both = s3.root / "both"
    for bucket in BUCKETS:
        shutil.copytree(s3.root / bucket / "out", both, dirs_exist_ok=True)
    build_catalog.build(str(both), s3.root / "both.parquet")
    local = census2_sdk.open_census([s3.root / "both.parquet"]).get_anndata(
        "homo_sapiens", {"tissue": "lung"}
    )
    cells = list(local.obs_names)
    assert sorted(remote.obs_names) == sorted(cells)
    difference: Any = remote[cells].X - local.X  # type: ignore[operator]
    assert abs(difference).sum() == 0


def test_the_options_reach_a_uri_with_a_client_of_its_own(s3: FakeS3) -> None:
    """`split_remote` does not split a path with a space, so the store has its own client."""
    uri = "s3://public/a b/v-ds-a.zarr"
    assert catalog.split_remote(uri) is None
    shutil.copytree(s3.root / "public" / "out", s3.root / "public" / "a b")
    group = catalog.open_store(uri, catalog.clients([uri], options(s3)))
    assert "obs" in group
    assert s3.seen == {("public", None)}


@pytest.mark.parametrize(
    "key", ["public", "s3://public/", "s3://public/out", "/data/public"]
)
def test_a_key_that_is_not_a_bucket_url_is_refused(tmp_path: Path, key: str) -> None:
    with pytest.raises(ValueError, match="is not a bucket URL"):
        census2_sdk.open_census(
            [tmp_path / "catalog.parquet"], storage_options={key: {}}
        )


@pytest.mark.parametrize(
    ("flags", "expected"),
    [
        ([], None),
        (["--anonymous"], {"s3://bucket": {"skip_signature": True}}),
        (["--profile", "p"], {"s3://bucket": {"region": "of p"}}),
    ],
)
def test_the_flags_of_the_builder_give_the_options_of_the_bucket(
    monkeypatch: pytest.MonkeyPatch, flags: list[str], expected: object
) -> None:
    given: list[object] = []

    def build(prefix: str, out: str, *, storage_options: object) -> pd.DataFrame:
        given.append(storage_options)
        return pd.DataFrame()

    monkeypatch.setattr(build_catalog, "build", build)
    monkeypatch.setattr(
        build_catalog, "_profile_options", lambda profile: {"region": f"of {profile}"}
    )
    assert build_catalog.main(["s3://bucket/out/", "c.parquet", *flags]) == 0
    assert given == [expected]


def test_a_profile_reads_in_the_region_of_the_environment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`AWS_REGION` has priority over the region of the profile."""
    pytest.importorskip("boto3")
    (tmp_path / "config").write_text(
        "[profile p]\nregion = us-east-2\n"
        "aws_access_key_id = key\naws_secret_access_key = secret\n"
    )
    monkeypatch.setenv("AWS_CONFIG_FILE", str(tmp_path / "config"))
    monkeypatch.setenv("AWS_REGION", "us-west-2")
    made = build_catalog._profile_options("p")
    store: Any = catalog.remote_store("s3://bucket", {"s3://bucket": made})
    assert store.config["region"] == "us-west-2"


@pytest.mark.parametrize(
    ("prefix", "flags"),
    [("/data/out", ["--anonymous"]), ("s3://bucket/out/", ["--profile", ""])],
)
def test_the_builder_refuses_a_flag_that_it_cannot_apply(
    prefix: str, flags: list[str]
) -> None:
    with pytest.raises(SystemExit):
        build_catalog.main([prefix, "c.parquet", *flags])
