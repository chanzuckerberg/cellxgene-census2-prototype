"""The verified read of a store whose files a release manifest pins.

A release manifest lists the SHA-256 of every file of each organism store. The SDK
reads a part of an organism store in three steps:

1. `part_files` selects the files of the part from the list of the manifest.
2. `read_verified` reads these files at the same time and compares the SHA-256 of each
   file with the digest of the manifest.
3. `open_group` gives the verified content to zarr as a store in memory. anndata then
   reads the part with `read_elem`, as it reads a part of each other store.

The direct read is `anndata.read_zarr` or `zarr.open_group` on the store URL. The
verified read has two properties that the direct read does not have:

- **The content is the content of the release.** With the direct read, zarr requests
  each file when it needs the file, and the SDK does not see the file content. With the
  verified read, a file that changed after the release, or a file of another build,
  stops the read with an error. zarr decodes only content that has the digest of the
  manifest.
- **The requests are known before the read.** The manifest names each file of a part.
  Thus the SDK needs no listing, and it sends all requests of a call at the same time
  through one client. A read of one part transfers only the files of that part.

The verified read expects this of the store:

- **Consolidated metadata.** The root `zarr.json` describes every group and array, so
  the SDK reads that file and the chunk files, and it reads no other `zarr.json`.
- **A manifest that lists every chunk file of the store.** zarr writes a chunk file
  only when the chunk holds something other than the fill value, and it reads a chunk
  without a file as the fill value. The verified read gives zarr only the files that
  the manifest lists, so a chunk file that the manifest omits reads as the fill value.
- **Parts that fit in memory.** The SDK holds the files of a part in memory. An
  organism store has one chunk for each array of the catalog, and a full release of
  1,258 datasets is 20 MB. The verified read is not the read of a dataset store, whose
  `X` can be many gigabytes.
- **An immutable store.** The manifest pins one content for each file. A store that
  changes after the build of the release fails the comparison.
"""

import hashlib
from collections.abc import Mapping, Sequence
from typing import Any, cast

import zarr
import zarr.buffer.cpu
import zarr.storage

from census2_sdk import catalog


class ChangedFile(ValueError):
    """The content of a file does not have the SHA-256 that the manifest pins."""


def part_files(
    pinned: Mapping[str, str], store: str, parts: Sequence[str]
) -> list[str]:
    """The files that hold the arrays under `parts` of `store`.

    `pinned` maps the path of each file in the release to its SHA-256, and `store` is
    the path of the store in the release. The root `zarr.json` already describes each
    array, so this function returns the chunk files and leaves the other `zarr.json`
    files out.
    """
    prefixes = tuple(f"{store}/{part}/" for part in parts)
    return [
        name
        for name in pinned
        if name.startswith(prefixes) and not name.endswith("/zarr.json")
    ]


def read_verified(
    directory: str, pinned: Mapping[str, str], names: Sequence[str]
) -> dict[str, bytes]:
    """Read the files `names` of the release in `directory` and verify each one.

    A file passes when its SHA-256 equals the digest in `pinned`. A file with another
    digest raises `ChangedFile`, and a file that does not exist raises
    FileNotFoundError.
    """
    contents = catalog.read_files(directory, names)
    for name, content in contents.items():
        digest = hashlib.sha256(content).hexdigest()
        if digest != pinned[name]:
            raise ChangedFile(
                f"{name} has the SHA-256 {digest}, and the manifest pins {pinned[name]}"
            )
    return contents


def open_group(store: str, root: bytes, files: Mapping[str, bytes]) -> zarr.Group:
    """The store at `store` as a zarr group that reads the verified content from memory.

    `root` is the content of the store's root `zarr.json`. `files` holds the content of
    the other files that a read needs, keyed by their paths in the release. The store is
    expected to have consolidated metadata, and zarr raises ValueError when it is
    absent.
    """
    prefix = f"{store}/"
    buffers: dict[str, zarr.buffer.cpu.Buffer] = {
        name.removeprefix(prefix): zarr.buffer.cpu.Buffer.from_bytes(content)
        for name, content in files.items()
        if name.startswith(prefix)
    }
    buffers["zarr.json"] = zarr.buffer.cpu.Buffer.from_bytes(root)
    memory = zarr.storage.MemoryStore(cast("Any", buffers), read_only=True)
    return zarr.open_group(
        memory, mode="r", use_consolidated=True, zarr_format=catalog.ZARR_FORMAT
    )
