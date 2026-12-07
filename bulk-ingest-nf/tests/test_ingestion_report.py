"""Tests of `ingestion-report.py`, the script of the `REPORT` process.

Each test runs the script as the process runs it, on a manifest and on receipts
in a temporary directory. The tests need only the Python standard library:

    python3 -m unittest discover -s tests
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parent.parent
    / "modules/local/report/resources/usr/bin/ingestion-report.py"
)


def receipt(version_id: str) -> dict:
    """The fields of a receipt that the report reads, for a rejected dataset."""
    return {
        "dataset_version_id": version_id,
        "dataset_id": f"dataset-of-{version_id}",
        "recipe": "v2",
        "admitted": False,
        "reason": "no cell passes the filters",
        "source_filesize": 10,
        "census2_dataset_writer_version": "0",
        "anndata_version": "0",
        "zarr_version": "0",
    }


def run_report(
    tmp: Path, manifest_ids: list[str], receipt_ids: list[str]
) -> subprocess.CompletedProcess[str]:
    """Write the manifest and the receipts into `tmp`, then run the script there."""
    # A blank line in the manifest is not a dataset, as in main.nf.
    lines = [
        json.dumps({"dataset_version_id": v, "dataset_id": f"dataset-of-{v}"})
        for v in manifest_ids
    ]
    (tmp / "manifest.jsonl").write_text("\n\n".join(lines) + "\n")
    for version_id in receipt_ids:
        (tmp / f"{version_id}.json").write_text(json.dumps(receipt(version_id)))
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            *[f"{v}.json" for v in receipt_ids],
            "--manifest",
            "manifest.jsonl",
            "--out",
            "report.json",
        ],
        cwd=tmp,
        check=False,
        capture_output=True,
        text=True,
    )


class IngestionReportTest(unittest.TestCase):
    def test_lists_every_manifest_dataset_and_names_the_one_with_no_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            done = run_report(tmp, ["a", "b", "c"], ["c", "a"])
            # Nextflow publishes nothing from a failed task, so the script
            # exits 0 and the report of this run publishes.
            self.assertEqual(done.returncode, 0, done.stderr)
            report = json.loads((tmp / "report.json").read_text())

        self.assertEqual(report["datasets"], 3)
        self.assertEqual(report["not_admitted"], 2)
        self.assertEqual(report["no_receipt"], ["b"])
        per_dataset = report["per_dataset"]
        self.assertEqual(
            [d["dataset_version_id"] for d in per_dataset], ["a", "b", "c"]
        )
        self.assertEqual(per_dataset[0]["receipt"], receipt("a"))
        self.assertEqual(per_dataset[2]["receipt"], receipt("c"))
        self.assertNotIn("failure_reason", per_dataset[0])
        self.assertIsNone(per_dataset[1]["receipt"])
        self.assertEqual(per_dataset[1]["dataset_id"], "dataset-of-b")
        self.assertIn("wrote no receipt", per_dataset[1]["failure_reason"])
        self.assertIn("NO RECEIPT b", done.stderr)

    def test_leaves_out_a_receipt_of_a_dataset_outside_the_manifest(self):
        # One output directory can hold the receipts of two manifests.
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            done = run_report(tmp, ["a"], ["a", "z"])
            self.assertEqual(done.returncode, 0, done.stderr)
            report = json.loads((tmp / "report.json").read_text())

        self.assertEqual(report["datasets"], 1)
        self.assertEqual(report["not_admitted"], 1)
        self.assertEqual(report["source_bytes"], 10)
        self.assertEqual(
            [d["dataset_version_id"] for d in report["per_dataset"]], ["a"]
        )
        self.assertIn("left out 1 receipts", done.stderr)


if __name__ == "__main__":
    unittest.main()
