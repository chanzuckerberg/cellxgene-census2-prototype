"""Tests for the store format's `obs` schema, which the writer and the SDK share."""

import subprocess
import sys
from pathlib import Path

from census2_sdk import store_format


def test_the_store_format_imports_only_the_standard_library() -> None:
    """The writer and the SDK import the store format, so it holds no dependency.

    The test loads the module file alone, in a new interpreter, so that the package's
    own imports do not count.
    """
    path = Path(store_format.__file__)
    code = (
        "import importlib.util, sys\n"
        f"spec = importlib.util.spec_from_file_location('sf', {str(path)!r})\n"
        "module = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(module)\n"
        "print(sorted(m for m in sys.modules if m.split('.')[0] in\n"
        "    {'anndata', 'numpy', 'pandas', 'pyarrow', 'narwhals', 'zarr', 'census2_sdk'}))\n"
    )
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "[]"


def test_the_names_follow_from_the_annotations() -> None:
    names = list(store_format.Obs.__annotations__)
    assert [name for name, _ in store_format.OBS_COLUMNS] == names
    assert list(store_format.KINDS) == names
    assert names[0] == store_format.DATASET_ID_COLUMN
    assert store_format.MULTIVALUED == {"disease", "disease_ontology_term_id"}
    types = dict(store_format.OBS_COLUMNS)
    assert {types[c] for c in store_format.MULTIVALUED} == {
        store_format.ColType.CATEGORY
    }
    assert types["is_primary_data"] is store_format.ColType.BOOL
    assert types["observation_joinid"] is store_format.ColType.STRING
    assert types["nnz"] is store_format.ColType.INT64
    assert types["raw_sum"] is store_format.ColType.FLOAT64
