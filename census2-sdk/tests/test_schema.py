"""Tests for the `obs` schema, which the writer and the SDK share."""

import subprocess
import sys
from pathlib import Path

from census2_sdk import schema


def test_the_schema_imports_only_the_standard_library() -> None:
    """The writer and both layers of the SDK import the schema, so it holds no dependency.

    The test loads the module file alone, in a new interpreter, so that the package's
    own imports do not count.
    """
    path = Path(schema.__file__)
    code = (
        "import importlib.util, sys\n"
        f"spec = importlib.util.spec_from_file_location('schema', {str(path)!r})\n"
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
    names = list(schema.Obs.__annotations__)
    assert list(schema.OBS_COLUMNS) == names
    assert schema.DATASET_ID_COLUMN == names[0] == "dataset_id"
    assert schema.MULTIVALUED == {"disease", "disease_ontology_term_id"}
    assert {schema.OBS_COLUMNS[c] for c in schema.MULTIVALUED} == {
        schema.ColType.CATEGORY
    }
    assert schema.OBS_COLUMNS["is_primary_data"] is schema.ColType.BOOL
    assert schema.OBS_COLUMNS["observation_joinid"] is schema.ColType.STRING
