"""The format of a Census 2 store: the names and records that a reader relies on.

A store is an AnnData-Zarr group. This module names what Census 2 adds to that
format, so that the writer and a reader of a store use one definition:

- `DATASET_ID_COLUMN`, the `obs` column that names each cell's dataset.
- `OBS_INDEX`, the name of the index of a store's `obs`.
- `OBS_COLUMNS`, the columns of a store's `obs`, in order, each with its
  `ColType`, and `DERIVED_OBS_COLUMNS`, the ones that the writer computes.
- `MEASURED_COLUMN`, the `var` column of the dataset's assayed genes.
- The summary record in the root group's attributes, under
  `attrs[SUMMARY_NAMESPACE][SUMMARY_KEY]`: `SummaryRecord`, `SUMMARY_VERSION`,
  and `validate_summary`, which raises `SummaryRecordError`.
- `gene_nnz_name`, the name of the per-gene nnz file next to a store, and
  `GENE_NNZ_VERSION`, the version in that name.

The module imports only the standard library, so a reader could depend on it
without the writer's dependencies. The package re-exports these names. The SDK
repeats some of them today, because it does not depend on the writer.
"""

from enum import Enum
from typing import TypedDict, cast

# Where the summary record is: a key of the root group's attributes, and a key
# under it. The namespace keeps the record clear of anndata's own attributes.
SUMMARY_NAMESPACE = "cellxgene-census2"
SUMMARY_KEY = "summary"

# The format of the summary record. Raise it when a field changes meaning or
# goes away. A reader refuses a version that it does not know.
SUMMARY_VERSION = 1

# The `obs` column that names each cell's dataset. `build` adds it after
# harmonization, so a cell keeps its dataset when stores are concatenated.
DATASET_ID_COLUMN = "dataset_id"

# The name of the index of a store's `obs`. The index holds the
# `observation_joinid` of each cell, as strings, and it is the one string array
# that a store holds for each cell. With `DATASET_ID_COLUMN`, it is the cell key
# (design 1.6). A store holds no source cell name, such as a barcode.
OBS_INDEX = "observation_joinid"


class SummaryRecord(TypedDict):
    """The facts about a store that a catalog needs, held in the store.

    The store holds everything else that a catalog reads, such as the organism
    and the curation schema version in `uns`, so the record does not copy it.
    """

    version: int
    dataset_id: str
    dataset_version_id: str
    # The label of the gene reference in the store's `var`, as in
    # `genes.REFERENCES`, for example "GENCODE v48".
    gene_reference_version: str


class SummaryRecordError(ValueError):
    """A summary record that is malformed: a missing, unknown, or wrongly typed field."""


def validate_summary(obj: object) -> SummaryRecord:
    """Return `obj` as a summary record, or raise `SummaryRecordError` saying why not.

    A summary record is read from a store, which is external input, so its type is
    checked here at run time and not only asserted. The record must have exactly
    the fields of `SummaryRecord`, `version` must be `SUMMARY_VERSION`, and the
    other fields must be strings that are not empty.
    """
    if not isinstance(obj, dict):
        raise SummaryRecordError(
            f"a summary record is a JSON object, not {type(obj).__name__}"
        )
    fields = set(SummaryRecord.__annotations__)
    if set(obj) != fields:
        missing, extra = sorted(fields - set(obj)), sorted(set(obj) - fields)
        raise SummaryRecordError(
            f"summary record fields: missing {missing}, unknown {extra}"
        )
    version = obj["version"]
    if type(version) is not int or version != SUMMARY_VERSION:
        raise SummaryRecordError(
            f"summary record version {version!r}; this package reads {SUMMARY_VERSION}"
        )
    for field in sorted(fields - {"version"}):
        if not isinstance(obj[field], str) or not obj[field]:
            raise SummaryRecordError(
                f"summary record {field} is {obj[field]!r}, not a string"
            )
    return cast("SummaryRecord", obj)


# Raise it when the values or the format of the per-gene nnz file change. The
# new files then get new names, and the stores stay as they are.
GENE_NNZ_VERSION = 1


def gene_nnz_name(dataset_version_id: str) -> str:
    """The name of the per-gene nnz file of a store (design 3.4).

    The file is next to `<dataset_version_id>.zarr`, and is not part of the
    store. It is one `.npy` array of `int64` in `var` order. For each gene, the
    array holds the number of cells with a nonzero count.
    """
    return f"{dataset_version_id}.gene_nnz.v{GENE_NNZ_VERSION}.npy"


class ColType(Enum):
    """The type of a store column, which a reader can rely on in every store.

    It is the store format's contract, not a pandas dtype. Each comment says how
    pandas holds the type.
    """

    # A pandas categorical whose categories are strings: the observed values,
    # sorted, with no unused category.
    CATEGORY = "category"
    # NumPy bool.
    BOOL = "bool"
    # NumPy int64.
    INT64 = "int64"
    # NumPy float64.
    FLOAT64 = "float64"


# The columns of a store's `obs`, in Census 1's order: `dataset_id`, the columns
# that Census 1 copies from every CxG h5ad, the `tissue_general` pair, and five
# statistics of the counts. A store holds no other `obs` column yet.
# `observation_joinid` is the index of `obs` (`OBS_INDEX`), so it is not a
# column. Census 1 also writes `soma_joinid`, a corpus-wide number that a store
# for one dataset cannot assign. No value is null.
OBS_COLUMNS: tuple[tuple[str, ColType], ...] = (
    (DATASET_ID_COLUMN, ColType.CATEGORY),
    ("assay", ColType.CATEGORY),
    ("assay_ontology_term_id", ColType.CATEGORY),
    ("cell_type", ColType.CATEGORY),
    ("cell_type_ontology_term_id", ColType.CATEGORY),
    ("development_stage", ColType.CATEGORY),
    ("development_stage_ontology_term_id", ColType.CATEGORY),
    ("disease", ColType.CATEGORY),
    ("disease_ontology_term_id", ColType.CATEGORY),
    ("donor_id", ColType.CATEGORY),
    ("is_primary_data", ColType.BOOL),
    ("self_reported_ethnicity", ColType.CATEGORY),
    ("self_reported_ethnicity_ontology_term_id", ColType.CATEGORY),
    ("sex", ColType.CATEGORY),
    ("sex_ontology_term_id", ColType.CATEGORY),
    ("suspension_type", ColType.CATEGORY),
    ("tissue", ColType.CATEGORY),
    ("tissue_ontology_term_id", ColType.CATEGORY),
    ("tissue_type", ColType.CATEGORY),
    ("tissue_general", ColType.CATEGORY),
    ("tissue_general_ontology_term_id", ColType.CATEGORY),
    ("raw_sum", ColType.FLOAT64),
    ("nnz", ColType.INT64),
    ("raw_mean_nnz", ColType.FLOAT64),
    ("raw_variance_nnz", ColType.FLOAT64),
    ("n_measured_vars", ColType.INT64),
)

# The writer computes these columns. Each other column copies the source.
DERIVED_OBS_COLUMNS = frozenset(
    {DATASET_ID_COLUMN, "tissue_general", "tissue_general_ontology_term_id"}
    | {"raw_sum", "nnz", "raw_mean_nnz", "raw_variance_nnz", "n_measured_vars"}
)

# The dataset's assayed genes. `X` cannot show them, because an unmeasured gene is 0.
# It is the only part of `var` that differs between stores of one organism.
MEASURED_COLUMN = "measured"
