"""The format of a Census 2 store: the names and records that a reader relies on.

A store is an AnnData-Zarr group. This module names what Census 2 adds to that
format, so that the writer and the SDK use one definition:

- `DATASET_ID_COLUMN`, the `obs` column that names each cell's dataset.
- `Obs`, the one definition of the columns of a store's `obs`: a generic class
  with one annotation for each column, in store order. The annotation names the
  kind of the column. `KINDS` gives the kind of each column, `OBS_COLUMNS` gives
  its `ColType`, and `MULTIVALUED` names the columns whose cells join several
  members with `MULTIVALUE_SEP`. `DERIVED_OBS_COLUMNS` names the columns that the
  writer computes.
- `MEASURED_COLUMN`, the `var` column of the dataset's assayed genes.
- The summary record in the root group's attributes, under
  `attrs[SUMMARY_NAMESPACE][SUMMARY_KEY]`: `SummaryRecord`, `SUMMARY_VERSION`,
  and `validate_summary`, which raises `SummaryRecordError`.
- `gene_nnz_name`, the name of the per-gene nnz file next to a store, and
  `GENE_NNZ_VERSION`, the version in that name.

The module imports only the standard library. The census dataset writer imports
it and re-exports these names, so the writer depends on the SDK.
"""

import inspect
from enum import Enum
from types import MappingProxyType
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
    # Plain strings, not categorical.
    STRING = "string"
    # NumPy int64.
    INT64 = "int64"
    # NumPy float64.
    FLOAT64 = "float64"


class Obs[Category, MultiValue, String, Bool, Int64, Float64]:
    """The columns of a store's `obs`, in store order, each annotated with its kind.

    The order is Census 1's: `dataset_id`, the columns that Census 1 copies from
    every CxG h5ad, the `tissue_general` pair, and five statistics of the counts. A
    store holds no other `obs` column yet. Census 1 also writes `soma_joinid`, a
    corpus-wide number that a store for one dataset cannot assign. No value is null.

    Each annotation is a type parameter that names the kind of the column:

    - `Category`: labels, such as `tissue`. The store holds a categorical column.
    - `MultiValue`: labels that join several members with `MULTIVALUE_SEP`, such as
      `disease`. The store holds a categorical column of the joined values.
    - `String`: distinct strings, such as `observation_joinid`.
    - `Bool`, `Int64`, and `Float64`: NumPy values of that type.

    A layer that needs an object for each column binds the type parameters to its
    own classes. A type checker then gives each attribute the class of its kind.
    The class defines no operator, and the names below follow from its annotations.
    """

    dataset_id: Category
    assay: Category
    assay_ontology_term_id: Category
    cell_type: Category
    cell_type_ontology_term_id: Category
    development_stage: Category
    development_stage_ontology_term_id: Category
    disease: MultiValue
    disease_ontology_term_id: MultiValue
    donor_id: Category
    is_primary_data: Bool
    observation_joinid: String
    self_reported_ethnicity: Category
    self_reported_ethnicity_ontology_term_id: Category
    sex: Category
    sex_ontology_term_id: Category
    suspension_type: Category
    tissue: Category
    tissue_ontology_term_id: Category
    tissue_type: Category
    tissue_general: Category
    tissue_general_ontology_term_id: Category
    raw_sum: Float64
    nnz: Int64
    raw_mean_nnz: Float64
    raw_variance_nnz: Float64
    n_measured_vars: Int64


# The kind of each `obs` column, by name, in store order: the name of its type
# parameter in `Obs`. The annotations are objects, because this module does not
# use `from __future__ import annotations`.
KINDS = MappingProxyType(
    {name: kind.__name__ for name, kind in inspect.get_annotations(Obs).items()}
)
# The store type of each kind. A multi-valued column is a categorical of the
# joined values.
_COL_TYPES = {
    "Category": ColType.CATEGORY,
    "MultiValue": ColType.CATEGORY,
    "String": ColType.STRING,
    "Bool": ColType.BOOL,
    "Int64": ColType.INT64,
    "Float64": ColType.FLOAT64,
}
# The columns of a store's `obs`, in store order, each with its `ColType`.
OBS_COLUMNS: tuple[tuple[str, ColType], ...] = tuple(
    (name, _COL_TYPES[kind]) for name, kind in KINDS.items()
)
# Schema 2.4.0 made the `disease` columns multi-valued: a cell holds members joined
# by `MULTIVALUE_SEP`.
MULTIVALUED = frozenset(name for name, kind in KINDS.items() if kind == "MultiValue")
MULTIVALUE_SEP = " || "

# The writer computes these columns. Each other column copies the source.
DERIVED_OBS_COLUMNS = frozenset(
    {DATASET_ID_COLUMN, "tissue_general", "tissue_general_ontology_term_id"}
    | {"raw_sum", "nnz", "raw_mean_nnz", "raw_variance_nnz", "n_measured_vars"}
)

# The dataset's assayed genes. `X` cannot show them, because an unmeasured gene is 0.
# It is the only part of `var` that differs between stores of one organism.
MEASURED_COLUMN = "measured"
