"""The schema of a store's `obs`: its columns, in store order, and the kind of each.

The writer writes these columns, the SDK reads and filters them, and the optional
typed layer (`census2_sdk.typed_columns`) gives each one a typed object. All three
take the columns from this module, and nothing else lists them.

`Obs` is the one definition. It is a generic class with one annotation for each
column, and the annotation is a type parameter that names the kind of the column:

- `Category`: labels, such as `tissue`. The store holds a categorical column.
- `MultiValue`: labels that join several members with `MULTIVALUE_SEP`, such as
  `disease`. The store holds a categorical column of the joined values.
- `String`: distinct strings, such as `observation_joinid`.
- `Bool`, `Int64`, and `Float64`: NumPy values of that type.

A layer that needs an object for each column binds the type parameters to its own
classes, as in `Obs[CategoryColumn, ...]`. A type checker then gives each attribute
the class of its kind. This module defines no operator and imports only the
standard library. Thus the writer and the untyped core of the SDK can use it
without the typed layer.

The other names follow from the annotations of `Obs`:

- `KINDS` maps each name, in store order, to the name of its kind.
- `OBS_COLUMNS` maps each name, in store order, to its `ColType`.
- `MULTIVALUED` names the `MultiValue` columns.
- `DATASET_ID_COLUMN` is the first column, which names each cell's dataset.

`MEASURED_COLUMN` is the `var` column of the dataset's assayed genes.
"""

# Keep the annotations as objects: `from __future__ import annotations` makes them
# strings, and the names below read the type parameters from them.
import inspect
from enum import Enum
from types import MappingProxyType

__all__ = [
    "DATASET_ID_COLUMN",
    "KINDS",
    "MEASURED_COLUMN",
    "MULTIVALUED",
    "MULTIVALUE_SEP",
    "OBS_COLUMNS",
    "ColType",
    "Obs",
]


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


# The store type of each kind, by the name of its type parameter. A multi-valued
# column is a categorical of the joined values.
_COL_TYPES = {
    "Category": ColType.CATEGORY,
    "MultiValue": ColType.CATEGORY,
    "String": ColType.STRING,
    "Bool": ColType.BOOL,
    "Int64": ColType.INT64,
    "Float64": ColType.FLOAT64,
}
# The kind of each column, by name, in store order.
KINDS = MappingProxyType(
    {name: kind.__name__ for name, kind in inspect.get_annotations(Obs).items()}
)

OBS_COLUMNS = MappingProxyType({name: _COL_TYPES[kind] for name, kind in KINDS.items()})
# Schema 2.4.0 made the `disease` columns multi-valued: a cell holds members joined
# by `MULTIVALUE_SEP`.
MULTIVALUED = frozenset(name for name, kind in KINDS.items() if kind == "MultiValue")
MULTIVALUE_SEP = " || "
# The writer adds it first, after harmonization, so that a cell keeps its dataset
# when stores are concatenated.
DATASET_ID_COLUMN = next(iter(OBS_COLUMNS))

# The dataset's assayed genes. `X` cannot show them, because an unmeasured gene is 0.
# It is the only part of `var` that differs between stores of one organism.
MEASURED_COLUMN = "measured"
