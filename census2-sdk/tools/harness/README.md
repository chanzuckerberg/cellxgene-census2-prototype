# The validation harness

Census 1 is the oracle. The harness records its answer to a fixed set of queries, asks a
stack under test the same queries, and reports every difference. The Census 2 SDK is
the stack under test. This directory holds the harness pieces that the SDK's run needs.

| File | Role |
| --- | --- |
| `corpus.py`, `query_values.json` | 16 entries, 74 bound queries over the seven experiments, with pinned filter values |
| `oracle_runner.py`, `requirements-oracle.lock`, `snapshot_manifest.json` | Records the Census 1 answers in the canonical form |
| `canonical.py` | The canonical result form: rows by identity, decoded categoricals, sorted CSR, `.npy` parts, a digest |
| `comparator.py` | The diff between two canonical results. Its corruption suite is `tests/test_harness.py` |
| `sdk_adapter.py` | Answers a bound query through the Census 2 SDK, or names why the SDK cannot |
| `compare_stacks.py` | Runs the corpus through the SDK, compares with the recorded Census 1 answers, and names the component that owns each finding |

Not in this repository: the fixture reader over converted TileDB data (`zarr_adapter.py`,
`make_fixtures.py`, and the fixture driver of the same name as `compare_stacks.py`), the
benchmark rig, and the catalog prototype. The writer's stores and the SDK replace the
first group.

## The pins

| What | Pin | Where recorded |
| --- | --- | --- |
| Census release | `2025-11-08`, the last LTS build | `query_values.json`, `_source` |
| `cellxgene-census` | 1.18.0 | `requirements-oracle.lock` |
| `tiledbsoma` | 1.15.3, the builder's pin | `requirements-oracle.lock` |
| `anndata` | 0.13.2 | `requirements-oracle.lock` |
| Python | 3.12 | this page |
| Query corpus | v1.1, 16 entries, 74 bound queries | `corpus.py` |
| Snapshot bound | 3 datasets per experiment: the 3 smallest, or the human pick below | `snapshot_manifest.json` |

Every serialized result records the release, its URI, the package versions, and the
corpus version in its `manifest.json`. A result thus names the oracle that produced it.

## Produce the oracle snapshot

Reads are anonymous. From `census2-sdk/tools/`:

1. `python3.12 -m venv harness/.venv-oracle`
2. `harness/.venv-oracle/bin/pip install -r harness/requirements-oracle.lock`
3. `harness/.venv-oracle/bin/python -m harness.oracle_runner run`. This writes
   `harness/oracle_snapshot/`, one directory per query with `manifest.json` and `.npy`
   parts, about 13 GB in total.
4. `harness/.venv-oracle/bin/python -m harness.oracle_runner run --verify` executes
   every query again and compares the result digests. The last line must read
   `PASS: 0 digest mismatches`.

The snapshot is not committed. For corpus v1.1, steps 3 and 4 gave 74 of 74 identical
digests on 2026-10-02 from a clean environment on one host. That run proves the steps and
the pins on that host. 64 of the 74 digests equal those of v1.0. The 10 others are the
human queries that the new human sample changes.

A presence result holds the matrix in the row order and the column order of Census 1. It
also holds the `dataset_id` of each row and the `feature_id` of each column. The seven
presence results got these labels on 2026-11-19, and their digests changed. Their matrix
arrays are byte-equal to those of 2026-10-02. To add the labels to an older snapshot, do
step 3 with `--only presence_matrix`.

`snapshot_manifest.json` is committed. A change to the dataset sample can change the digest
of every clamped query, so regenerate it (`oracle_runner build-manifest`) only with a
corpus version bump.

## The human sample of corpus v1.1

The human clamp sample comes from the 103 stores of the first SDK run.
`bulk-ingest-nf/manifests/` lists their datasets: 100 human datasets sampled from release
2025-11-08, and the three datasets of this sample. The three datasets let the
silent-failure entries select cells on both stacks:

| Dataset | Cells | Reason |
| --- | --- | --- |
| `5b25a46f-f1cf-4caa-9e10-6ab81dfe9174` | 12,822 | The only one of the 103 with a multi-valued disease. All its cells are primary data. |
| `6e00ccf7-0749-46ef-a999-dba785630d52` | 5,499 | Primary data with brain or lung cells |
| `62315937-e268-4fa5-a032-8f7d776f3a3f` | 4,778 | The control: the SDK and Census 1 agreed on every value of this dataset |

To rebuild the manifest with this pick:

```sh
harness/.venv-oracle/bin/python -m harness.oracle_runner build-manifest \
  --pick census_data/homo_sapiens=5b25a46f-f1cf-4caa-9e10-6ab81dfe9174,6e00ccf7-0749-46ef-a999-dba785630d52,62315937-e268-4fa5-a032-8f7d776f3a3f
```

The other six experiments keep the 3 smallest datasets. Four human pins in
`query_values.json` come from the Census 1 cells of this sample, and their `_cells`
counts are counts within the sample. The other human pins (the assay, the genes, and the
colliding feature name) keep their v1.0 values.

- `cell_type_ontology_term_id` is the cell type that the most datasets hold, then the most cells.
- `tissue_general_ontology_term_id` follows the same rule.
- `dataset_id` is the control dataset.
- `disease_ontology_term_id` is one term of the multi-valued disease. Census 1 compares the
  whole string. `disease_ontology_term_id_matches` thus lists every joined value in the
  sample that holds the term, and the corpus filter selects those values. A stack with
  membership semantics takes the bare term.

No dataset of the sample holds vasculature cells, so `documented_narrow` selects no cells
on either stack. The steps of the previous section produce the whole v1.1 snapshot, 74
results. To regenerate the human results only, add `--only census_data/homo_sapiens`.

## Run the SDK against Census 1

`compare_stacks.py` reads the catalog of the stores under test and the oracle snapshot.
The recorded run, `results/sdk_vs_census1.json`, reads the 1,258 human and mouse stores of
Census 1 LTS `2025-11-08`, and it holds the SHA-256 of its catalog.
`bulk-ingest-nf/tools/census1-sample.py --limit 0` writes the manifest of these datasets.
`build_catalog.py` builds each catalog row from the summary record of a store, so it refuses
a store without one. `obstore` reads S3 credentials from the environment. To regenerate the record, from
`census2-sdk/tools/`:

```sh
eval "$(aws configure export-credentials --profile <profile> --format env)"
export AWS_REGION=<region>
../.venv/bin/python build_catalog.py s3://bucket/prefix/ /tmp/catalog.parquet
../.venv/bin/python -m harness.compare_stacks /tmp/catalog.parquet --out results/sdk_vs_census1.json
```

The driver prints one line for each query:

| Status | Meaning |
| --- | --- |
| `pass` | No finding, other than the expected differences below |
| `fail` | At least one other finding. The first five follow the line. |
| `vacuous` | Both results have zero cells, and each finding is an expected difference. For a `get_var` query, neither side holds a gene. For a presence query, neither side holds a dataset. The expected differences stay on record. |
| `unsupported` | The SDK cannot express the query. The line names the reason and the component that adds what the query needs. An unsupported query does not fail the run. |
| `skip` | The catalog holds no store of the experiment's clamp sample |

The adapter translates equality and membership clauses on the `obs` columns into an SDK
selector, and adds the clamp as a `dataset_id` term. A clause on a boolean column, such as
`is_primary_data == True`, becomes the bare ref, or its negation for `False`. A `get_obs` query asks the SDK for the
columns that the oracle runner asks Census 1 for. A `get_var` query has no clamp, as in the
oracle runner. The adapter does not yet translate a numeric or `!=` clause, so such a query
is unsupported. A column outside the store format, and a clause that the kind of its column
does not take, such as `nnz == 'many'`, are also unsupported.

A var filter is a conjunction of equality and membership clauses on the columns of `var`.
The adapter gives its selector to `get_var`, and the SDK selects the genes. For a
`get_anndata` query, the adapter gives the `feature_id`s of these genes to the SDK as
`var_ids`.

When a query selects no cell, each stack returns a result with zero rows. The driver
compares the two results as it compares any other pair. Thus a column or a type that only
one side holds fails the query.

A presence query has no clamp either, so the SDK's `get_presence_matrix` opens every store
of the organism. The adapter reads 32 stores at the same time (`PRESENCE_WORKERS`). The
driver compares the two matrices by label: a row is a dataset, and a column is a gene.

- Census 1 holds a row for each dataset of the release. A row without a gene is a dataset
  of another experiment, and the driver removes it.
- A dataset that only one side holds fails the query. No rule excuses a catalog that holds
  only a part of the release.
- The driver compares the values on the datasets that both sides hold.

The SDK's `var` is the whole pinned reference, and the comparator compares no X value
while the gene sets differ. The driver thus restricts both sides to the shared genes. A
Census 1 gene that the SDK does not hold fails the query. In a presence result, a gene
that only the SDK holds has no Census 1 column. The driver thus requires that no dataset
measured such a gene, and a measured value in it fails the query. The recorded run finds
no such gene. Each finding names the component that owns it (the `OWNERS` table in
`compare_stacks.py`).

### Expected differences

A finding in this list stays on record with its reason, and it does not fail the query.
Each entry holds in one direction only. For example, a `feature_version` column that only
Census 1 holds is a failure. `EXPECTED` and `FLOAT32_SUMS` in `compare_stacks.py` are the
list.

| Finding | Direction | Reason | Until |
| --- | --- | --- | --- |
| The genes of the pinned reference that the Census 1 build lacks (17,397 human, 24,933 mouse) | SDK only | The SDK's `var` is the whole pinned reference | Permanent |
| `var.feature_version` | SDK only | The SDK keeps this column of the pinned reference | Permanent |
| `var.nnz`, `var.n_measured_obs` | Census 1 only | Corpus aggregates. The release builder writes them to the `var` of the presence store of a release. It sums `nnz` from the per-gene nnz files, and it sums `n_measured_obs` from the cell counts of the datasets that measured the gene. The SDK does not put them in `var`. | Temporary |
| `obs.raw_sum`, `obs.raw_mean_nnz` values | Both | The Census 1 build summed float32 counts in float32, so it rounds a row sum above 2^24. The writer keeps the exact sum. | Permanent |

The driver accepts a `raw_sum` or `raw_mean_nnz` finding only when three conditions hold
for every cell that differs. The `raw_sum` of the cell differs too, its exact row sum is
above 2^24, and its relative difference is at most 1e-6. For `raw_mean_nnz`, both sides
also hold the same `nnz`, and each mean equals the `raw_sum / nnz` of its own side. The
comparator names only the first cell that differs, so the driver checks all of them.
Over the 1,258 stores of Census 1 LTS `2025-11-08`, 385 cells differ, and the largest
relative difference is 1.7e-7.

The rounding comes from the scipy version of the Census 1 build. The Census 1 builder calls
`raw_X.sum(axis=1, dtype=np.float64)`, but scipy before 1.18 applies `dtype` after the sum
([scipy#24496](https://github.com/scipy/scipy/pull/24496)). A float32 `raw_X` thus adds in
float32. With scipy 1.18 or later, the same call returns the exact sum.

This rule explains the Census 1 value only, and it accepts the SDK value as the exact sum.
The round-trip check of the reconciliation job verifies that value. For every cell, it
computes `raw_sum`, `nnz`, `raw_mean_nnz`, and `raw_variance_nnz` again from the source
counts, and it compares them exactly with the store. The harness cannot do this itself,
because a query that selects genes returns part of each row.

## Scope limits

- The top-level SDK accessors do not reach the spatial experiments. A spatial
  `get_anndata` query runs through `experiment.axis_query` on the same handle, and a
  spatial `obs`, `var`, or presence read goes to the SOMA object directly. Each
  `manifest.json` records which path ran.
- An obs-filtered query is clamped to the manifest's datasets. A full-corpus X read is
  the benchmark rig's subject.
- The deferred corpus entries (identity coordinates, spatial scenes) have no oracle
  serialization. They wait on decision 7 of the design record and on the spatial
  representation (design 6.3).
- The filters are TileDB-SOMA `value_filter` strings. The Census 2 SDK takes a selector.
  Its adapter answers the entries it can translate and reports the rest as unsupported.
