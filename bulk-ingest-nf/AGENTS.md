# census2-bulk-ingest

Bulk ingestion of CELLxGENE Discover datasets into Census 2 stores, as a Nextflow pipeline.

`README.md` covers what it does and how to run it. The repository root `AGENTS.md` gives the
Census 2 tentpoles and the documentation policy. This file records the sharp edges: what cost us
effort to find, and what is easy to catch again.

## Python style

See the repository root `AGENTS.md`. Every script here is glue, so ruff applies and `mypy --strict`
does not.

## Seams

The `census2-dataset-writer` package decides whether a dataset is admitted and what a store
contains; its README and module docstring cover the three decisions and their stubs, and its
`AGENTS.md` has the anndata and zarr sharp edges. Read those before changing how a store is
written.

`cxg-ingest.py` handles what running that package as a pipeline needs: fetching the source,
publishing, and the receipt. It also saves the per-gene nnz file of a store next to the store, under
the name that the writer package gives. It gives the writer the dataset's identifiers from the manifest
record, and the writer puts the facts about a store into the store, in its summary record. The
receipt is the pipeline's run log. Only `ingestion-report.py` reads it, and the catalog reads the
store. For an admitted dataset, the receipt holds a copy of the summary record, so that the report
opens no store. The receipt's shape is `census2_dataset_writer.Receipt`, and its store-level facts
come from `census2_dataset_writer.provenance`, so the script that writes a receipt and the script
that reads one agree on it. Policy that a caller might choose lives in the configuration rather than
in function arguments, so there is one place to look.

These arrangements suit the harmonization steps that exist: the `obs` projection and the gene
projection. Expect to revisit them when more steps are known, particularly if a step needs data
that the current read order does not fetch.

## Sharp edges: upstream data

The source bucket is `s3://dataset-assets-public-prod/<dataset_version_id>.h5ad` in `us-west-2`.
The public CloudFront URL uses the same key. The bucket refuses anonymous reads and belongs to
another AWS account. Its policy grants at the account level rather than to named roles, so a
HealthOmics run role reads it. Evidence for the name is `backend/scripts/mirror_s3_data.sh` in the
`single-cell-data-portal` repository; elsewhere in that repository it is a deployment secret.

Nothing in the chain publishes a content hash. The Discover API gives `filesize`, and the S3 ETag
is multipart for most objects. File size is the only integrity check, and the ingest step asserts
it.

Each CxG schema version is a complete, separately versioned copy of the corpus. A migration gives
every dataset a new `dataset_version_id`, so it invalidates every output keyed on one. Budget for
a full reconversion at each schema release.

The superseded versions stay in the source bucket under their own `dataset_version_id`. The
curation API's `/curation/v1/datasets/<dataset_id>/versions` gives their metadata. A manifest can
therefore pin an older generation. The prototyping manifest pins the 7.0.0 versions that Census 1
LTS `2025-11-08` holds.

Each Census 1 release also keeps its own copy of each h5ad in a public bucket, keyed by
`dataset_id`. For each of the 1086 human datasets in `2025-11-08`, that copy and the Discover
version have the same size. `tools/census1-sample.py` asserts this for each record it writes.

`cellxgene-census` needs tiledbsoma, and tiledbsoma 2.3.0 publishes no wheel for Python 3.14. The
script's uv header therefore bounds Python below 3.14. Without the bound, uv selects 3.14 and tries
a source build, which fails.

`census2_dataset_writer.project_obs` projects `obs` onto `census2_dataset_writer.OBS_COLUMNS`. The
schema holds `dataset_id`, 18 CxG columns that Census 1 copies, the `tissue_general` pair, and
five statistics of the counts. Each column has a fixed type. The source `observation_joinid`
becomes the index of `obs`, and the store holds no source cell name. `add_tissue_general` and
`add_obs_stats` compute the derived columns. Every other source column goes. The receipt names them
in `dropped_obs_columns`, and the run report counts the datasets that drop any, which is most of
them. The round-trip check requires exactly the schema's columns, in order, each of its type. The
values must be the source's values, the roll-up of the source's tissue terms, and the summary
record's `dataset_id`. The check computes the Census 1 statistics again from the kept source counts,
with its own code, and requires equal values. The `measured` column of `var` must mark exactly the
kept source features.

`census2_dataset_writer.cell_mask` applies the Census 1 cell filters (tissue type, assay, primary
data on a spatial assay), and the store keeps only the cells that pass. The receipt counts the cells
that each filter drops in `dropped_cells`, and the run report totals them. The round-trip check
finds each store cell in the source by its `observation_joinid`. That value is the index of the
store's `obs` and a column of the source `obs`. The number dropped must equal the receipt's total,
and the check does not apply the filters itself. The `observation_joinid` is the only link from a
store cell to its source cell, because a store holds no source cell name, such as a barcode. On
Census 1 LTS `2025-11-08`, the filters drop
32,069 cells from 6 of 1,258 datasets. Each of the 6 stores then holds the Census 1 cell count.

A breadcrumb for when the projection carries more columns, for example the perturbation fields that
schema 7.1.0 adds, or author columns: some datasets name an `obs` column with a `/` in it, and Zarr
gives `/` its path meaning, so the write fails on that column. The names seen are clinical units
(`SCr_(mg/dl)`, `eGFR_(ml/min/1.73m2)`), compound cell types (`T/NK_cycling`), and deconvolution
factors (`q05_spot_factorsStem-like/TA`); the last two are cell2location output on Visium datasets,
one column per cell type. 6 of 100 randomly sampled human datasets held one, 1 or 2 columns out of
60 to 102. The schema's column names hold no `/`, so the problem does not arise now. The slashes
measured were all in `obs`, and the store's `var` is the pinned gene reference, so a `/` in a
source `var` column does not reach the store.

The writer sorts the cells of a store by cell type, then tissue, assay, disease, and donor
(`census2_dataset_writer.cell_order`). A cell thus has another position in the store than in the
source. The round-trip check compares every value of a cell by its `observation_joinid`. The check
sorts the source `obs` with its own code, and the store must hold the cells in that order.

`census2_dataset_writer.project_genes` puts the counts (`raw/X`, else `X`) in the store's `X`, on
the pinned gene reference. The store has no `raw`. The store's summary record holds
`gene_reference_version`. The receipt records the dropped non-gene features in
`dropped_var_features`. Thus the round-trip check does not compare the matrix
byte for byte. It reads the source counts and the store's `X` one time each, one block of rows at
a time. It reduces each cell to a 64-bit digest of its nonzero values and their reference
positions, and compares the digests by `observation_joinid`. A failure names the cells whose
digests are not equal. It does not name the genes. A gene that is not in the reference fails the task, because the writer does not
map genes across reference versions.

Part of the same breadcrumb: anndata 0.12 added a `disallow_forward_slash_in_h5ad` setting, on by
default, so anndata also refuses to *write* such a name to an h5ad. The corpus datasets that carry
one predate it. A test fixture that needs one must turn the setting off; zarr has no equivalent
opt-out, because there the restriction belongs to the format.

Peak memory depends on the encoding of the matrix that the store holds. The store's `X` holds the
counts: `raw.X` when the source has `raw`, else `X`. Census 1 reads the same matrix. Some datasets
also hold a dense matrix beside sparse counts, for example a dense normalized `X` beside a sparse
`raw.X`. The writer does not read that dense matrix. Of the 1086 human datasets in Census 1 LTS
`2025-11-08`, 9 hold a dense `X` beside a sparse `raw.X`, and none holds dense counts.

The DNA methylation datasets (snmC-seq) hold dense counts: `X` is dense, and there is no `raw` and
no `layers`. The cell filters reject them on their assay. No methylation assay is on the assay
allowlist, so `census2_dataset_writer.cell_mask` keeps no cell, and `build` rejects the dataset
before it reads `X`. Of 2228 datasets, 53 have no allowed assay, and 18 dense datasets are among the
53. The criterion is the assay and not the encoding, so the writer accepts a dataset that holds
dense counts on an allowed assay.

The memory request is still `size * 2.5` for every dataset. On the prototyping manifest, the
largest peak was 4.0 GiB, on a 16.4 GiB h5ad, and no task used more than 40% of its reservation.
If you tune the request, start from the measured fit for sparse counts: peak is about
`0.90 GiB + 0.20 * filesize`.

The disk request is `size * 3.5`, with a minimum of 8 GB. A task holds the staged h5ad, the local
files of the writer's sort, and the store when the workflow publishes it. On three datasets of 0.2
to 9.7 GB, the sort files took 1.6 to 1.7 times the size of the h5ad. The store took 0.4 times. The
task gives the writer its working directory for the sort files, so the disk request covers them.

## Sharp edges: Nextflow

`publishDir` with `mode: 'move'` removes the file from the work directory, so a downstream process
that consumes the same output then fails. The store moves and the receipt is copied, because
`REPORT` reads the receipt.

A `publishDir` `enabled:` value must be a static expression; only `path:` accepts a closure.
`file()` is unavailable to the configuration parser. A top-level `def` in a module `.nf` parses as
a process directive. Normalizing a parameter in `nextflow.config` does not work, because
command-line and params-file overrides apply after the configuration is evaluated.

A task that writes outside its work directory is a side effect Nextflow does not track, and a
mistake there discards stores while every task reports success. The store is therefore a declared
optional directory output: Nextflow publishes it for a local destination, and the task writes it
for a remote one, where `verify_written` covers the untracked write.

A constraint that only one execution profile has is better as a declared parameter than as
something the workflow infers. `params.remote_outdir_required` travels with the profile and can be
tested without the platform; inferring it from the profile name was untestable.

Nextflow publishes nothing from a failed task. A task that must report a failure downstream
therefore exits 0 and records the failure in its output: `cxg-ingest.py` exits 0 on a failed
round-trip check, and `REPORT` fails the run. A non-zero exit would hide the receipt that names
the failure and stop `REPORT` from running.

That covers a failed check. A task that raises is different. With `errorStrategy = 'finish'`, the
running tasks end but no new task starts, so `REPORT` does not run and the run publishes no
after-action report. A 100 dataset run lost its report to 10 such tasks, and a 103 dataset run
stopped on one `aws s3 cp` that exited 1. As a result, `INGEST` retries any failure once, and an
out-of-memory code up to `maxRetries`, and then ignores the task. The run continues, and `REPORT`
reads the manifest and the receipts that exist.

An ignored dataset has no receipt, and the run still succeeds. The run report lists every dataset of
the manifest with its receipt. For a dataset with no receipt, the report gives a failure reason, and
`no_receipt` names the dataset. Nextflow passes nothing from an ignored task to a later process, so
the reason is one fixed text that says the task failed. The error itself is in the task log, and
`trace.txt` lists each failed attempt as `FAILED` with its exit status.

If every task is ignored, `collect()` emits nothing, so `main.nf` fails the run. The strategy
compares the attempt with `task.maxRetries`, because Nextflow ends the run when the strategy asks
for a retry that `maxRetries` does not allow. `REPORT` keeps `'finish'`, so a failed check still
fails the run.

A task that raises part way through a write leaves a partial store. anndata writes consolidated
metadata last, so the absence of `consolidated_metadata` in the root `zarr.json` identifies one.
The same run left 8 partial stores, and one complete store whose task then failed its check.

An empty manifest gives a successful run that writes nothing: no task runs, `collect()` on an
empty channel emits nothing, and `REPORT` is skipped. `main.nf` fails early instead.

Nextflow escapes a `path` value when it renders it into a task script, and renders every other
value verbatim. A `path` input therefore goes in bare, and quoting one turns the backslashes
Nextflow added into literal characters. A string is the opposite: quote it, and escape any quote
inside it, or the shell reads it as syntax; a dataset title with an apostrophe fails the task.
`--record` and `--outdir` are strings and are escaped; `--config` and `--refdata` are paths and
are bare. A `script:` block cannot call a helper closure, so the escape is written out at each
use.

nf-test's `--tag` selects tests and cannot exclude them, so a bare `nf-test test` runs the tests
that reach object storage too. Every test carries a tag, and the offline set is `--tag validation`.
A test that checks a validation rule but still starts a task belongs with the integration set,
because starting a task needs Docker. Assert that the tasks were created: asserting only that an
error message is absent also passes when the run fails for another reason. Tests read the pinned
manifest in `tests/fixtures`, so a failure means the code changed rather than the corpus, and they
assert on the receipt, which has to stay correct anyway.

The round-trip check audits its own coverage. Each slot group that the writer reports in
`slots`, and the summary record, must be in `compared` or in `NOT_COMPARED`, or the check fails
with a `coverage` failure. `not_compared` in the receipt lists the groups that the store holds and
the check skipped. A new slot in the writer thus fails the check until the check compares it or
`NOT_COMPARED` names it, and the tests assert `not_compared` rather than each entry of `compared`.

The audit shows that the check compared each slot, not that the store format is right. The check
takes the `obs` schema from `census2_dataset_writer.OBS_COLUMNS`, the same definition that the
writer uses, and no test restates the list. Thus an error in `OBS_COLUMNS`, such as a missing
column, passes the check. Review is what catches it.

CI runs `--tag validation,ingest`, the union of the two tags. `ingest` is a second tag on the
ingest suite so that CI takes those tests without the `s3_//` escape test, which writes to object
storage and proves nothing against a mock. `nf-test list` takes `--tags` rather than `--tag`, and
does not filter the way `test` does.

An ingest test fails intermittently on macOS with `OSError: Cannot call rmtree on a symbolic
link`, raised from `zarr.storage.LocalStore.clear()` when anndata starts a write. Nothing is a
symbolic link. The message comes from `shutil._rmtree_safe_fd`, which raises it when
`os.path.samestat(orig_st, os.fstat(topfd))` is false: a guard against a directory being swapped
between the stat and the open. A Docker Desktop bind mount trips that guard on its own, so the
failure follows no particular test and does not reproduce. It has never appeared in CI, which
runs on Linux. Re-run before investigating.

## Sharp edges: dependency tooling

The dependency set is declared in `census2-dataset-writer/pyproject.toml` and, for the SDK that the
writer depends on, in `census2-sdk/pyproject.toml`. pip cannot install only a project's
dependencies, so the image stages each file beside an empty module, installs both, and a later layer
replaces the modules with the real source. Docker then reuses the large dependency
layer when only the package source changes. Nothing pins an exact version; the bound that matters
is `anndata<0.14`, and every receipt records what wrote a store.

uv and pixi were evaluated, and the image stays on pip. uv makes the Dockerfile simpler but adds
another build tool. pixi works: an image built from a `pixi.lock` ran the pipeline end to end,
locks the Linux and macOS platforms in one file, and removes the apt layer and the AWS CLI
install, because conda-forge carries every dependency here. But its image is larger, it manages
the local environment and CI as well as the image, and every platform must be declared. Reconsider
pixi when a lock file is appropriate, or when dependencies outside Python arrive. Two points are
untested: TLS to real S3 with no apt `ca-certificates`, and whether the environment relocates.

## Sharp edges: AWS HealthOmics and credentials

HealthOmics exports two directories of a Nextflow run. A task publishes files to
`/mnt/workflow/pubdir` with `publishDir`, and HealthOmics exports them to the `pubdir/` prefix of
the run output location. The run report goes there. The engine writes its own files to
`/mnt/workflow/output/`, and HealthOmics exports them to the `output/` prefix, on Nextflow 25.10 and
later. Nextflow's `report.html`, `timeline.html`, and `trace.txt` are engine files, so
`conf/healthomics.config` writes them to `/mnt/workflow/output/`. HealthOmics does not export an
engine file from any other directory, `pubdir` included, and it logs no warning. The trace records
the `peak_rss` and the `realtime` of each task. Nextflow runs `ps` in each task container to collect
them, so the image installs `procps`.

HealthOmics also records the task metrics itself, in the run manifest log: CloudWatch log group
`/aws/omics/WorkflowLog`, stream `manifest/run/<run id>/<uuid>`. It holds one JSON record for each
task, and the `metrics` of a record include `memoryMaximumGiB`, `memoryReservedGiB`, `cpusMaximum`,
and `runningSeconds`. The reservation is larger than the request, because HealthOmics rounds a
request up to the next of 4, 8, 16, 32, and 64 GiB: 5 GiB to 8, and 41 to 64.

HealthOmics validates any parameter whose value looks like an `s3://` URI as an existing input
object, and an output prefix is not one. Pass the destination as `s3_//bucket/prefix`, which the
pipeline normalizes.

HealthOmics selects the Nextflow version from `manifest.nextflowVersion`. It runs an exact
version that it supports, such as `'25.10.0'`. For a range, its documentation gives an order of
preference (23.10.0, 22.04.0, 24.10.8, 25.10.0, 26.04.0), but `'>=24.04'` gave 25.10.0 and not
24.10.8. The pipeline therefore pins an exact version, and CI sets `NXF_VER` to the same version,
so the tests run the engine that HealthOmics runs. `GetRun` gives the version of a run as
`engineVersion`. On 25.10, a `healthomics` profile test failed with `Unknown config attribute
params.container` until the test set `container`, and 26.x ran it without that, so both profile
tests set it.

`start-run` selects a Nextflow profile through `--engine-settings '{"profile": "<name>"}'`. The
HealthOmics documentation says that this works for every Nextflow version it supports. This
pipeline does not use it. Instead, `tools/build-healthomics-bundle.sh` appends
`includeConfig 'conf/healthomics.config'` when it builds the zip. The platform settings are thus
the defaults inside the bundle, and the configuration that a local run reads holds no
HealthOmics-only default. A `start-run` that selects the `healthomics` profile would make that
step unnecessary.

HealthOmics has no boolean parameter type, so every parameter arrives as a string, and a non-empty
string is true in Groovy: `check=false` would switch the check on. Read a boolean parameter
through `.toString().toBoolean()`.

Tasks have no public internet access (`networkingMode: RESTRICTED`). Images must be private ECR
URIs in the same region, and ARM images are unsupported, so build `linux/amd64`.

A profile that resolves credentials with a helper, such as SSO or an external
`credential_process`, cannot work inside a container, because the helper is absent. Mounting the
AWS configuration directory also fails: the CLI then finds the configuration and tries to run a
binary that is not there. Resolve on the host and export with
`aws configure export-credentials --format env`. On HealthOmics and Batch the task role supplies
credentials through the environment, so this matches the deployment target.

Naming a credential variable in the Nextflow `env` scope exports an empty value when the launcher
does not have it, and Nextflow warns once for each empty variable. `-e NAME` in
`docker.runOptions` passes the value through and omits the variable instead.
