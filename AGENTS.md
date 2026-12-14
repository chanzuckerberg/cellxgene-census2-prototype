# chanzuckerberg/cellxgene-census2-prototype

This repository prototypes a successor to [CELLxGENE Discover Census](https://github.com/chanzuckerberg/cellxgene-census), a scRNA data corpus and SDK.

Census 1 reprocesses Discover's scRNA AnnData datasets into one monolithic TileDB structure on Amazon S3. Its client libraries are thin wrappers around TileDB's embedded query engine.

Census 2 replaces the monolithic data structure with an S3 data lake. It also moves from TileDB to AnnData's maturing Zarr materialization. **The tentpoles are: one AnnData-Zarr store per dataset, written independently, composed at query time through a catalog.**

- **One store per dataset.** Each dataset that the Census admits becomes one Zarr store. The store goes into CELLxGENE Discover's asset storage, beside the dataset's other artifacts. Its address is the `dataset_version_id` and the `writer_version`.
- **Independent writes.** We write the stores one dataset at a time. There is no corpus-wide data build. A store depends only on its dataset and the schema version.
- **Harmonization without aggregation.** Cross-dataset queries need harmonized data. We apply some of Census 1's harmonization steps during Zarr ingestion (so a store is *not* merely the Discover h5ad saved in a different format). Ingestion reads only one dataset at a time, so steps that needed corpus-wide aggregates are redesigned or eliminated.
- **Catalog and releases.** The Census owns both. The catalog holds one summary row per dataset. A query uses these summaries to skip irrelevant stores without opening them. A release is a manifest and a catalog snapshot, which together pin the exact dataset versions. Because ingestion does not use corpus-wide aggregates, many releases can pin the same store.
- **Query-time composition.** A query reads the catalog and opens only the stores that survive pruning. It combines those stores through stable cell and gene identity. One store is one access boundary. A private dataset therefore joins the same query as the public corpus as soon as its reader holds a grant, and the data does not move.

## Rough consensus and running code

Beneath those tentpoles, our design and roadmap are subject to iterative refinement with experience and feedback.

When we change an interface, do not add backward-compatibility shims (unless the operator so directs). Instead, update callers and other dependents to the revised interface.

## Python style

Lint and format the Python code with ruff before you commit a change to it. Run it in
this order, and let ruff fix as much as it can before you touch anything yourself:

```bash
./ruff.sh check --fix .     # ruff fixes what it can
./ruff.sh format .
./ruff.sh check .           # then work through what is left, by hand
```

`ruff.sh` runs ruff through `pipx run`, in the version range that `required-version` in the root
`ruff.toml` names. The range pins the minor version of ruff, and it changes only by a commit. We
take the default rules and the default width of ruff, and `ruff.toml` adds one rule (see below). CI
and the local hooks call the same script, so they run the same range. ruff also stops with an error
when another minor version runs.

To move to a new minor version, change the range in `ruff.toml`. Then run the commands and commit
what the new release changes.

Every Python file carries a `.py` extension, the Nextflow module binaries included. Ruff finds
files by extension, so a script without one is skipped without a word. That is also what keeps a
list of files out of the configuration.

**An annotation names a type and not `Any`.** The root `ruff.toml` selects the rule ANN401, and the
SDK settings extend that file. A reader of a signature then sees what a function takes and returns.
Where a value has no narrower type, the annotation keeps `Any` with a `noqa: ANN401` comment that
gives the reason. The tests are exempt.

`ruff format` also reformats the Python blocks inside the markdown files, so expect `README.md` to
appear in the diff.

**A standalone package also type-checks under `mypy --strict`.** `census2-dataset-writer` is one;
the Nextflow scripts are not. The line is what a caller can depend on. A package publishes an API,
so its types are part of the contract, and it ships a `py.typed` marker to say so. The scripts are
glue around `argparse` and `subprocess`, read top to bottom, and imported by nothing, so annotating
them would cost more than it catches.

```bash
cd census2-dataset-writer && pip install -e ../census2-sdk -e '.[dev]' && mypy
```

The settings live in the package's own `pyproject.toml` rather than in a repository-wide file, so
run mypy from the package directory: from anywhere else it finds no configuration and silently
drops `strict`. It also needs an environment where the package's dependencies are installed, so it
cannot run isolated the way the ruff commands do.

**Local hooks run these checks before a commit.** Install the hooks of `.pre-commit-config.yaml`
with `prek install` or `pre-commit install`. The ruff hooks run the `check --fix` and `format`
commands above on each commit. The mypy hooks run
from a package directory when a commit adds or changes a file of that package. They need the
environment of the package. Each mypy hook also runs for a change in the other package, because
the writer imports the SDK and the tools of the SDK import the writer. A
commit that only deletes files starts no mypy hook, and CI checks that commit.

## Documentation policy

This policy applies to all project documentation: markdown files, docstrings, and code comments.

- MANDATORY DIRECTIVE: write in the style of ASD-STE100 Simplified Technical English.
- Say what a thing is, what it does, and what it expects, in that order. This rule has priority when it conflicts with the STE style.
  - Use the positive form. Write what the code checks or needs. Keep a negative for a real limit that the reader must know.
  - Name the real object, such as a dataset or a store. A placeholder such as "a row" makes the reader ask which one.
  - Keep each sentence to one idea. Two short parallel facts can share a sentence.
  - Write: "Every dataset in the release is expected to carry that version. The SDK checks this when it opens a release, and the release builder checks it when it builds one."
  - Avoid: "The SDK refuses a release with a row that records no version, and the release builder refuses a catalog with such a row."
- Assume the reader has a general background in scRNA bioinformatics. Use the domain terms and acronyms without verbose introduction.
- Disclose complex ideas and designs progressively. The first pass can be simplified, or imperfectly accurate, if it gives a *readable* big picture. Add the necessary details and nuance after it.
- Keep the whole sentence/section/document readable and coherent when you edit it. The smallest correct edit is not always the best edit to make.
- State the current truth as if you knew it from the start. Avoid verbosely documenting the journey there; git retains that history.
- AVOID sentence structures and rhetorical flourishes that intend to elicit human emotional reactions.
- Do not cite or summarize internal documents (the plan, the tracker and its task numbers, the evidence, Notion pages). This rule also applies to the wiki. The repository and the wiki will be public. State the fact or the reason, and cite the design record when a source is necessary.

Humility note: the scverse core team will review this project under a funded collaboration, and the project will eventually open for public consumption. What we write about the capabilities and the performance of scverse dependencies, TileDB-SOMA, and other related projects must be honest. It must also be sensitive to human social dynamics.
