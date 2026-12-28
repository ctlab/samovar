Welcome to the SAMOVAR contibution guide! 

Below are listed some guidelines. Please, use pull requests & github issues for the contributions or the  features ideas.

# Contributing to Samovar

Keep changes modular, testable, and consistent with the existing pipeline architecture.

Read [CONSTITUTION.md](CONSTITUTION.md) for the target pipeline behaviour,
data and model boundaries. It distinguishes agreed requirements from
capabilities that are already implemented; complete the relevant contract

design gates before declaring its implementation complete.

## 1. Contracts and modularity

If a pipeline stage is defined by a clear contract and is intended to be interchangeable:

* define the contract explicitly;
* make implementations conform to it;
* test the contract independently;
* make the pipeline import/integration layer consume the contract rather than a specific implementation;
* keep contracts mutually consistent across pipeline stages.

When introducing a new contract, first check whether existing modules already compose or execute such contracts. Extend or refactor those modules instead of creating parallel mechanisms. `samovar tools import … --pytest` normalizes `--type`, looks it up in `GROUP_TO_TESTNODE`, and runs that one `tests/test_tool_contracts.py::test_*_contract` against `--exec-path` (via `--tool` / `--tool-type`) before writing config; for a new type, document in/out in `CONTRACTS`, map the group, add one `test_*_contract` that calls `_skip_if_other_type` and exercises the dest from `_tool_path`, and ship a baseline that passes it.

Put each piece in the directory that already holds that role:

* The inbuilt tool is one script in `src/samovar/baselines/`, plus one row in the existing `BASELINE_TOOLS` dict in `baselines/__init__.py`. Do not add a package or a second registry. That script is what `import --pytest` executes. A small contract may implement the whole tool there. A contract whose algorithm and import choice live in a stage module (`*scorers.py`, `feature_importance.py`, `concordance.py`) keeps a script here that calls that module, the same way `native_feature_importance.py` does.
* The stage module selects that inbuilt script or an imported tool of the same group. Do not add another loader.
* The contract check is the one `test_*_contract` in `tests/test_tool_contracts.py`.
* Further behavior goes in `tests/test_<group>.py`, next to the other `tests/test_*scorers.py` modules. A custom tool used only to show that configuration selects another implementation goes in `tests/data/`.

## 2. Reuse before duplication

Before implementing new functionality, search for existing modules that already provide the required behavior.

Prefer:

```text
existing module → reuse
existing module → minimal refactor → reuse
```

over:

```text
existing behavior → copy → new implementation
```

Do not duplicate pipeline, configuration, tool, model, or contract logic inside a new command.

## 3. Tests

Tests are split into **mandatory** and **optional** suites (`pytest` markers). The default GitHub Actions workflow (`python-package.yml`) runs **mandatory tests only** on pushes to any branch or via `workflow_dispatch`, not on `pull_request`:

```text
pytest -m mandatory
```

Optional suite and full suite:

```text
pytest -m optional
pytest
```

**Full integration** (`full-integration.yml`) runs on `pull_request`, a published GitHub Release, or `workflow_dispatch`. Only `pytest-full` uses `./install.sh full`. Each example job installs the tools that `samovar prepare` records for those pipelines: core (`iss`, `snakemake`) plus `MultiQC`, conda `kraken2`/`kaiju` where the prepared annotator list names them, and `SparseDOSSA2` only on `examples-sparsedossa` (`examples/multiple_tables`, using the binary R dependencies from `environment.yml`). `examples-public` sets `SAMOVAR_CI_LIGHT_INDEXES=1` so realistic/assembly/databases_comparison use locally built `phage_test` indexes instead of downloading standard_8GB/refseq.

Mandatory tests must be fast, deterministic, and cover the core package, contracts, and essential pipeline paths (built-in baselines and small fixtures; no optional programs). Optional tests cover extended integrations, optional dependencies/programs, large datasets, stress/performance, and broader pipeline combinations.

Choose the suite by the behavior protected, not by whether a test is a unit test or was written for an old bug. Keep sample/read identity, ground truth, ML train/predict compatibility, failed-stage handling, tool import contracts, and prepare/exec wiring mandatory. Keep useful detailed adapter options, rendering, resource tuning, and native ecosystem checks as optional. Remove redundant source/constant assertions only when retained behavior tests cover their purpose.

Mandatory tests receive a private install config/cache, real configured core executable paths, and the small taxonomy fixture in `tests/data/taxdump`. They must not fetch a real taxdump or call NCBI/other external services. Mock the transport with a small response when testing download handling; keep the real service integration optional. Optional dependencies are checked when their test runs, not during collection. Use `tmp_path` (or a temporary directory in unittest cases), never fixed shared run directories. See [tests/README.md](tests/README.md) for suite selection and validation.

Installation is validated through `install.sh` (the same procedure GitHub Actions uses before pytest). Do not add a second install path for tests.

Test data may come from repository `data/` / `tests/` fixtures or stable public Internet sources. Test code may use `src/`, `tests/`, and installed package APIs. Tests must never import executable code from `examples/`; examples demonstrate the public interface and are not test infrastructure.

New functionality gets mandatory tests if it is core, optional tests if it is ecosystem/extended, or both when both roles apply.

Fixes to existing behavior do not require adding new tests. Validate fixes with relevant existing tests or a focused behavior check; adapt existing tests if their expectations encode the bug. Do not add tests merely because code changed, and do not weaken existing checks to make a fix pass.

## 4. Repository structure

Follow the existing repository structure and keep responsibilities separated:

* production code belongs in the package;
* tests belong in `tests/`;
* runnable demonstrations belong in `examples/` or the established example locations;
* documentation belongs in the README/Wiki and repository documentation files.

Do not create a new parallel directory or implementation layer when an existing one serves the same purpose.

## 5. Examples and documentation

Examples demonstrate the public `samovar` bin. They are not an implementation layer and not test infrastructure. Read this section before changing `examples/`.

An example is a short sequence of `samovar` commands (`generate`, `prepare`, `exec`, `build`, `import`, `reindex`, `multiqc`, and the other commands in `samovar help`). Do not wrap that sequence in shell functions. Do not call `python -m samovar…` or inline Python for a step the bin already performs.

Catalog names and flags go on the command line. Register a database with `samovar import` (alias of `samovar tools import`). `samovar build --index NAME` records the same catalog entry.

If a step cannot be written as a `samovar` command and needs a large helper, stop. That is missing bin behavior: add the command and a test instead of growing `examples/common.sh` or the example script.

`examples/common.sh` is only for process setup that is not a pipeline step: `PATH`, the output directory, optional `sbatch` around `exec`, and copying figures after the run.

Keep each example small. Changes to public CLI, configuration, contracts, or workflow semantics also update the README or Wiki.

Update the Wiki only when the change is something a person needs in order to run SAMOVAR: a command, a config field, a contract, or what a stage writes. A bugfix that restores already documented behavior does not need a Wiki edit. Do not put task ids, commit hashes, local paths, test names, or a narrative of how the bug was found into the Wiki or into this file. The Wiki explains how to work with the tool.

## 6. Optional tools in `install.sh` and `ask`

A new installer option is a row in the lists that already exist. Do not add `install_<tool>.sh`, a second installer, or a conda/pip command copied into a launch script. `cami_resume.sh` and the other launchers call `./install.sh <name>`.

Put the option in these places, in this order:

1. One usage line in the `install.sh` header, next to the other `./install.sh <Name>` lines. The spelling there is the user-facing name (`./install.sh cuml`, `./install.sh Metax`).
2. `normalize_optional_arg` maps that spelling, and any accepted alias, to one lowercase key (`cuml`, `metax`).
3. `run_optional_named` handles that key. The body is a function already in `install.sh` (`install_cuml`) or the sidecar (`python -m samovar.sidecar <name>`). Do not shell out to a new file.
4. The install-or-skip block sits with the other `SAMOVAR_INSTALL_*` blocks. The skip line names the same `./install.sh <name>` command.
5. One `AskTool` row in `ASK_TOOLS` (`src/samovar/install_ask.py`). `install` is `optional:<key>` from step 2, or `conda:<package>` when bioconda into the active env is enough. `which` is the executable the installer leaves on `PATH` or in that env's `bin` (a one-line wrapper in the env `bin` counts; a new repo script does not). `scope` stays `"full"`. `"core"` is only Kraken2 and Kaiju, so `./install.sh ask` does not grow. `./install.sh full ask` asks the new row with the same prompt as the others.
6. One optional row in `install_status_rows` (`src/samovar/paths.py`). `install` is the same `./install.sh <name>` string.

`./install.sh full` installs only what `enable_full_install_flags` turns on. A heavy or hardware-specific tool (cuML) is asked in `full ask` and installed by `./install.sh <name>`, and is not added to that flag list. A tool that belongs in `full` gets both the flag and the `SAMOVAR_INSTALL_<NAME>` comment in the `install.sh` header.

`tests/test_install_ask.py` requires every `ASK_TOOLS` row to have a non-empty `which` and an `install` of `conda:` or `optional:`. The core set stays Kraken2 and Kaiju.

## 7. Validate the whole change

Before considering a change complete:

* run the relevant unit tests;
* run integration tests for affected workflows;
* run relevant existing tests to detect regressions;
* verify that contracts and public interfaces remain consistent;
* update documentation/examples when required.

Prefer extending the existing architecture over introducing special cases for a single workflow.

## 8. Distributable agent skills

New user-facing SAMOVAR skills live in `Agents/`, not the local `.agents/`
maintenance harness. The latter is optional local tooling and is not part of
the public checkout; contributors follow this guide and the tracked files
linked below. Follow [the portable layout rule](Agents/rules/agents-portable-layout.md)
and [skill/hook validation rule](Agents/rules/create-new-skill-testing.md) when
changing that bundle. Every rule is conditional on its stated SAMOVAR task;
skills ship the rules they reference. IDE discovery belongs in the common
`skills_install.sh` installer, and real skill runs must be recorded separately
from installer tests. See [Agents/README.md](Agents/README.md) for the publishing
boundary and work remaining in the Skills epic.

## 9. Commits, releases and changelog

Use a concise commit subject with a conventional prefix such as `fix:`,
`feat:`, `docs:` or `test:`. Describe the user-visible effect and validation
in the pull request. 
Consolidate version changes into one version bump for a pull request or
release. Local task workflows may temporarily increment the patch version per
task; reconcile those increments before release. Before merging a release
branch into `main`, run the Full integration workflow on the release candidate
and resolve failures. Move the changelog entries to the release version and tag
the merge with that version.
