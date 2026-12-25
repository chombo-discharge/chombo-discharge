# chombo-discharge — Claude Code guidelines

## 0. Working agreement — git, pull requests, and code design (read first)

These rules override anything else in this file and any default tooling behavior.

- **Never perform outward-facing or history-affecting git/GitHub actions without first asking
  the user and receiving explicit permission.** This includes, but is not limited to: creating
  or deleting branches, pushing or force-pushing, opening/closing/merging pull requests, marking
  a draft pull request ready for review, posting PR/issue comments or reviews, and editing a PR
  title or description. When in doubt, ask first. Local, non-destructive work (reading, editing
  files in the working tree, staging, committing locally) does not require a prompt, but
  publishing that work does.
- **Pull requests always target the upstream repository `chombo-discharge/chombo-discharge`.**
  We develop from a fork, so `origin` points at the fork (e.g. `rmrsk/chombo-discharge`). Open
  every PR with the upstream repo as the base and the fork branch as the head
  (`chombo-discharge/chombo-discharge` ← `<fork-owner>:<branch>`). Never open a PR against the
  fork itself.
- **Never create branches in the upstream repository `chombo-discharge/chombo-discharge`; create
  branches only in a fork.** All development branches live in the fork (`origin`, e.g.
  `rmrsk/chombo-discharge`) and are used as the head of a cross-fork PR. Do not push a new branch
  to the upstream repo under any circumstances.
- **If Claude fills in the PR top post (the conversation's opening description), it must use the
  repository's `.github/pull_request_template.md`** — reproduce its section headings verbatim and
  fill them in from the actual changes.
- **Claude must obtain the user's permission before filling in the PR note (description).** Do not
  write or edit the top post until the user has explicitly asked for it.
- **Claude is never allowed to tick the PR-review checklist items.** Leave every checkbox in the
  template unchecked (`- [ ]`); the human author is the only one who may check them off after
  actually performing each step.

### Data structures and new types

These are ask-first rules in the same sense as the git rules above: propose the choice, then wait for
an answer. They exist because this codebase already provides the containers in question, and
hand-rolled substitutes have repeatedly hidden invariants instead of enforcing them.

- **Before introducing any new type or container, state what already exists and why it does not
  serve.** Name the existing type that was considered, and say in one line why it is insufficient.
  Search the codebase for it first; do not write from the local requirement alone. This applies even
  when the new type looks obviously justified, because the recurring failure is not misjudging a
  type's merit — it is never having looked for the type that already does the job. `NNParticleLocation`
  was written to rename the four fields of `LevelTiles::LevelAndBox`, in a file that was already
  calling the function returning it.
- **Per-cell data must use the existing mesh containers unless the user has agreed otherwise.**
  `EBAMRCellData`, `LevelData`, and `FArrayBox`/`BaseFab` already provide per-cell storage together
  with ghost filling, coarsening, interpolation, and accumulation *out of* ghost cells (`Copier` with
  `LDaddOp`, reverse copiers) — all tested at scale. Do not hand-roll a per-cell store: neither a
  dense `std::vector` indexed by a computed cell offset, nor a container keyed by `IntVect`. If a
  hand-rolled store is genuinely required, ask first and state the reason in the PR description.
- **Ask before introducing a `std::map` or `std::unordered_map`.** Say what the key is, why an
  existing container will not serve, and whether the key space is genuinely sparse. Associative
  containers suit sparse, unbounded keys such as rank-namespaced particle ids. They are usually the
  wrong choice for cells, where the addressable region is knowable (a patch box plus its ghosts) and
  the data is dense: a map silently accepts any key, which hides the indexing invariant rather than
  enforcing it.
- **`IntVect::operator<` must never be used as an ordered-container comparator.** It is a
  component-wise partial order, not a strict weak ordering, so `std::map`/`std::set` treat unrelated
  cells as equal keys and silently pool them. Use `LevelTiles::TileHasher` with a hashed container,
  or preferably cell-indexed mesh data.
- **Ask before adding a helper or scaffolding class/struct.** First check whether an existing type
  already carries the information; a struct that merely renames the fields of an existing type is not
  worth adding. POD wire formats exchanged over MPI, and genuinely new domain concepts, are
  legitimate — say which of the two it is when proposing it.

When a change introduces more than one new type, list them in the PR description with their use
counts. Each type is usually defensible on its own; the cost only becomes visible in aggregate, and a
type with a handful of uses is nearly always a candidate for removal.

Worked examples of what these rules exist to prevent are collected in
`chombo-discharge/chombo-discharge#682`.

## 1. Building the code

chombo-discharge uses the Chombo GNU makefile build system. `./configure` writes the per-machine
configuration (`Submodules/Chombo-3.3/lib/mk/Make.defs.local`: compilers, MPI, HDF5, LAPACK, and
`--cxxflags` as `XTRACXXFLAGS`) and what `make install` needs (`config.mk`: `--prefix`, and `--dims=2,3,rz`
for the dimensions to install):

```bash
./configure --prefix=$HOME/opt/chombo-discharge    # --force replaces an existing configuration
make -j8 install
```

The top-level makefile needs no environment variables. Builds inside `Exec/` need `DISCHARGE_HOME`;
`CHOMBO_HOME` defaults to the submodule:

```bash
export DISCHARGE_HOME=/path/to/chombo-discharge
```

### Building the core library

```bash
# Build Chombo + chombo-discharge Source + all Physics modules
make -j$(nproc)

# Build only the core discharge library (Source, no Physics)
make discharge-lib -j$(nproc)

# Build a single Physics module, e.g. Electrostatics
make electrostatics -j$(nproc)
```

Common make flags (append to any of the above):

| Flag | Values | Notes |
|------|--------|-------|
| `DIM` | `2`, `3` | Spatial dimension (default 2) |
| `DEBUG` | `TRUE`, `FALSE` | Enables assertions and debug symbols |
| `OPT` | `HIGH`, `FALSE` | Optimization level |
| `MPI` | `TRUE`, `FALSE` | Build with MPI |
| `USE_HDF` | `TRUE`, `FALSE` | Build with HDF5 I/O |

Example: 3-D MPI optimized build:

```bash
make -j$(nproc) DIM=3 MPI=TRUE OPT=HIGH
```

### Building a test executable

Each test lives under `Exec/Tests/<Module>/<TestName>/` and has its own `GNUmakefile`.
Building a test also triggers the required library builds via `make dependencies`:

```bash
cd Exec/Tests/Electrostatics/RodSphere
make -j$(nproc) DIM=2
```

The compiled binary is named `main.<config>.ex` where `<config>` encodes the build flags
(e.g. `main.Linux.64.g++.gfortran.DEBUG.OPT.MPI.ex`).

### Template-only code

Several modules (`MeshODESolver`, `SurfaceODESolver`, `TracerParticles`, …) are
header-only (`.H` + `*Implem.H`). They are compiled implicitly when a test that uses them
is built. There is no standalone library build target for these modules.

### Cleaning

```bash
make libclean    # Remove discharge library objects/archives
make allclean    # Remove all discharge objects/archives
make pristine    # Full clean including Chombo
```

---

## 2. Testing the code

### Running a test

Every run reads a JSON case file. A case that uses only library classes runs with the shared
executable (`Exec/Discharge`), through the `discharge` launcher:

```bash
cd Exec/Tests/Electrostatics/RodSphere
discharge run regression2d.json -np 4
discharge check regression2d.json    # validate the case without running it
```

A directory with its own `main.cpp` builds its own executable, which takes the case as its argument:

```bash
mpirun -np 4 ./main2d.<config>.ex example.json
```

Output goes to `pout.<rank>` files and HDF5 plot/checkpoint files in `plt/`, `chk/`, etc.

### Regression tests

Each test directory contains `regression2d.json` and/or `regression3d.json`. These are the
canonical reference cases. Running these cases and checking that the simulation completes
without assertion failures or NaNs is the baseline regression check.

`Exec/Tests/tests.py` automates this across the whole suite, including an exact HDF5 comparison
(`h5diff`, no tolerance) against benchmark files. The suites are described by the `*.ini` files
alongside it, one section per test.

Benchmark files are **not** checked in — `.gitignore` excludes `*.hdf5`. They are generated with
`--benchmark`, which writes `<benchmark>.step*.<dim>d.hdf5` into the test's `plt/` directory. So the
workflow for a change that should not alter results is: generate benchmarks from the *pre*-change
tree, apply the change, then compare.

```bash
# from Exec/Tests, on the pre-change tree
python3 tests.py --compile --benchmark --silent -mpi true -hdf true -opt HIGH -debug false -dim 2 -cores 12

# apply the change, rebuild, then
python3 tests.py --compile --compare   --silent -mpi true -hdf true -opt HIGH -debug false -dim 2 -cores 12
```

Run `-dim 2` and `-dim 3` separately; `-dim` selects tests by the `dim` key in the `.ini`, and the
two dimensions have different test sets.

Pitfalls that are easy to miss and make a run look green when it is not:

- **Comparison only happens if you pass `--compare`.** Without it the suite builds and runs every
  test and diffs nothing.
- **`-cores` sets both `make -j` and `mpirun -np`.** The rank count feeds the domain decomposition,
  so the benchmark run and the comparison run must use the same value or everything differs for
  unrelated reasons.
- **A test that fails to compile is silently not compared**, and is reported the same way as a test
  that had nothing to compare. Transient compile failures do occur. Audit coverage from the benchmark
  files on disk rather than from the log, and retry failures individually.
- **`--silent` sends compile stdout and stderr to `/dev/null`**, so a compile failure yields one line
  and no diagnostic. Drop it when retrying a failure.
- **A handful of tests emit no HDF5 output at all** and can never contribute to a comparison
  (`Utilities/LookupTable` declares `output = invalid`). They still serve as crash checks.
- **After any Chombo submodule change, `make pristine` before rebuilding.** An incremental build
  leaves objects compiled against the old headers, and if the change touched a class layout the
  resulting mismatch produces crashes that look like logic bugs.

Correctness beyond bit-for-bit comparison — for changes that are *meant* to alter results — is still
verified by inspecting the output or comparing against reference solutions in the Sphinx
documentation.

### CI tests

The GitHub Actions CI (`CI.yml`) builds with GNU and oneAPI compilers in 2-D without MPI.
It does not run the executables; it only checks that compilation succeeds.

---

## 3. Code style

### Naming conventions

- Classes: `PascalCase` (`AmrMesh`, `CdrSolver`).
- Member variables: `m_camelCase` (`m_phi`, `m_amrMesh`).
- Local variables and parameters: `a_camelCase` for function parameters, `camelCase` for locals.
- Constants and enumerators: as in the surrounding Chombo/C++ style.

### File naming

- Header files use `.H` (capital H), not `.h` or `.hpp`.
- Implementation files use `.cpp`.
- Template implementations that are `#include`-d from a header use `*Implem.H`.
- All files are prefixed with `CD_` (e.g. `CD_AmrMesh.H`, `CD_AmrMesh.cpp`).

### Whitespace conventions clang-format does not enforce

clang-format handles indentation, brace placement, and line wrapping, but it cannot insert blank
lines to group statements, so a few readability conventions are maintained by hand:

- **A blank line both before and after every loop** (`for`/`while`), not just after it, so the loop
  reads as its own block separated from the surrounding statements. Do not stack the blank line
  directly against an enclosing closing brace (a loop that is the last statement in its block needs
  no blank line between it and that closing brace).

### Loops over boxes (OpenMP)

The code is built with OpenMP as well as MPI, so loops over the boxes of a layout are OpenMP index
loops, never serial `for (DataIterator dit = ...; dit.ok(); ++dit)` loops:

```cpp
const DataIterator& dit  = dbl.dataIterator();
const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
for (int mybox = 0; mybox < nbox; mybox++) {
  const DataIndex& din = dit[mybox];

  // ...
}
```

- **Accumulate across boxes with a `reduction` clause**, e.g. `reduction(max : maxDiff)`, never by
  writing to a shared variable from the loop body.
- **The body must be thread safe.** Writing to per-box data is safe. Calls into libraries that are
  not thread safe, such as PETSc's `MatSetValues` and `VecSetValue(s)`, go in a named
  `#pragma omp critical(<name>)` section. Where each thread writes distinct entries, writing through
  the local array (`VecGetArray`/`VecRestoreArray`) avoids the lock altogether.
- **No `return` out of a critical section.** Error macros that return, such as `PetscCallVoid`,
  cannot be used inside one; use `PetscCallAbort` there.

### Header guards

Header guards must be fully uppercased. A file `CD_FooBar.H` uses:

```cpp
#ifndef CD_FOOBAR_H
#define CD_FOOBAR_H
// ...
#endif
```

### Include ordering

Group and order includes as follows; precede each non-empty group with a comment label:

```cpp
// Std includes
#include <iostream>

// Chombo includes
#include <LevelData.H>
#include <EBISBox.H>

// Our includes
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>
```

Omit a group label if that group has no entries for the file in question.

### Namespace

All chombo-discharge code lives inside the `CH_SPACEDIM`-aware Chombo namespace, opened
and closed with:

```cpp
#include <CD_NamespaceHeader.H>
// ... declarations ...
#include <CD_NamespaceFooter.H>
```

### Input settings

Bad input stops the run before the first step. Never accept it with a warning, and never fall back to a default
when a given value cannot be used.

- **Every key a class reads is declared in its `Options` table** (`Source/Case/CD_Options.H`): type, default or
  `optional()`, limits, `choices()`, and whether it may change while running. `Options` then rejects unknown keys,
  wrong types, out-of-range values and unknown choices, and the key appears in the schema and the reference docs. Do
  not read case JSON directly.
- **JSON that a class parses itself** (a chemistry) goes through `Source/Case/CD_JsonChecks.H`:
  `JsonChecks::unknownKeys` for the keys of every object it reads, and `JsonChecks::get<T>`/`JsonChecks::value<T>`
  for every value. nlohmann's own `get<T>()` silently converts `2.5` to the integer `2` and `true` to the number
  `1`. A parser that gains a key must also add it to the allowed set of its object.
- **Errors name the path of the key** and, for unknown keys, the allowed keys and the likely misspelling.
- **The only warnings:** a nonzero third vector component in 2D/RZ (ignored), and the run-time re-read of a changed
  case file (a file that cannot be read, or a change to an option that cannot change while running, keeps the old
  settings). `ItoKMCJSON.unknown_keys = warn` is an explicit opt-out. Do not add new ones.
- New options get a default where a reasonable value exists without knowing the problem, and none otherwise. Never
  add an option whose effect is to override other explicit settings.

---

## 4. Documentation style

### File-level Doxygen block

Every `.H` and `.cpp` file must begin with:

1. An SPDX copyright block (see § Copyright headers below).
2. A `/**` Doxygen block containing exactly `@file`, `@brief`, and `@author`.

For implementation files `@brief` must read `"Implementation of <header>.H"`:

```cpp
/**
 * @file   CD_Foo.cpp
 * @brief  Implementation of CD_Foo.H
 * @author Robert Marskar
 */
```

### Doxygen comment style

- Use `/**` for all Doxygen comment blocks, **never** `/*!`.
- Every line of a multi-line block carries a leading `*`, with exactly one space before the
  following text (Javadoc style):

  ```cpp
  /**
   * @brief Short description.
   * @details Longer explanation, wrapped across as many lines as needed.
   */
  ```

  This is what lets clang-format's `ReflowComments: true` own these blocks: it recognizes the
  leading-`*` decoration, reflows overlong `@details`/`@param` text to the column limit, and
  keeps continuation lines correctly indented under the `*`. Without a leading `*` on every
  line, clang-format treats the block interior as opaque text and can neither detect nor repair
  indentation drift (e.g. from a namespace that used to nest more deeply).
- Every function — public, protected, or private — must have at minimum a `@brief`.
- Expand into `@brief` + `@details` where the behavior is non-obvious.
- Document **all** parameters with `@param[in]`, `@param[out]`, or `@param[in,out]`.
  The direction tag is mandatory; `@param[inout]` is **invalid** — use `@param[in,out]`.
- Document return values with `@return`.
- Document non-trivial protected and private member variables with at least a `@brief`.

### Copyright headers

Every `.H` and `.cpp` file must carry a REUSE-compliant SPDX block at the very top:

```cpp
/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
```

Use `reuse annotate` to apply it, then remove any leftover legacy `/* chombo-discharge … */`
block manually.

**Do not** add SPDX comment headers to `.json` case files — `REUSE.toml` covers them via glob
patterns.

### What goes in the Sphinx pages, and what goes in the headers

The two documentation systems have different readers, and each kind of content has one home. When text is in the
wrong one, move it (never just delete it): a trimmed Sphinx passage's substance goes into the header comment at the
code it describes, unless it is already there.

**The Sphinx pages (`Docs/Sphinx/source/`) are a user guide.**
- They explain concepts (what something is and why it exists), how to set up and run cases, how to write physics
  against the library, and how to choose between options.
- Library pages say which classes and functions to use for what, with a `:doxy:` link to their Doxygen page
  (`` :doxy:`TimeStepper <classTimeStepper>` ``), and the choices a user makes. Short hand-written snippets
  (`.. code-block::`) are fine where code helps; anything longer belongs in an example and its page.
- No implementation details: no internal helper classes, data layouts, step-by-step algorithms, or which member
  calls which.
- No measured numbers (timings, speed-ups, memory). Explain a choice in words: which is faster, and why.
  Specified limits of the API stay.

**The Doxygen and in-file comments serve users on top and maintainers below.**
- `@brief`, `@param`, `@return` state the contract a user relies on.
- `@details` carries what a maintainer needs: the algorithm, invariants and the reasons for the design, in words.
- Plain `//` comments inside a function explain the code next to them.

### Rules for the docs

- **`literalinclude` is banned in `Docs/Sphinx/source/`.** Excerpts cut by line number go stale silently when the
  source changes. Link the Doxygen page with the `:doxy:` role instead, after checking that the target exists: build
  Doxygen (`doxygen Docs/doxygen.conf`) and look for the file under `Docs/doxygen/html/` (namespaced classes are
  mangled, e.g. `classPhysics_1_1CdrPlasma_1_1CdrPlasmaJSON`). The `check-docs` hook (`CheckDocs.py`) enforces the
  ban; it is a floor, not a replacement for reading the pages.
- **American English** everywhere: docs, comments, option descriptions, commit messages and pull requests (color,
  center, behavior, neighbor, gray, modeling, labeled). Code identifiers are left as they are.
- **No history** in the docs or comments: no "formerly", "used to", "replaces the old"; state what is true now.
- **Docs change in the same PR as the code.** A change of a documented behavior, option or class updates the
  `.rst` pages too.
- **Point users to examples, not tests.** To show how something is used, cite an `Exec/Examples` case that has a
  page in the docs, or describe it inline. `Exec/Tests` are for checking behavior; cite them only in the
  contributor pages.
- **Audit the docs of every PR before it leaves draft**, with the `docs-audit` skill
  (`.claude/skills/docs-audit/SKILL.md`), even if not asked.

### Building the docs

The `sphinx-build` pre-commit hook is `stages: [manual]`, so build by hand after changing pages or headers:

```bash
cd Docs/Sphinx
python3 -m sphinx -W --keep-going -b html source build/html
```

(Use `python3 -m sphinx`, not the bare `sphinx-build` executable — on at least one dev machine
that name resolves to an unrelated, incompatible Sphinx install.)

The docs use the Shibuya theme, with the versions CI pins. Build in a virtual environment holding
exactly those:

```bash
python3 -m venv ~/docvenv
~/docvenv/bin/pip install sphinx==9.1.1 shibuya==2026.7.12 sphinxcontrib-bibtex
```

Our colors, widths and landing-page parts live in `Docs/Sphinx/source/_static/my_theme.css`.
Shibuya does not support the `singlehtml` builder; `html` and `latex` work.

---

## 5. Pre-commit and CI

### Running pre-commit locally

```bash
pip install pre-commit
pre-commit install          # install hooks into .git/hooks
pre-commit run --all-files  # run all hooks on every file
```

### Active hooks (`.pre-commit-config.yaml`)

| Hook | What it checks |
|------|----------------|
| `clang-format` | C++ formatting (`.clang-format` config) |
| `clang-tidy` | Static analysis (requires `compile_commands.json`; skipped in CI) |
| `reuse` | REUSE/SPDX license compliance |
| `codespell` | Spelling in `Source/`, `Docs/`, `Exec/`, `Physics/` |
| `check-docs` | `CheckDocs.py`: fails if any `.. literalinclude::` is left in `Docs/Sphinx/source` |
| `doxygen-check` | Runs `doxygen Docs/doxygen.conf`; fails if warnings remain |

### CI jobs (`.github/workflows/CI.yml`)

| Job | Runs on | Purpose |
|-----|---------|---------|
| `Formatting` | Ubuntu | `clang-format` diff check |
| `REUSE` | Ubuntu | `reuse lint` |
| `Codespell` | Ubuntu | `codespell` spelling check |
| `Linux-GNU` | Ubuntu | Full 2-D build with GCC (needs Formatting + REUSE + Codespell) |
| `Linux-oneAPI` | Ubuntu | Full 2-D build with Intel oneAPI (same dependencies) |
| `Build-documentation` | Ubuntu | `CheckDocs.py`, Doxygen HTML, Sphinx HTML and PDF |
| `CI-passed` | — | Final gate job that all others must satisfy |

### Codespell ignore list (`.codespellignore`)

Entries must be **lowercase** (codespell lowercases tokens before lookup). Current minimum
set needed for `Source/`, `Physics/`, `Exec/`, `Docs/`:

```
ans       # LevelData<EBCellFAB> ans variable in CD_MFHelmholtzOp.cpp
fpr       # FPR type alias in ItoKMC
hashi     # bool hasHi = ... (lowercased: hashi) in several AmrMesh/Elliptic files
inout     # GeometryService::InOut Chombo type in CD_ScanShop
lod       # const Real loD = ... in CD_CdrSolver.cpp
visiter   # EBGeometry::BVH::Visiter<> external API type
```
