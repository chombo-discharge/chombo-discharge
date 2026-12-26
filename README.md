# chombo-discharge: low-temperature plasma simulations in complex geometries

[![CI](https://github.com/chombo-discharge/chombo-discharge/actions/workflows/CI.yml/badge.svg)](https://github.com/chombo-discharge/chombo-discharge/actions/workflows/CI.yml)
[![Documentation](https://github.com/chombo-discharge/chombo-discharge/actions/workflows/docs.yml/badge.svg)](https://chombo-discharge.github.io/chombo-discharge/)
[![Release](https://img.shields.io/github/v/release/chombo-discharge/chombo-discharge)](https://github.com/chombo-discharge/chombo-discharge/releases/latest)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSES/GPL-3.0-or-later.txt)
[![JOSS](https://joss.theoj.org/papers/10.21105/joss.05335/status.svg)](https://doi.org/10.21105/joss.05335)
[![DOI](https://zenodo.org/badge/355565674.svg)](https://zenodo.org/badge/latestdoi/355565674)

chombo-discharge simulates electric discharges: streamers, sprites, partial discharges and other low-temperature
plasmas. It runs in 2D, 3D and axisymmetric coordinates, around electrodes and dielectrics of any shape, on adaptively
refined cut-cell grids. Plasmas are modeled as fluids or as particles, coupled to electrostatics and photoionization.
It runs on a laptop and scales to tens of thousands of cores.

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/BranchingAir.gif" width="600" alt="A streamer discharge branching from a rod electrode into a tree of channels"/>
   <br/>
   <sub>A streamer discharge branching from a rod electrode in air, in 3D.</sub>
</p>

## Two ways in

* **[Run a case](https://chombo-discharge.github.io/chombo-discharge/GettingStarted/FirstCase.html).** A simulation is a
  JSON case file and a geometry file. Once the code is installed, there is nothing to compile.

  ```bash
  git clone --recursive https://github.com/chombo-discharge/chombo-discharge.git
  cd chombo-discharge
  ./configure --prefix=$HOME/opt/chombo-discharge && make -j8 install
  export PATH=$HOME/opt/chombo-discharge/bin:$PATH

  discharge new Electrostatics rod && cd rod      # copy a template case
  discharge check case.json                       # check every key before running
  discharge run case.json -np 8                   # run on 8 MPI ranks
  ```

  `./configure` finds the compilers, MPI, HDF5 and LAPACK. For its options and the prerequisites, see
  [Installation](https://chombo-discharge.github.io/chombo-discharge/GettingStarted/Installation.html).

* **[Write physics in C++](https://chombo-discharge.github.io/chombo-discharge/Library/Registries.html).** Time steppers,
  plasma models and cell taggers are classes registered by name. Write your own, build it against the installed
  library, and choose it from a case file just like the built-in ones.

## What the code does

* **Plasma models.** Drift-diffusion-reaction fluids, and particles moving by Ito diffusion with kinetic Monte Carlo
  chemistry. Reactions, photoionization and surface processes are declared in the case file.
* **Fields and radiation.** Electrostatics with electrodes, dielectrics and surface charge. Radiative transfer as a
  diffusion approximation or as Monte Carlo photons.
* **Complex geometries.** Multi-material geometries written in [EBGeometry](https://ebgeometry.github.io/EBGeometry)'s
  `.ebg` language from analytic shapes or triangle meshes, and resolved by cut cells.
* **Adaptive mesh refinement.** Patch-based refinement, driven by conditions written as expressions of the simulation's
  variables. Fluids and particles get separate grids and separate load balancing.
* **Cases, not recompilation.** Every option is declared with its type, default and range, so a misspelled key or an
  out-of-range value stops the run before the first step. Derived variables and integrals are expressions in the case.
  Each run records the settings it resolved and used.
* **Parallel.** MPI, OpenMP or both, with parallel HDF5 output that [VisIt](https://visit-dav.github.io/visit-website/)
  reads. Built on [Chombo](https://github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2); a modified copy ships
  with the code.

## Gallery

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/35kv_66ns.png" width="45%" alt="A streamer tree growing from a needle electrode"/>
   <img src="./Docs/Sphinx/source/_static/figures/README/OtherBead.png" width="45%" alt="A sprite discharge between 60 and 80 km altitude, with streamers branching downward"/>
   <br/>
   <sub>Left: a streamer tree from a needle electrode in 3D. Right: a sprite in the upper atmosphere.</sub>
</p>

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/3DSimulation.png" width="45%" alt="Discharges from a rod and disk electrode spreading over a corrugated dielectric surface, shown from five views"/>
   <img src="./Docs/Sphinx/source/_static/figures/README/VoidPD.gif" width="45%" alt="A partial discharge in a spherical void, with the surface charge on the void wall"/>
   <br/>
   <sub>Left: discharges spreading over a corrugated dielectric surface. Right: a partial discharge in a spherical void,
   and the surface charge it leaves on the wall.</sub>
</p>

## Where to go next

* [The user guide](https://chombo-discharge.github.io/chombo-discharge/), also available as a
  [PDF](https://github.com/chombo-discharge/chombo-discharge/raw/gh-pages/chombo-discharge.pdf): getting started,
  writing cases, the models, and the library.
* [The design overview](https://chombo-discharge.github.io/chombo-discharge/Source/DesignOverview.html) and
  [the run-time flow](https://chombo-discharge.github.io/chombo-discharge/Source/RunTime.html): how the parts of the
  code fit together, and what happens during a run.
* [The examples](https://chombo-discharge.github.io/chombo-discharge/Examples/Examples.html): example cases for the
  physics modules.
* [The option reference](https://chombo-discharge.github.io/chombo-discharge/Reference/Reference.html): every key of a
  case file, generated from the code.
* [The API reference](https://chombo-discharge.github.io/chombo-discharge/doxygen/html/index.html): every class and
  function.

## Help, contributing and citing

Ask questions in [GitHub discussions](https://github.com/chombo-discharge/chombo-discharge/discussions), and report bugs
and request features in [GitHub issues](https://github.com/chombo-discharge/chombo-discharge/issues). Contributions are
welcome. The [contribution guidelines](https://chombo-discharge.github.io/chombo-discharge/Contrib/Contributions.html)
cover coding conventions, pre-commit hooks and how to submit a pull request.

If you use chombo-discharge in published work, please cite the [JOSS paper](https://doi.org/10.21105/joss.05335).
GitHub's *Cite this repository* button gives the reference in BibTeX and APA, generated from
[`CITATION.cff`](CITATION.cff).

chombo-discharge is licensed under GPL-3.0-or-later; see [LICENSES](LICENSES/GPL-3.0-or-later.txt).
