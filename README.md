[![DOI](https://joss.theoj.org/papers/10.21105/joss.05335/status.svg)](https://doi.org/10.21105/joss.05335)
[![DOI](https://zenodo.org/badge/355565674.svg)](https://zenodo.org/badge/latestdoi/355565674)

chombo-discharge
----------------

This is ``chombo-discharge``, a multiphysics code which uses ``Chombo`` for discharge simulations with adaptive mesh refinement (AMR) on embedded boundary grids.
``chombo-discharge`` is aimed at performant electric discharge simulations (e.g., Townsend discharges, streamer discharges, sprites, etc.), and scales to tens of thousands of CPU cores.

``chombo-discharge`` features include:

* Fully written in C++.
* Parallelized with OpenMP, MPI, or MPI+OpenMP.
* Scales to tens of thousands of CPUs.
* Supports complex geometries (electrodes/dielectrics).
* Parallel I/O with HDF5.
* Efficient geometric multigrid solvers.
* Support for dual-grid operations with individual load-balancing of particle and fluid solvers.
* Support for both particle and fluids, including particle-mesh operations (e.g., Particle-In-Cell).

A modified version of ``Chombo`` is distributed together with this code.

Gallery
-------

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/BranchingAir.gif" width="45%">
   <img src="./Docs/Sphinx/source/_static/figures/README/VoidPD.gif" width="45%">   
</p align="center">

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/OtherBead.png" width="45%">
   <img src="./Docs/Sphinx/source/_static/figures/README/35kv_66ns.png" width="45%">   
</p align="center">

<p align="center">
   <img src="./Docs/Sphinx/source/_static/figures/README/3DSimulation.png" width="45%">
</p align="center">


Installation
------------

```bash
git clone --recursive https://github.com/chombo-discharge/chombo-discharge.git
cd chombo-discharge
./configure --prefix=$HOME/opt/chombo-discharge
make -j8 install
export PATH=$HOME/opt/chombo-discharge/bin:$PATH
```

`./configure` finds the compilers, MPI, HDF5, LAPACK and BLAS. For its options and the prerequisites, see https://chombo-discharge.github.io/chombo-discharge/GettingStarted/Installation.html.

Documentation
-------------

User documentation is available as [HTML](https://chombo-discharge.github.io/chombo-discharge/) or as a [PDF](https://github.com/chombo-discharge/chombo-discharge/raw/gh-pages/chombo-discharge.pdf).
A doxygen-generated API is [also available](https://chombo-discharge.github.io/chombo-discharge/doxygen/html/index.html).

Contributing
------------

See the [contribution guidelines](https://chombo-discharge.github.io/chombo-discharge/Contrib/Contributions.html) for coding conventions, pre-commit hooks, code quality tools, and how to submit a pull request.
