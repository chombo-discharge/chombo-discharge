chombo-discharge: low-temperature plasma simulations in complex geometries
===========================================================================

``chombo-discharge`` simulates electric discharges and other low-temperature plasmas in two and three dimensions and
in axisymmetric geometries, with adaptive mesh refinement on cut-cell grids around electrodes and dielectrics. It
couples fluid and particle models of the plasma to electrostatics and radiative transfer, runs with MPI and OpenMP, and
scales to tens of thousands of cores.

.. important::

   **This is a beta release. Development is still in progress, and various bugs may be present. Minor changes to the
   user interface can still occur.**

.. only:: html

   .. raw:: html

      <figure class="cd-hero">
        <img src="_static/figures/README/BranchingAir.gif" alt="A branching streamer discharge in air">
        <figcaption>A branching streamer discharge in air.</figcaption>
      </figure>

.. only:: html

   .. raw:: html

      <div class="cd-doors">
        <a class="cd-door" href="GettingStarted/FirstCase.html">
          <strong>Run a case</strong>
          <span>Install once, copy a template case, and run it: a JSON file and a geometry, nothing to compile.</span>
        </a>
        <a class="cd-door" href="Library/Registries.html">
          <strong>Write physics in C++</strong>
          <span>Register your own time steppers, plasma models and taggers, and build them against the installed library.</span>
        </a>
      </div>

.. only:: latex

   * **Run a case** (:ref:`Chap:FirstCase`): install once, copy a template case, and run it: a JSON file and a
     geometry, nothing to compile.
   * **Write physics in C++** (:ref:`Chap:LibraryRegistries`): register your own time steppers, plasma models and
     taggers, and build them against the installed library.

Features:

* Fluid (drift-diffusion-reaction) and particle (Ito diffusion with kinetic Monte Carlo) plasma models, with
  reactions, photoionization and surface processes declared in the case file.
* Electrostatics with electrodes and dielectrics, and radiative transfer as a diffusion or Monte Carlo process.
* Cut-cell representation of multi-material geometries, described in ``.ebg`` files.
* Patch-based adaptive mesh refinement, with separate grids and load balancing for fluids and particles.
* Parallel with MPI, OpenMP or both; parallel I/O with HDF5.
* Built on `Chombo 3 <https://github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2>`_; the code is hosted at
  `GitHub <https://github.com/chombo-discharge/chombo-discharge>`_ together with the source of this documentation.

.. This is for getting rid of the TOC in html view.
.. raw:: html

   <style>
   section#getting-started,
   section#cases,
   section#reference,
   section#examples,
   section#ideas,
   section#the-library,
   section#tutorial,
   section#contributing,
   section#references,
   section#bibliography,
   section#epilogue {
	 display:none;
   }
   </style>   

.. only:: latex

   .. toctree::
      :caption: Contents

Getting started
***************

.. toctree::
   :maxdepth: 3
   :caption: Getting started
   :hidden:

   GettingStarted/Overview
   GettingStarted/Installation
   GettingStarted/FirstCase
   GettingStarted/WritingACase
   GettingStarted/Models
   GettingStarted/Glossary
   Base/Documentation
   Base/Acknowledgements

Cases
*****

.. toctree::
   :maxdepth: 3
   :caption: Cases
   :hidden:

   Cases/CaseFile
   Cases/Functions
   Cases/Variables
   Cases/Taggers
   Cases/Running
   Cases/Output
   Cases/Restarting

Reference
*********

.. toctree::
   :maxdepth: 3
   :caption: Reference
   :hidden:

   Reference/Reference
   Reference/CaseBlocks
   Reference/TimeSteppers
   Reference/PlasmaModels
   Reference/CellTaggers
   Reference/Solvers
   Reference/Operators

Examples
********

.. toctree::
   :maxdepth: 3
   :caption: Examples
   :hidden:

   Examples/Examples

Ideas
*****

.. toctree::
   :maxdepth: 3
   :caption: Ideas: numerics
   :hidden:

   Source/SpatialDiscretization
   Source/Axisymmetric
   Source/Particles
   Source/LinearSolvers
   Source/VV

.. toctree::
   :maxdepth: 3
   :caption: Ideas: solvers
   :hidden:

   Solvers/CDR
   Solvers/Electrostatics
   Solvers/Ito
   Solvers/KineticMonteCarlo
   Solvers/MeshODESolver
   Solvers/RTE
   Solvers/SurfaceODESolver
   Solvers/TracerParticles

.. toctree::
   :maxdepth: 3
   :caption: Ideas: models
   :hidden:

   Applications/CdrPlasmaModel
   Applications/ItoKMC
   Applications/DischargeInceptionModel
   Applications/ElectrostaticsModel
   Applications/AdvectionDiffusionModel
   Applications/BrownianWalkerModel
   Applications/RadiativeTransferModel
   Applications/TracerParticleModel
   Applications/MeshODEModel
   Applications/GeometryModel

The library
***********

.. toctree::
   :maxdepth: 3
   :caption: The library
   :hidden:

   Source/DesignOverview
   Source/RunTime
   Source/ChomboBasics
   Source/MeshData
   Source/Driver
   Source/AmrMesh
   Source/Realm
   Source/ComputationalGeometry
   Source/TimeStepper
   Source/CellTagger
   Library/Options
   Library/Registries
   Library/Variables
   Library/Expressions
   Utilities/DataParser
   Utilities/LookupTable
   Utilities/RandomNumbers
   Utilities/LeastSquares

Contributing
************  

.. toctree::
   :maxdepth: 3
   :caption: Contributing
   :hidden:	     

   Contrib/Contributions
   Contrib/CodeStandard
   Contrib/Testing

.. only:: html
	  
   Bibliography
   ************

.. toctree::
   :maxdepth: 3
   :caption: Bibliography
   :hidden:	     

   ZZReferences
