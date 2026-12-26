.. _Chap:RadiativeTransferModel:

Radiative transfer
==================

The radiative transfer model runs a single radiative transfer solver with a fixed Gaussian source.
It exists to exercise and demonstrate the :ref:`Chap:RtSolver` interface, and it works with either implementation:

* ``EddingtonSP1`` (:ref:`Chap:DiffusionRTE`), which solves the diffusion approximation

  .. math::

     \partial_t\Psi + \kappa\Psi - \nabla\cdot\left(\frac{1}{3\kappa}\nabla\Psi\right) = \frac{\eta}{c},

  or its stationary form without :math:`\partial_t\Psi`.
* ``McPhoto`` (:ref:`Chap:MonteCarloRTE`), which generates computational photons from the source and tracks them to their absorption points, either instantaneously or with a finite flight time.

The source is

.. math::

   \eta\left(\mathbf{x}\right) = \eta_0\exp\left[-\frac{\left|\mathbf{x}-\mathbf{x}_0\right|^2}{2 R^2}\right],

and the absorption coefficient :math:`\kappa` (the inverse photon mean free path) is a constant.

.. tip::

   The source code is located in :file:`$DISCHARGE_HOME/Physics/RadiativeTransfer`.
   The time stepper is :doxy:`RadiativeTransferStepper <classPhysics_1_1RadiativeTransfer_1_1RadiativeTransferStepper>`, which implements :ref:`Chap:TimeStepper`.
   The constant absorption coefficient is supplied through :doxy:`RadiativeTransferSpecies <classPhysics_1_1RadiativeTransfer_1_1RadiativeTransferSpecies>`, which implements :ref:`Chap:RtSpecies`.

Time stepping
-------------

The stepper takes fixed time steps ``dt`` (:math:`10^{-10}` s by default) and calls the solver's ``advance`` once per step.
What a step does depends on the solver:

* A time-dependent ``EddingtonSP1`` solver takes one implicit step of length ``dt``.
* A stationary ``EddingtonSP1`` solver solves the Helmholtz equation. It is also solved once when the initial data are set.
* ``McPhoto`` generates photons from the source and moves them. ``dt`` is their flight time when the solver is not instantaneous.

For stationary solvers ``dt`` only sets the cadence of the steps and the output.
The source is set again after every regrid and after a restart.

There is no module-specific cell tagger, so the grid is refined only by the geometric criteria of the :ref:`Chap:Driver` (``driver.refine_electrodes`` and ``driver.refine_dielectrics``).

.. _Chap:RadiativeTransferStepperConfiguration:

Solver configuration
--------------------

The stepper is configured in the ``stepper`` block of the case file, with ``"type": "RadiativeTransferStepper"``:

* ``rte``: the radiative transfer solver, whose ``type`` selects ``EddingtonSP1`` or ``McPhoto``. Its options are under the ``"*"`` key of that block.
* ``dt``: the fixed time step, which must be positive.
* ``kappa``: the absorption coefficient :math:`\kappa`.
* ``blob_amplitude``, ``blob_radius`` and ``blob_center``: the source strength :math:`\eta_0`, radius :math:`R` (0.05 m by default) and center :math:`\mathbf{x}_0`.
* ``realm`` and ``verbosity``: the grid realm of the solver, and the amount of diagnostic output.

``kappa``, ``blob_amplitude`` and ``blob_center`` have no default.
A transient Eddington case reads

.. code-block:: json

   "stepper": {
     "type": "RadiativeTransferStepper",
     "rte": {
       "type": "EddingtonSP1",
       "*": {"stationary": false}
     },
     "kappa": 0.1,
     "blob_amplitude": 1E10,
     "blob_center": [0.5, 0.5, 0.0]
   }

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceRadiativeTransferStepper`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new RadiativeTransfer mycase

The template, :file:`$DISCHARGE_HOME/Physics/RadiativeTransfer/Templates/case.json`, runs a transient ``EddingtonSP1`` solver around a rod electrode and a dielectric.
Check it and run it as in :ref:`Chap:FirstCase`.

The regression tests in :file:`$DISCHARGE_HOME/Exec/Tests/RadiativeTransfer` are further cases for this module.
``Eddington`` and ``McPhoto`` run the two solvers in the same geometry.
``Axisymmetric`` compares the stationary Eddington solution in RZ with its exact solution, and ``AxisymmetricMcPhoto`` compares Monte Carlo photons in RZ with the moments of three-dimensional transport.
