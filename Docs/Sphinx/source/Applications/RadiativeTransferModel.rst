.. _Chap:RadiativeTransferModel:

Radiative transfer
==================

The radiative transfer model runs a single solver using the :ref:`Chap:RtSolver` interface, where the underlying solver can be derived from any subclass of :ref:`Chap:RtSolver`.
This module is designed to show how to set up and run :ref:`Chap:RtSolver`, and the code was not written to solve any particular problem.
The solver is chosen in the case file, with the ``type`` of ``stepper.rte`` (``EddingtonSP1`` or ``McPhoto``), and its options are under the ``"*"`` key of that block.

.. tip::

   The source code is located in :file:`$DISCHARGE_HOME/Physics/RadiativeTransfer`.

The model consists of the following implementation files:

* :file:`CD_RadiativeTransferStepper.H` which implements :ref:`Chap:TimeStepper` (see :doxy:`RadiativeTransferStepper <classPhysics_1_1RadiativeTransfer_1_1RadiativeTransferStepper>`).
* :file:`CD_RadiativeTransferSpecies.H` which implements the necessary transport conditions through :ref:`Chap:RtSpecies`. 

.. note::

   The current radiative transfer module does not incorporate solver-based adaptive mesh refinement, so refinement is restricted to refinement and coarsening through the :ref:`Chap:Driver` interface.

Basic problem
-------------

Currently, ``RadiativeTransferStepper`` simply instantiates a solver and advances the solution using a synthetic source given by

.. math::

   \eta\left(\mathbf{x}\right) = \eta_0\exp\left[-\frac{\left(\mathbf{x}-\mathbf{x}_0\right)^2}{2 R^2}\right],

where the source strength :math:`\eta_0`, source radius :math:`R`, and source center :math:`\mathbf{x}_0` are set by the user.
They are read once, when the simulation starts.
Similarly, the user sets the photon absorption coefficient ``kappa``, the inverse of the photon mean free path, see :ref:`Chap:RadiativeTransferStepperConfiguration`.

.. _Chap:RadiativeTransferStepperConfiguration:

Solver configuration
--------------------

The ``RadiativeTransferStepper`` class is configured in the ``stepper`` block of the case file, with ``"type": "RadiativeTransferStepper"``.
Its options are:

* ``rte``: the radiative transfer solver, whose ``type`` selects ``EddingtonSP1`` or ``McPhoto``.
* ``dt``: the fixed time step. It sets the implicit step of a time-dependent ``EddingtonSP1`` solver and the photon flight time of a non-instantaneous ``McPhoto`` solver; for stationary solvers it only sets the output cadence.
* ``kappa``: the absorption coefficient, i.e. the inverse of the photon mean free path.
* ``blob_amplitude``, ``blob_radius`` and ``blob_center``: the source strength :math:`\eta_0`, radius :math:`R` and center :math:`\mathbf{x}_0` of the Gaussian source.
* ``realm``: the grid realm the solver lives on.
* ``verbosity``: the amount of diagnostic output from the stepper.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceRadiativeTransferStepper`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new RadiativeTransfer mycase

The template, :file:`$DISCHARGE_HOME/Physics/RadiativeTransfer/Templates/case.json`, sets the options of ``RadiativeTransferStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceRadiativeTransferStepper`.
