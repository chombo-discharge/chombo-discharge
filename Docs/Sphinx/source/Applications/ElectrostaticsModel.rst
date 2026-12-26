.. _Chap:ElectrostaticsModel:

Electrostatics model
====================

The electrostatics model solves

.. math::

   \nabla\cdot\left(\epsilon_r\nabla\Phi\right) = -\frac{\rho}{\epsilon_0}

subject to the constraints and boundary conditions given in :ref:`Chap:FieldSolver`.

There is no module-specific :ref:`Chap:CellTagger` for this module, so grid refinement comes from the geometric criteria or from the generic taggers set in ``stepper.tagger`` (see :ref:`Chap:CaseTaggers`).
The full implementation for this model consists only of the following class:

* :doxy:`FieldStepper <classPhysics_1_1Electrostatics_1_1FieldStepper>`, which implements :ref:`Chap:TimeStepper`.

.. tip::

   The source for this module is found in :file:`$DISCHARGE_HOME/Physics/Electrostatics`.
   The C++ API is found in :doxy:`FieldStepper <classPhysics_1_1Electrostatics_1_1FieldStepper>`.

Time stepping
-------------

``FieldStepper`` is a class with only stationary solves.
This is enforced by making the ``TimeStepper::advance`` method throw an error, while the field solve itself is done in the initialization procedure in ``TimeStepper::postInitialize``.

.. warning::
   
   To run the solver, one must set ``"max_steps": 0`` in the ``driver`` block.
   The module does not read checkpoint files, so a case cannot be restarted.

Setting the space charge
------------------------

By default there is no space charge.
In a case file, ``stepper.rho`` sets the space charge in both phases as a function setting of the position ``pos``.
A Gaussian

.. math::

   \rho\left(\mathbf{x}\right) = \rho_0\exp\left(-\frac{\left|\mathbf{x}-\mathbf{x}_0\right|^2}{2R^2}\right),

with amplitude :math:`\rho_0 = 10^{-6}\,\textrm{C/m}^3`, center :math:`\mathbf{x}_0 = 0` and :math:`2R^2 = 0.01\,\textrm{m}^2` reads

.. code-block:: json

   {
     "rho": {"kind": "expression", "expr": "1E-6 * exp(-dot(pos, pos) / 0.01)"}
   }

In code, ``FieldStepper`` has a public member function which sets the space charge (in C/m\ :sup:`3`) in one phase:

.. code-block:: c++

   void setRho(const std::function<Real(const RealVect& a_pos)>& a_rho, const phase::which_phase a_phase) noexcept;

Setting the surface charge
--------------------------

By default there is no surface charge.
In a case file, ``stepper.sigma`` sets the surface charge as a function setting of the position ``pos``, for example a constant:

.. code-block:: json

   {
     "sigma": {"kind": "constant", "value": 1E-10}
   }

In code, ``FieldStepper`` has a public member function which sets the surface charge density (in C/m\ :sup:`2`):

.. code-block:: c++

   void setSigma(const std::function<Real(const RealVect& a_pos)>& a_sigma) noexcept;

Setting the voltage
-------------------

The applied voltage is 1 V unless it is set. In a case file, the top-level ``voltage``, which the field solver reads,
sets it as a function setting of the time ``t``:

.. code-block:: json

   {
     "voltage": {"kind": "constant", "value": 10E3}
   }

.. _Chap:FieldStepperConfiguration: 

Solver configuration
--------------------

The ``FieldStepper`` has relatively few configuration options, all in the ``stepper`` block:

* ``field``: the field solver, whose ``type`` (``FieldSolverGMG``, ``FieldSolverMG`` or ``FieldSolverAMG``) selects the method.
* ``surface``: the solver holding the surface charge on dielectric surfaces (optional).
* ``tagger``: an optional cell tagger.
* ``rho`` and ``sigma``: the space and surface charge, described above (zero if absent).
* ``load_balance`` and ``box_sorting``: distribute the boxes over the ranks by the estimated cost of the field solve instead of by cell count, and the order of the boxes before they are distributed.
* ``realm``: the grid realm of the field solver.
* ``verbosity``: the amount of diagnostic output from the stepper.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceFieldStepper`.

.. important::

   Setup of boundary conditions is *not* a job for ``FieldStepper``, but occurs through the respective :ref:`Chap:ComputationalGeometry` and :ref:`Chap:FieldSolver`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new Electrostatics mycase

The template, :file:`$DISCHARGE_HOME/Physics/Electrostatics/Templates/case.json`, sets the options of ``FieldStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceFieldStepper`.

Examples
--------

Some examples for this module are given in

* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/Armadillo`, a single electrode read from a surface mesh.
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/MechShaft`, a grooved dielectric shaft through a live electrode.
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/ProfiledSurface`, a live electrode above a dielectric plate with a profiled surface.
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/GECReferenceCell`, the GEC reference cell.
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/PETSc`, the same profiled surface solved with ``FieldSolverAMG``.
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/DielectricVoid`, a gas void in a dielectric, which compares the potential, its gradient, and the gradient interpolated to the cell centroids with the exact solution.


Verification
------------

Spatial convergence tests for this module (and consequently the underlying numerical discretization) are given in

* :file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C1`
* :file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C2`
* :file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C3`

All tests operate by computing solutions on grids with resolutions :math:`\Delta x` and :math:`\Delta x/2` and then computing the solution error using the approach outlined in :ref:`Chap:SpatialConvergence`. 


C1: Coaxial cable
_________________

:file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C1` is a spatial convergence test in a coaxial cable geometry. 
Figure :numref:`Fig:ElectrostaticsC1_1` shows the field distribution.
Note that there is a dielectric embedded between the two cylindrical shells. 

.. _Fig:ElectrostaticsC1_1:
.. figure:: /_static/figures/ElectrostaticsC1_1.png
   :width: 40%
   :align: center

   Field distribution for a coaxial cable geometry on a :math:`512^2` grid. 

The computed convergence rates are given in :numref:`Fig:ElectrostaticsC1_2`.
We find second order convergence in all three norms. 

.. _Fig:ElectrostaticsC1_2:
.. figure:: /_static/figures/ElectrostaticsC1_2.png
   :width: 45%
   :align: center

   Spatial convergence rates for two-dimensional coaxial cable geometry. 


C2: Profiled surface
____________________

:file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C2` is a 2D spatial convergence test for an electrode and a dielectric slab with surface profiles.
Figure :numref:`Fig:ElectrostaticsC2_1` shows the field distribution. 

.. _Fig:ElectrostaticsC2_1:
.. figure:: /_static/figures/ElectrostaticsC2_1.png
   :width: 45%
   :align: center

   Field distribution for a profiled surface geometry on a :math:`2048^2` grid. 

The computed convergence rates are given in :numref:`Fig:ElectrostaticsC2_2`.
We find second order convergence in all three norms. 

.. _Fig:ElectrostaticsC2_2:
.. figure:: /_static/figures/ElectrostaticsC2_2.png
   :width: 45%
   :align: center

   Spatial convergence rates for two-dimensional dielectric surface profile. 

C3: Dielectric shaft
____________________

:file:`$DISCHARGE_HOME/Exec/Convergence/Electrostatics/C3` is a 3D spatial convergence test for a dielectric shaft perpendicular to the background field. 
Figure :numref:`Fig:ElectrostaticsC3_1` shows the field distribution for a :math:`256^3` grid. 

.. _Fig:ElectrostaticsC3_1:
.. figure:: /_static/figures/ElectrostaticsC3_1.png
   :width: 25%
   :align: center

   Field distribution for a profiled surface geometry on a :math:`256^3` grid. 

The computed convergence rates are given in :numref:`Fig:ElectrostaticsC3_2`.
We find second order convergence in :math:`L_1` and :math:`L_2` on all grids, and find second order convergence in the max-norm on sufficiently fine grids.
On coarser grids, the reduced convergence rate in the max-norm is probably due to under-resolution of the geometry. 

.. _Fig:ElectrostaticsC3_2:
.. figure:: /_static/figures/ElectrostaticsC3_2.png
   :width: 45%
   :align: center

   Spatial convergence rates.
