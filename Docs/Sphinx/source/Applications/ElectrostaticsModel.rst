.. _Chap:ElectrostaticsModel:

Electrostatics model
====================

The electrostatics model solves

.. math::

   \nabla\cdot\left(\epsilon_r\nabla\Phi\right) = -\frac{\rho}{\epsilon_0}

subject to the constraints and boundary conditions given in :ref:`Chap:FieldSolver`.

There is currently no :ref:`Chap:CellTagger` implementation for this module, so AMR support is restricted to refinement based on geometric criteria.
The full implementation for this model consists only of the following class:

* ``FieldStepper``, which implements :ref:`Chap:TimeStepper`.

.. tip::

   The source for this module is found in :file:`$DISCHARGE_HOME/Physics/Electrostatics`.
   The C++ API is found `here <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classPhysics_1_1Electrostatics_1_1FieldStepper.html>`_.

Time stepping
-------------

``FieldStepper`` is a class with only stationary solves.
This is enforced by making the ``TimeStepper::advance`` method throw an error, while the field solve itself is done in the initialization procedure in ``TimeStepper::postInitialize``.

.. warning::
   
   To run the solver, one must set ``"max_steps": 0`` in the ``driver`` block.

Setting the space charge
------------------------

Default behavior
________________

By default, the initial space charge for this problem is given by a Gaussian

.. math::

   \rho\left(\mathbf{x}\right) = \rho_0\exp\left(-\frac{\left|\mathbf{x}-\mathbf{x}_0\right|^2}{2R^2}\right),

where :math:`\rho_0` is an amplitude, :math:`\mathbf{x}_0` is the center and :math:`R` is the Gaussian radius.
These are set through respective configuration options, see :ref:`Chap:FieldStepperConfiguration`. 

For a more general way of specifying the space charge, ``FieldStepper`` has a public member function

.. literalinclude:: ../../../../Physics/Electrostatics/CD_FieldStepper.H
   :language: c++
   :lines: 208-214
   :dedent: 2

In a case file, ``stepper.rho`` sets the space charge in both phases as a function setting of the position ``pos``:

.. code-block:: json

   {
     "rho": {"kind": "expression", "expr": "1E-6 * exp(-dot(pos, pos) / 0.01)"}
   }

Setting the surface charge
--------------------------

By default, the initial surface charge is set to a constant, see :ref:`Chap:FieldStepperConfiguration`.
For a more general way of specifying the surface charge, ``FieldStepper`` has a public member function

.. literalinclude:: ../../../../Physics/Electrostatics/CD_FieldStepper.H
   :language: c++
   :lines: 216-221
   :dedent: 2

In a case file, ``stepper.sigma`` sets the surface charge as a function setting of the position ``pos``.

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

The ``FieldStepper`` has relatively few configuration options, which are mostly limited to setting the space and surface charge.
The configuration options for ``FieldStepper`` are given below:

.. literalinclude:: ../../../../Physics/Electrostatics/CD_FieldStepper.cpp
   :language: c++
   :start-at: FieldStepper::options()
   :end-at: return table;

.. important::

   Setup of boundary conditions is *not* a job for ``FieldStepper``, but occurs through the respective :ref:`Chap:ComputationalGeometry` and :ref:`Chap:FieldSolver`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new Electrostatics mycase

The template, :file:`$DISCHARGE_HOME/Physics/Electrostatics/Templates/case.json`, spells out every option of ``FieldStepper`` with its default value, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceFieldStepper`.

Examples
--------

Some examples for this module are given in

* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/Armadillo`
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/Mechshaft`
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/ProfiledSurface`  
* :file:`$DISCHARGE_HOME/Exec/Examples/Electrostatics/DielectricVoid`, a gas void in a dielectric, which compares the potential, its gradient, and the gradient interpolated to the cell centroids with the exact solution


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
