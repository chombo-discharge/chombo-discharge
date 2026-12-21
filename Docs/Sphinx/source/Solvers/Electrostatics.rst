.. _Chap:Electrostatics:
   
Electrostatic solver
====================

Here, we discuss the discretization of the equation

.. math::
   :label: Poisson

   \nabla\cdot\left(\epsilon_r\nabla\Phi\right) = -\frac{\rho}{\epsilon_0}


where :math:`\Phi` is the electric potential, :math:`\rho` is the space charge density, and :math:`\epsilon_0` is the vacuum permittivity.
The relative permittivity is :math:`\epsilon_r = \epsilon_r\left(\mathbf{x}\right)` and can additionally be discontinuous at gas-dielectric interfaces.

.. note::
   
   All current electrostatic field solvers solve for the potential at the cell center (not the cell centroid).
   The code for the electrostatics solver is given in :file:`/Source/Electrostatics` and :file:`/Source/Elliptic`.

.. _Chap:FieldSolver:

FieldSolver
-----------

``FieldSolver`` is an abstract class for electrostatic solves in an EB context and contains most routines required for setting up and solving electrostatic problems.
``FieldSolver`` can solve over three phases, gas, dielectric, and electrode, and thus it uses ``MFAMRCellData`` functionality where data is defined over multiple phases (see :ref:`Chap:MeshData`).

Note that in order to separate the electrostatic solver interface from the implementation, ``FieldSolver`` is a pure class without knowledge of numerical discretizations.
There are two subclasses, which discretize the problem in the same way but solve it differently: :ref:`Chap:FieldSolverGMG` solves it with geometric multigrid, and :ref:`Chap:FieldSolverAMG` assembles it as a matrix and solves it with algebraic multigrid from PETSc.
:ref:`Chap:FieldSolverMG` combines the two: it solves with geometric multigrid, and falls back to algebraic multigrid when that fails.
It is the default field solver of the time steppers in :file:`/Physics`.

.. tip::
   
   See the `FieldSolver C++ API <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classFieldSolver.html>`_ for the complete interface.

On gas-dielectric interfaces we enforce an extra equation

.. math::
   :label: GaussBC
   
   \epsilon_1\partial_{n_1}\Phi + \epsilon_2\partial_{n_2}\Phi = \sigma/\epsilon_0

where :math:`\mathbf{n}_1 = -\mathbf{n}_2` are the normal vectors pointing away from interface, and :math:`\sigma` is the surface charge density.

We point out that this equation can be enforced in various formats. 
The most common case is that :math:`\partial_n\Phi` are free parameters and :math:`\sigma` is a fixed parameter.
However, we *can* also fix :math:`\partial_n\Phi` on one side of the boundary and let :math:`\sigma` be the free parameter.
When using ``FieldSolverGMG`` (see :ref:`Chap:FieldSolverGMG`), users can choose between these two natural boundary conditions, see :ref:`Chap:PoissonEBBC`.

Using FieldSolver
-----------------

Using the ``FieldSolver`` is usually straightforward by first constructing the solver and then parsing the class options.
This usually involves several steps, such as instantiating the solver and providing proper references to :ref:`Chap:AmrMesh` and the computational geometry.
In addition, the user must set up a voltage curve and associated boundary conditions. 

.. tip::
   
   A complete example of setting up electrostatic problems and solving them is given in :ref:`Chap:ElectrostaticsModel`.


Setting the voltage
-------------------

The function signature for setting the voltage on various parts is

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolver.H
   :language: c++
   :lines: 401-408
   :dedent: 2

This allows setting a time-dependent voltage on electrodes and domain boundaries.
As shown above, one can easily use ``std::function<Real(const Real)>`` or lambdas to set the voltage.
It is relatively straightforward to turn tabulated data (see :ref:`Chap:LookupTable`) into lambda functions.
A simple example that returns a linearly varying voltage is given below:

.. code-block:: c++

   FieldSolver* fieldSolver;
   
   Real myVoltage = [] (const Real a_time) -> Real {
      return 1.0*a_time;
   };

   fieldSolver->setVoltage(myVoltage);



.. _Chap:PoissonDomainBC:

Domain boundary conditions
--------------------------

Domain boundary conditions for the solver are set with the options ``bc.x.lo``, ``bc.x.hi``, ``bc.y.lo``, and so on, in the solver's block of the case file (``stepper.field``), whereas the boundary conditions on internal surfaces are Dirichlet by default.
Note that on multifluid-boundaries the boundary condition is enforced by the conventional matching boundary condition that follows from Gauss' law.

General format
______________

The most general form of setting domain boundary conditions for ``FieldSolver`` is to specify a boundary condition *type* (e.g., Dirichlet) together with a function specifying the value.
Domain boundary condition *types* are parsed through a member function ``FieldSolver::parseDomainBc``.
Each option is a list, either in the format ``[<string>, <float>]`` (simplified format) or in the format ``[<string>]`` (general format).
For setting general types of Neumann or Dirichlet BCs on the domain sides, one will specify 

.. code-block:: json

   "field": {
     "type": "FieldSolverGMG",
     "bc.x.lo": ["dirichlet_custom"], "bc.x.hi": ["neumann_custom"]
   }

Unfortunately, due to the many degrees of freedom in setting domain boundary conditions, the procedure is a bit convoluted.
We first explain the general procedure. 

``FieldSolver`` will always set individual space-time functions on each domain side, and these functions are always in the form

.. code-block:: c++

   std::function<Real(const RealVect a_position, const Real a_time)> bcFunction;

To set a domain boundary condition function on a side, one can use the following member function:

.. code-block:: c++

   void FieldSolver::setDomainSideBcFunction(const int a_dir,
		                             const Side::LoHiSide a_side,
					     const std::function<Real(const RealVect a_position, const Real a_time)>);

For a general way of setting the function value on the domain side, one will use the above function together with an identifier ``dirichlet_custom`` or ``neumann_custom`` in the case file.
This identifier simply tells ``FieldSolver`` to use that function to either specify :math:`\Phi` or :math:`\partial_n\Phi` on the boundary. 
These functions are then directly processed by the numerical discretizations.

.. note::

   On construction, ``FieldSolver`` will set all the domain boundary condition functions to a constant of one (because the functions need to be populated).

Simplified format
_________________

``FieldSolver`` also supports a simplified method of setting the domain boundary conditions, in which case the user will specify Neumann or Dirichlet values (rather than functions) for each domain side.
These values are usually, but not necessarily, constant values.

In this case one will use a list ``[<string>, <float>]`` in the case file, like so:

.. code-block:: json

   "field": {
     "type": "FieldSolverGMG",
     "bc.x.lo": ["neumann", 0.0], "bc.x.hi": ["dirichlet", 1.0]
   }

The floating point number has a slightly different interpretation for the two types of BCs.
Moreover, when using the simplified format the function specified through ``setDomainSideBcFunction`` will be used as a multiplier rather than being parsed directly into the numerical discretization.
Although this may *seem* more involved, this procedure is usually easier to use when setting constant Neumann/Dirichlet values on the domain boundaries.
It also automatically provides a link between a specified voltage wave form and the boundary conditions (unlike the general format, where the user must supply that link themselves). 

Dirichlet
*********

When using simplified parsing of Dirichlet domain BCs, ``FieldSolver`` will generate and parse a different function into the discretizations.
This function is *not* the same function as that which is parsed through ``setDomainSideBcFunction``. 
In C++ pseudo-code, this function is in the format

.. code-block:: c++

   Real dirichletFraction;
   
   auto f = [&func, ...](const RealVect a_pos, const Real a_time) -> Real {
      return func(a_pos, a_time) * voltage(a_time) * dirichletFraction;
   };

where ``voltage`` is the voltage wave form specified through ``FieldSolver::setVoltage``, and ``dirichletFraction`` is a placeholder for the floating point number in the boundary condition option.
For Dirichlet boundary conditions the solver will always multiply the provided input function by the voltage waveform.
That is, the function ``func(a_pos, a_time)`` is the space-time function set through ``setDomainSideBcFunction``.
Recall that, by default, this function is set to one so that the default voltage that is parsed into the numerical discretization is simply the specified voltage multiplied by the specified fraction in the case file.
For example, using

.. code-block:: json

   "field": {
     "type": "FieldSolverGMG",
     "bc.y.lo": ["dirichlet", 0.0], "bc.y.hi": ["dirichlet", 1.0]
   }

will set the voltage on the lower y-plane to ground and the voltage on the upper y-plane to the live voltage.
Specifically, on the upper y-plane this specification will generate a potential boundary condition function of the type

.. code-block:: c++

   auto func = [](const RealVect a_pos, const Real a_time) {return 1.0};
   dirichletFraction = 1.0;
   
   auto bc = [func](const RealVect a_pos, const Real a_time) {
      return func(a_pos, a_time) * voltage(a_time) * dirichletFraction;
   };

In order to set the voltage on the domain side to also be spatially dependent, one can either use ``["dirichlet_custom"]``, or ``["dirichlet", <float>]`` and set a different multiplier on the domain edge (face).
As an example, by specifying ``"bc.y.hi": ["dirichlet", 1.234]`` in the case file AND setting the multiplier on the wall as follows:

.. code-block:: c++

   auto wallFunc = [](const RealVect a_pos, const Real a_time) -> Real {
      return 1.0 - a_pos[1];
   };
   
   fieldSolver->setDomainSideBcFunction(1, Side::Hi, wallFunc);

we end up with a voltage of

.. math::

   V(\mathbf{x},t) = 1.234(1-y)V(t)

on the upper y-plane. 

Neumann
*******

When using simplified parsing of Neumann boundary conditions, the procedure is precisely like that for Dirichlet boundary conditions *except* that multiplication by the voltage wave form is not made.
I.e. the boundary condition function that is passed into the numerical discretization is

.. code-block:: c++
		
   Real neumannFraction;
   
   auto func = [&func, ...](const RealVect a_pos, const Real a_time) -> Real {
      return func(a_pos, a_time) * neumannFraction;
   };

Note that since ``func`` is initialized to one, the floating point number in the boundary condition option directly specifies the value of :math:`\partial_n\Phi`.

File-based boundary conditions
______________________________

``FieldSolver`` also supports loading spatially-varying domain boundary conditions from a
data file, using the ``file`` keyword in the boundary condition option.
The general format is

.. code-block:: text

   "bc.x.lo": ["file", <dirichlet|neumann>, <path>, <arg4>, <multiplier>]

where ``<path>`` is the path to the data file, ``<multiplier>`` is a real-valued scale
factor applied to the interpolated result, and ``<arg4>`` depends on the spatial dimension:

* **2D**: ``<arg4>`` is an integer specifying the number of uniformly-spaced interpolation
  points used to prepare the lookup table.
  The file must be an ASCII column file readable by :func:`DataParser::simpleFileReadASCII`.
  The boundary condition value is interpolated along the single tangential direction of the
  domain side.

  Example:

  .. code-block:: json

     "bc.y.lo": ["file", "dirichlet", "/path/to/data.txt", 100, 1.0]

* **3D**: ``<arg4>`` is a string naming the per-vertex scalar property in a PLY or VTK
  mesh file.
  The mesh is loaded into a ``TriangleCollection``; for each boundary point the closest
  point on the mesh is found, and the vertex values of the face it lies on are interpolated
  there using barycentric coordinates.
  The mesh is cleaned on reading: vertices at the same position merge into one, keeping the
  value of the first of them in the file, and a mesh with topology defects is loaded with a
  warning.

  Example:

  .. code-block:: json

     "bc.y.lo": ["file", "dirichlet", "/path/to/mesh.ply", "scalarprop", 1.0]

The resulting boundary condition value applied in both cases follows the same convention as
the simplified format:

* **Dirichlet**: ``interpolated_value × voltage(t) × multiplier``
* **Neumann**: ``interpolated_value × multiplier``

.. note::

   The PLY/VTK mesh used for 3D file-based BCs does not need to coincide with the domain
   boundary face — it only needs to cover the spatial extent of the boundary, since the
   closest-triangle lookup is used.
   If a named per-vertex scalar is not found in the mesh file, a warning is issued and all
   vertex data defaults to zero.

Radial file-based boundary conditions
______________________________________

For problems with axisymmetric boundary data, ``FieldSolver`` supports a
``file_radial`` keyword.
In this case, the boundary condition value is tabulated as a function of the
in-plane radial distance from the axis normal to the face:

* z-face: :math:`r = \sqrt{x^2 + y^2}`
* y-face: :math:`r = \sqrt{x^2 + z^2}`
* x-face: :math:`r = \sqrt{y^2 + z^2}`

The format is:

.. code-block:: text

   "bc.z.hi": ["file_radial", <dirichlet|neumann>, <path>, <numPoints>, <multiplier>]

where

* ``<path>`` is the path to a two-column ASCII file where the first column is
  the radial distance :math:`r` and the second column is the BC value.
  The file is read with :func:`DataParser::simpleFileReadASCII`.
* ``<numPoints>`` is an integer specifying the number of uniformly-spaced
  interpolation points for the prepared lookup table.
* ``<multiplier>`` is a real-valued scale factor.

The resulting BC value follows the same convention as the simplified format:

* **Dirichlet**: ``interpolated_value × voltage(t) × multiplier``
* **Neumann**: ``interpolated_value × multiplier``

Example — Gaussian potential profile on the upper z-face:

.. code-block:: json

   "bc.z.hi": ["file_radial", "dirichlet", "/path/to/radial_profile.txt", 200, 1.0]

where ``radial_profile.txt`` contains two columns: ``r`` and ``value(r)``.

.. note::

   In 2D, ``file_radial`` uses :math:`r = |p_{\perp}|` where :math:`p_\perp`
   is the single tangential coordinate, making it equivalent to looking up by
   the absolute tangential distance.

.. _Chap:PoissonEBBC:
   
EB boundary conditions
----------------------

Electrodes
__________

For the current ``FieldSolver`` the natural BC at the EB is Dirichlet with a specified voltage, whereas on dielectrics we enforce :eq:`GaussBC`.
The voltage on the electrodes are automatically retrieved from the specified voltages on the electrodes in the geometry being used (see :ref:`Chap:ComputationalGeometry`).
The exception to this is that while :ref:`Chap:ComputationalGeometry` specifies that an electrode will be at some fraction of a specified voltage, ``FieldSolverGMG`` uses this fraction *and* the specified voltage wave form in ``setVoltage``.

To understand how the voltage on the electrode is being set, we first remark that our implementation uses a completely general specification of the voltage on each electrode in both space and time.
This voltage has the form

.. math::

   V_i = V_i\left(\mathbf{x}, t\right). 

where :math:`V_i` is the voltage on electrode :math:`i`.
It is possible to interact with this function directly, going through all electrodes and setting the electrode to be spatially and temporally varying.
The member function that does this is

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolver.H
   :language: c++
   :lines: 423-429
   :dedent: 2

Here, the type ``ElectrostaticEbBc::BcFunction`` is just an alias of ``std::function<Real(const RealVect a_position, const Real a_time)>``.
The voltage on an electrode :math:`i` could thus be set as

.. code-block:: c++

   int electrode;
   
   auto myElectrodeVoltage = [](const RealVect a_position, const Real a_time) -> Real{
       return 1.0;
   };

   fieldSolver->setElectrodeDirichletFunction(electrode, myElectrodeVoltage);

where the return value can be replaced by the user function.
In principle, one can then also set spatially varying voltages along an electrode.

In the majority of cases the voltage on electrodes is either a live voltage or ground.
Thus, although the above format is a general way of setting the voltage individually on each electrode (in both space and time) ``FieldSolver`` supports a simpler way of generating these voltage waveforms.
When ``FieldSolver`` is instantiated, it will internally generate these functions through simplified expression such that the user only needs to set a single wave form that applies to all electrodes.
The voltages that are set on the various electrodes are thus in the form:

.. code-block:: c++

   int electrode;
   Real voltageFraction;
   std::function<Real(const Real a_time)> voltageWaveForm;
   
   auto defaultElectrodeVoltage = [...](const RealVect a_position, const Real a_time) -> Real{
      return voltageFraction * voltageWaveForm(a_time); 
   };

   fieldSolver->setElectrodeDirichletFunction(electrode, defaultElectrodeVoltage);   

In summary, the default voltage which is set on an electrode is the voltage *fraction* specified on the electrodes (in :ref:`Chap:ComputationalGeometry`) multiplied by a voltage wave form (specified by ``FieldSolver::setVoltage``, as discussed above).


Dielectrics
___________

On dielectrics, we enforce the jump boundary condition directly, see :ref:`Chap:JumpCondition`.

Calling the solve function
--------------------------

The electrostatic solver in ``chombo-discharge`` has a lot of supporting functionality, but essentially relies on only one critical function:
Solving for the potential.
This is encapsulated by the pure member function

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolver.H
   :language: c++
   :lines: 124-134
   :dedent: 2

where ``a_phi`` is the resulting potential that was computed with the space charge density ``a_rho``, and surface charge density ``a_sigma``.
   
.. _Chap:FieldSolverGMG:   

FieldSolverGMG
--------------------

``FieldSolverGMG`` implements a multigrid routine for solving :eq:`Poisson`.

The discretization used by ``FieldSolverGMG`` is described in :ref:`Chap:LinearSolvers`.
The underlying solver type is a Helmholtz solver, but ``FieldSolverGMG`` considers only the Laplacian term.
For further details on the spatial discretization, see :ref:`Chap:LinearSolvers`.

Solver configuration
____________________

``FieldSolverGMG`` has a number of switches for determining how it operates.
Some of these switches are intended for parsing boundary conditions, whereas others are settings for operating multigrid or for I/O.
They are set in the block of the field solver, which is ``stepper.field`` in every time stepper with a field solver:

.. code-block:: json

   "stepper": {
     "field": {
       "type": "FieldSolverGMG",
       "bc.y.lo": ["dirichlet", 0.0], "bc.y.hi": ["dirichlet", 1.0],
       "jump_bc": "natural",
       "gmg_exit_tol": 1e-8
     }
   }

The options are listed with their defaults in :ref:`Chap:ReferenceFieldSolverGMG`, and are declared below

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolverGMG.cpp
   :language: c++
   :start-at: FieldSolverGMG::options()
   :end-at: return table;
   :caption: Options of the ``FieldSolverGMG`` class.

The output options, and most multigrid options, can be changed while running (see :ref:`Chap:RuntimeConfig`). The multigrid options take effect at the next regrid, when the solver is set up again. :ref:`Chap:ReferenceFieldSolverGMG` says which options can be changed, and when the change takes effect.

Setting boundary conditions
___________________________

The options in the format ``bc.<coord>.<side>`` (e.g., ``bc.x.lo``) set the domain boundary condition of each side.
See :ref:`Chap:PoissonDomainBC` for details.

The flag ``jump_bc`` indicates how the dielectric jump condition is enforced.
See :ref:`Chap:PoissonDielectricBC` for additional details.

.. note::
   
   Currently, we only solve the dielectric jump condition on gas-dielectric interfaces and dielectric-dielectric interfaces are not supported.
   If you want to use numerical mock-ups of dielectric-dielectric interfaces, you can change :math:`\epsilon_r` inside a dielectric, but note that the dielectric boundary condition :math:`\partial_{n_1}\Phi + \partial_{n_2}\Phi = \sigma/\epsilon_0` is *not* solved in this case.

Algorithmic adjustments
_______________________

By default, the Helmholtz operator uses a diagonal weighting of the operator using the volume fraction as weight.
This means that the quantity that is passed into ``AMRMultiGrid`` should be weighted by the volume fraction to avoid the small-cell problem of EB grids.
The flag ``kappa_source`` indicates whether or not we should multiply the right-hand side by the volume fraction before passing it into the solver routine.
If this flag is set to ``false``, it is an indication that the user has taken responsibility to perform this weighting prior to calling ``FieldSolver::solve(...)``.
If this flag is set to ``true``, ``FieldSolverGMG`` will perform the multiplication before the multigrid solve.

Tuning multigrid performance
____________________________

The multigrid solver (smoothers, bottom solvers, cycle type, exit criteria) and the outer Krylov (GMRES/BiCGStab) configuration are shared across all ``chombo-discharge`` solvers and are documented centrally -- including the full list of ``gmg_*`` and ``krylov_*`` options -- in :ref:`Chap:MultigridTuning`.

Adjusting output
________________

The user may plot the potential, the space charge, and the electric field as follows:

.. code-block:: json

   "field": { "type": "FieldSolverGMG", "plt_vars": ["phi", "rho", "E"] }

The possible variables are ``phi``, ``rho``, ``E``, ``perm``, ``sigma`` and ``Esol``.

The remaining variables are the permittivity (``perm``), the surface charge (``sigma``), and the electric field in the solid phase (``Esol``).
A name that is not in this list is rejected when the case is read.
The default is ``["phi", "rho", "E"]`` for every field solver.

.. _Chap:PoissonDielectricBC:   

Saturation charge BC
____________________

As mentioned above, on dielectric interfaces the user can choose to specify which "form" of :eq:`GaussBC` to solve.
This is the option ``jump_bc`` of the field solver block. If the user wants the natural form in which the surface charge is the free parameter, they can specify

.. code-block:: json

   "field": { "type": "FieldSolverGMG", "jump_bc": "natural" }

To use the other format (in which one of the fluxes is specified), use

.. code-block:: json

   "field": { "type": "FieldSolverGMG", "jump_bc": "saturation_charge" }

.. note::
   
   The ``saturation_charge`` option will set the derivative of :math:`\partial_n\Phi` to zero on the gas side.
   Support for setting :math:`\partial_n\Phi` to a specified (e.g., non-zero) value on either side is missing, but is straightforward to implement.

.. _Chap:FieldSolverAMG:

FieldSolverAMG
--------------

``FieldSolverAMG`` solves the same problem as ``FieldSolverGMG``, but assembles it as one PETSc matrix over all AMR levels and both phases, and solves it with a PETSc Krylov solver preconditioned by algebraic multigrid (GAMG by default).
It requires a build with ``USE_PETSC = TRUE`` (see :ref:`Chap:Installation`), and is chosen like any other ``FieldSolver``, with ``"type": "FieldSolverAMG"`` in ``stepper.field``; ``Exec/Examples/Electrostatics/PETSc`` is an example. In builds without PETSc the type is not available.

When to use it
______________

Geometric multigrid needs coarsened versions of the geometry, and loses accuracy when features of the embedded boundary are smaller than the coarse grid cells.
Algebraic multigrid builds its coarse levels from the matrix, so it does not depend on how the geometry coarsens, and is the choice for geometries where ``FieldSolverGMG`` converges slowly or not at all.
Its setup is more expensive than that of ``FieldSolverGMG`` (the matrix and the AMG hierarchy are built once per regrid), and on simple geometries ``FieldSolverGMG`` can be faster.

Discretization
______________

The discretization is that of ``FieldSolverGMG`` (see :ref:`Chap:LinearSolvers`): a cell-centered finite-volume scheme, weighted by the volume fraction, with face fluxes interpolated to the face centroids on cut cells, least-squares stencils for the normal derivative on the embedded boundary, and the natural or saturation-charge condition on the interface between the gas and the dielectrics.
The embedded-boundary stencils use the same neighbourhoods and least-squares fits as those of ``FieldSolverGMG``, but are built from PETSc rows only (cells on the same level, coarse-fine ghost cells through their interpolation stencils, and cells on the next finer level in place of cells covered by it), and use one order and one weight (``eb_order``, ``eb_weight``) for both electrodes and interfaces.
With the same order and weight, the two solvers agree to the solver tolerance.

The rows of the matrix are volume-weighted: the kappa-weighted divergence of each cell is multiplied by :math:`(\Delta x_l/\Delta x_0)^D` on level :math:`l`, and the right-hand side carries the same weights.
This does not change the solution, but without it the row scale grows by :math:`r^2` per level (:math:`r` the refinement ratio), and a flux through a refinement boundary enters the fine and the coarse row with weights that differ by the volume ratio.
Algebraic multigrid, which assumes a nearly symmetric matrix, converges much more slowly on such a matrix; in ``Exec/Examples/Electrostatics/PETSc`` the weighting cut the number of GMRES iterations by a factor of about three.
The matrix is still not symmetric: the coarse-fine interpolation stencils and the embedded-boundary stencils are one-sided.

Solver configuration
____________________

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolverAMG.cpp
   :language: c++
   :start-at: FieldSolverAMG::options()
   :end-at: return table;
   :caption: Options of the ``FieldSolverAMG`` class.

The domain boundary conditions (``bc.<coord>.<side>``), ``jump_bc``, ``kappa_source`` and ``plt_vars`` are as for ``FieldSolverGMG``.
The remaining options configure PETSc:

* ``ksp_type`` is the outer Krylov solver, any PETSc KSP type (e.g. ``gmres``, ``fgmres``, ``bicgstab``, ``cg``), and ``ksp_gmres_restart`` its restart length for GMRES and FGMRES.
* ``ksp_rtol``, ``ksp_atol`` and ``ksp_max_iter`` are its exit criteria. They apply to the volume-weighted system, so fine-level residuals count less than coarse-level ones. Note also that GMRES measures the relative tolerance in the preconditioned norm, so the true residual can be larger than ``ksp_rtol`` suggests.
* ``petsc_verbosity`` controls the output of the solve. At 1 and above the residual is printed at every Krylov iteration, in the norm the KSP tests convergence on and relative to its first iteration. At 2 and above the true residual :math:`b - Ax`, relative to :math:`b`, is printed too, at the cost of computing it every iteration. At 3 and above the solver and the preconditioner (e.g. the levels of the algebraic multigrid hierarchy) are printed to standard output after each solve.
* ``pc_type`` is the PETSc preconditioner. With ``"jump_bc": "saturation_charge"`` it is applied to each phase separately, see below.
* ``amg_smoother_ksp``, ``amg_smoother_pc`` and ``amg_smoother_its`` set the smoother on each level of a multigrid preconditioner. The default, Chebyshev with SOR, is more robust than PETSc's default (Chebyshev with Jacobi) for the rows of small cut cells.
* ``gamg_threshold`` and ``gamg_aggressive_coarsening`` control how GAMG builds its coarse levels; other preconditioners ignore them. GAMG groups each unknown with its strongly connected neighbours, and each group becomes one unknown on the next coarser level. Connections weaker than ``gamg_threshold``, relative to the diagonal, are not followed when forming the groups (a negative value follows all of them). A threshold of 0.01--0.02 keeps groups from forming across the weak couplings of small cut cells and refinement boundaries, which speeds up convergence, at the cost of smaller groups and thus more memory in the hierarchy; larger values can make the setup very expensive. ``gamg_aggressive_coarsening`` is the number of levels, from the finest, that are coarsened aggressively, i.e. grouped over neighbours of neighbours. This makes the hierarchy much smaller but each coarse level cruder, so the solve takes more iterations.
* ``eb_order`` and ``eb_weight`` are the order and the least-squares weight of the embedded-boundary stencils. ``eb_order`` must not exceed ``mesh.mg_interp_radius``.

With the saturation charge, the gas side of the interface has no flux, so no gas row of the matrix depends on a dielectric row.
An algebraic multigrid hierarchy over the whole matrix forms coarse unknowns across the interface, and does not converge on such a matrix.
``FieldSolverAMG`` then preconditions with a PETSc field split with one field per phase, solved one after the other (gas, then dielectric), each with one application of ``pc_type`` and the ``amg_smoother_*`` and ``gamg_*`` settings.
The fields can be configured with the PETSc options prefixes ``-fieldsolveramg_fieldsplit_gas_`` and ``-fieldsolveramg_fieldsplit_solid_``, e.g. ``-fieldsolveramg_fieldsplit_gas_pc_gamg_threshold``; options for the preconditioner of the whole matrix, such as ``-fieldsolveramg_pc_gamg_threshold``, do not apply to the fields.
Giving ``-fieldsolveramg_pc_type`` to PETSc replaces the field split by that preconditioner on the whole matrix.
With the natural jump condition the phases are coupled both ways, and ``pc_type`` is applied to the whole matrix.

With ``verbosity`` above 1, each solve ends with a summary in the same form as ``FieldSolverGMG``'s Krylov solvers, e.g.

.. code-block:: text

   FieldSolverAMG - gmres converged (rel.res = 3.96903e-10, unweighted rel.res = 5.36091e-10, |r| = 0.0169176, |r_zero| = 4.26241e+07, iters = 13, reason = CONVERGED_RTOL)

where ``rel.res`` is the true residual :math:`|b - Ax|_2` of the volume-weighted system relative to the zero-residual :math:`|b|_2`, and ``unweighted rel.res`` the same with the row weights removed from both.
``|r|`` and ``|r_zero|`` are the weighted norms.

Any other PETSc option can be given with the prefix ``fieldsolveramg_`` through the ``PETSC_OPTIONS`` environment variable, e.g.

.. code-block:: bash

   PETSC_OPTIONS="-fieldsolveramg_pc_gamg_agg_nsmooths 1 -fieldsolveramg_ksp_view_mat binary:A.bin" mpirun -x PETSC_OPTIONS -np 4 $(discharge binary case.json) run case.json

The smoother, ``gamg`` and preconditioner settings given this way take precedence over the options of the case file.
PETSc options cannot be given on the command line, since every argument after the case file must be an override of the form ``path=value``.

Limitations
___________

* Periodic domains are not supported.
* A multi-valued cell cannot be a row: ``FieldSolverAMG`` aborts if a multi-valued cell is not covered by a finer grid.
  Such cells occur where a feature of the geometry, such as a thin plate or a narrow gap, is thinner than the cell.
  Refining the grid until the feature is resolved removes them from the rows, e.g. through ``driver.refine_electrodes`` and ``driver.refine_dielectrics``.
  ``FieldSolverGMG`` supports multi-valued cells.
* With the saturation charge condition, the AMG solve can converge slowly on complex geometries.
* As in ``FieldSolverGMG``, a cut cell where no least-squares fit is accepted (see :ref:`Chap:LinearSolverDirichletBC`) has no flux through its EB face, and its potential is determined by its other faces only. With ``verbosity`` above 0, ``FieldSolverAMG`` prints the number of such cells, counted per phase, when it sets up the solver.
* With the saturation charge condition, an interface cell without a stencil on the gas side gets a zero normal derivative on both sides, and hence no surface charge, in both solvers.

.. _Chap:FieldSolverMG:

FieldSolverMG
-------------

``FieldSolverMG`` solves :eq:`Poisson` with geometric multigrid, as ``FieldSolverGMG`` does, and repeats the solve with algebraic multigrid, as ``FieldSolverAMG`` does, when geometric multigrid fails to converge.
It is chosen like any other ``FieldSolver``, with ``"type": "FieldSolverMG"`` in ``stepper.field``.
The algebraic multigrid fallback requires a build with ``USE_PETSC = TRUE`` (see :ref:`Chap:Installation`).
Without PETSc, ``FieldSolverMG`` solves with geometric multigrid only.

How it works
____________

``FieldSolverMG`` holds a ``FieldSolverGMG`` and, in PETSc builds, a ``FieldSolverAMG``.
The two solvers share the data of ``FieldSolverMG`` (the potential, the space and surface charge, the electric field and the permittivities), and they read their options from the one ``stepper.field`` block of the case file.
The boundary conditions, the interface condition, the plot variables and the embedded-boundary stencils are therefore given once, and agree in the two solvers.

Each solve goes through the geometric multigrid solver chain first (``gmg_solver``, e.g. ``["gmg", "bicgstab"]``, see :ref:`Chap:MultigridTuning`).
If the chain does not converge, the potential is reset to the initial guess of the solve, and the solve is repeated with algebraic multigrid.
The algebraic multigrid solver is only set up the first time it is needed after a regrid, so a simulation in which geometric multigrid always converges does not pay for it.
Permittivities that were given with ``setSolverPermittivities``, e.g. by a semi-implicit time stepper, are passed on to it when it is set up.

Once algebraic multigrid has rescued a solve, the following solves go straight to it, and geometric multigrid is tried again every ``amg_retry_interval`` solves.
If geometric multigrid then converges, ``FieldSolverMG`` returns to it.
The switches are printed to the ``pout`` files, e.g.

.. code-block:: text

   FieldSolverMG::solve -- geometric multigrid did not converge; falling back to algebraic multigrid
   FieldSolverMG::solve -- geometric multigrid converged again

Geometric and algebraic multigrid assemble the operator differently, so a solve that falls back gives a slightly different discrete solution, within the solver tolerances.

Solver configuration
____________________

.. literalinclude:: ../../../../Source/Electrostatics/CD_FieldSolverMG.cpp
   :language: c++
   :start-at: FieldSolverMG::options()
   :end-at: return table;
   :caption: Options of the ``FieldSolverMG`` class.

The domain boundary conditions (``bc.<coord>.<side>``), ``jump_bc``, ``kappa_source``, ``plt_vars`` and ``use_regrid_slopes`` are as for ``FieldSolverGMG``.
The remaining options are:

* ``bc_order`` and ``bc_weight`` are the order and the least-squares weight of the embedded-boundary stencils on electrodes and on dielectric interfaces, in both solvers. They replace ``gmg_bc_order``, ``gmg_bc_weight``, ``gmg_jump_order`` and ``gmg_jump_weight`` of ``FieldSolverGMG``, and ``eb_order`` and ``eb_weight`` of ``FieldSolverAMG``.
* ``amg_fallback`` turns the algebraic multigrid fallback on or off. It is ignored, with a message in the ``pout`` files, in builds without PETSc.
* ``amg_retry_interval`` is the number of solves between each time geometric multigrid is tried again, after algebraic multigrid rescued a solve. With 1, every solve tries geometric multigrid first.
* The options that start with ``gmg_`` configure geometric multigrid. They are the options of ``FieldSolverGMG``, where ``solver`` and ``krylov_*`` are named ``gmg_solver`` and ``gmg_krylov_*``. See :ref:`Chap:MultigridTuning`.
* The other options configure algebraic multigrid, and are those of ``FieldSolverAMG`` (see :ref:`Chap:FieldSolverAMG`).

The defaults are chosen for robustness rather than speed on simple geometries: second-order embedded-boundary stencils, the ``["ras", 4]`` smoother, a BiCGStab solver preconditioned by geometric multigrid, with algebraic multigrid as its fallback, and order-1 stencils on the coarsened multigrid levels (``gmg_reduce_order``).

Limitations
___________

The fallback is skipped, with a message in the ``pout`` files when geometric multigrid fails, when algebraic multigrid does not support the problem:

* when the domain is periodic, or
* when ``bc_order`` exceeds the coarse-fine interpolation radius (``mesh.mg_interp_radius``).

In PETSc builds, a grid with multi-valued cells aborts when the PETSc row map is set up, whichever field solver is used.

Frequency dependent permittivity
--------------------------------

Frequency-dependent permittivities are fundamentally supported by the ``chombo-discharge`` elliptic discretization but none of the solvers implement it.
Recall that the polarization (in frequency space) is

.. math::

   \mathbf{P}(\omega) = \epsilon_0\chi(\omega)\mathbf{E}(\omega),

where :math:`\chi(\omega)` is the dielectric susceptibility.

There are two forms through which ``chombo-discharge`` can support frequency-dependent permittivities: through convolution or through auxiliary differential equations (ADEs).

Convolution approach
____________________

In the time domain, the displacement field is:

.. math::

   \mathbf{D}(t_k) = \epsilon_0\mathbf{E}(t_k) + \epsilon_0\int_0^{t_k} \chi(t)\mathbf{E}(t_k-t)\text{d}t.

There are various forms of discretizing the integral.
E.g. with the trapezoidal rule then

.. math::

   \begin{split}
   \int_0^{t_k}\chi(t)\mathbf{E}(t-t)\text{d}t &= \sum_{n=0}^{k-1} \int_{t_n}^{t_{n+1}}\chi(t)\mathbf{E}(t_k-t)\text{d}t \\
   &\approx \frac{1}{2}\sum_{n=0}^{k-1}\Delta t_n\left[\chi(t_n)\mathbf{E}(t_k-t_n) + \chi(t_{n+1})\mathbf{E}(t_k-t_{n+1})\right] \\
   &= \frac{\Delta t_0}{2}\chi_0\mathbf{E}(t_k) + \frac{1}{2}\sum_{n=1}^{k-1}\Delta t_n\chi_n\mathbf{E}(t_k-t_n) + \frac{1}{2}\sum_{n=0}^{k-1}\Delta t_n\chi_{n+1}\mathbf{E}(t_k-t_{n+1})
   \end{split}

The Gauss law becomes

.. math::

   \begin{split}
   \nabla\cdot\left[\left(1+\frac{\chi_0\Delta t_0}{2}\right)\mathbf{E}(t_k)\right] &= \frac{\rho(t_k)}{\epsilon_0}\\
   &- \nabla\cdot\left[\frac{1}{2}\sum_{n=1}^{k-1}\Delta t_n\chi_n\mathbf{E}(t_k-t_n) + \frac{1}{2}\sum_{n=0}^{k-1}\Delta t_n\chi_{n+1}\mathbf{E}(t_k-t_{n+1})\right].
   \end{split}

Note that the dispersion enters as an extra term on the right-hand side, emulating a space charge.
Unfortunately, inclusion of dispersion means that we must store :math:`\mathbf{E}(t_n)` for all previous time steps.

Auxiliary differential equation
_______________________________

With the ADE approach we seek a solution to :math:`\mathbf{P}(\omega) = \epsilon_0\chi(\omega)\mathbf{E}(\omega)` in the form

.. math::

   \sum_k a_k(i\omega)^k\mathbf{P}(\omega) = \epsilon_0\mathbf{E}(\omega),

where :math:`\sum a_k(i\omega)^k` is the Taylor series for :math:`1/\chi(\omega)`.
This can be written as a partial differential equation

.. math::
   
   \sum_{k}a_k\partial_t^k\mathbf{P}(t) = \epsilon_0\mathbf{E}(t).

This equation can be discretized using finite differences, and centering the solution on :math:`t_k` with backward differences yields an expression

.. math::
   
   \mathbf{P}^k = \epsilon_0C_0^k\mathbf{E}^k - \sum_{m>0} C_m^k\mathbf{P}^{k-m}.

where :math:`C_k` are stencil coefficients to be worked out for each case. 
The displacement field :math:`\mathbf{D}^k = \epsilon_0 \mathbf{E}^k + \mathbf{P}^k` is then

.. math::

   \mathbf{D} = \epsilon_0(1 + C_0^k)\mathbf{E} - \sum_{m>0} C_m^k\mathbf{P}^{k-m}.

The Gauss law yields

.. math::

   \nabla\cdot\left[\left(1 + C_0^k\right)\mathbf{E}^k\right] = \frac{\rho}{\epsilon_0} - \frac{1}{\epsilon_0}\nabla\cdot\sum_{m>0} C_m^k\mathbf{P}^{k-m}.

Unlike the convolution approach, this only requires storing terms required for the ADE description. 
This depends both on the order of the ADE, as well as its discretization.
Normally, the ADE is a low-order PDE and a few terms are sufficient.    
   
Limitations
-----------

.. warning::

   There is currently a bug where having a dielectric interface align *completely* with a grid face will cause the cell to be identified as an electrode EB.
   This bug is due to the way ``Chombo`` handles cut-cells that align completely with a grid face.
   In this case the cell with volume fraction :math:`\kappa = 1` will be identified as an irregular cell.
   For the opposite phase (i.e., viewing the grids from inside the boundary) the situation is opposite and thus the two "matching cells" can appear in different grid patches.
   A fix for this is underway.
   In the meantime, a sufficient workaround is simply to displace the dielectric slightly away from the interface (any non-zero displacement will do).

Example application(s)
----------------------

Example applications that use the electrostatics capabilities are:

* :ref:`Chap:ElectrostaticsModel`.
* :ref:`Chap:CdrPlasmaModel`.   
