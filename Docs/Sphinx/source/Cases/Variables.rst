.. _Chap:CaseVariables:

Variables, derived variables and diagnostics
============================================

Published variables
-------------------

The time stepper, its solvers and physics, the cell tagger and the driver each publish their variables, under the path of their block in the case.
These are the variables of the plot files, and the variables that derived variables, diagnostics and the ``ExpressionTagger`` read:

.. list-table:: Examples of published variables.
   :widths: 35 65
   :header-rows: 1

   * - Name
     - Variable
   * - ``stepper.field.phi``
     - The electric potential, from the field solver in ``stepper.field``.
   * - ``stepper.field.E``
     - The electric field, a vector.
   * - ``stepper.cdr.e.phi``
     - The density of the CDR species ``e``.
   * - ``stepper.cdr.e.vel``
     - The drift velocity of ``e``, a vector.
   * - ``stepper.rte.Bourdon1.phi``
     - The isotropic photon density of the radiative transfer species ``Bourdon1``.
   * - ``stepper.surface.phi``
     - The surface charge.
   * - ``stepper.physics.<name>``
     - A variable of the physics model, named by the model, such as ``stepper.physics.Townsend ionization coefficient``.
   * - ``tagger.<name>``
     - A variable of the cell tagger.
   * - ``driver.levelset``, ``driver.ranks``, ``driver.loads``, ``driver.tags``
     - The level-set functions, the MPI ranks and computational loads of each realm, and the tagged cells.

A solver of a single species, such as the CDR solver of ``AdvectionDiffusion``, has no species name in the path: ``stepper.cdr.phi``.

In a plot file, a vector variable is written as one component per direction, with ``.x``, ``.y`` and ``.z`` appended (``stepper.field.E.x``), and a variable with named components with the component name appended (``driver.levelset.gas``).

A solver publishes every variable it can plot, and its ``plot_vars`` option selects the ones that go into the plot files; the driver's ``driver.plot_vars`` does the same for the driver.
Derived variables, diagnostics and tagger conditions can read every published variable that is a scalar or a vector and that is defined in the cells (not only on the embedded boundary), whether it is plotted or not.
The exceptions are ``stepper.conductivity`` and ``stepper.J`` of ``ItoKMC``, which are computed only for the plot files and can be read only when they are plotted.

The plotted variables of a run are listed in its plot files; ``h5dump -A -g / <plot file>`` shows them as the ``component_<n>`` attributes.

Mesh variables
--------------

Derived variables, integrands and tagger conditions may also use these variables of the mesh:

.. list-table::
   :widths: 20 80
   :header-rows: 1

   * - Name
     - Value
   * - ``pos``
     - The cell center, a vector. In RZ, ``pos.x`` is the radius and ``pos.y`` the axial coordinate.
   * - ``x``, ``y``, ``z``
     - The components of ``pos``.
   * - ``t``
     - The time.
   * - ``dx``
     - The cell size in each direction, a vector.
   * - ``dx_max``, ``dx_min``
     - The largest and smallest cell size of the cell.
   * - ``level``
     - The level of the cell.
   * - ``n``
     - The unit normal of the embedded boundary, out of the gas, in cut cells; 0 in other cells.

.. _Chap:DerivedVariables:

Derived variables
-----------------

The ``derived`` block of a case defines variables by expressions, which are written to every plot file under their names:

.. code-block:: json

   "derived": {
     "grad_phi": "grad(stepper.cdr.phi)",
     "relative_gradient": "norm(grad_phi) * dx_max / max_all(stepper.cdr.phi)",
     "radius": "norm(pos)"
   }

An expression may use

* the published variables (above), with the values they plot;
* the derived variables before it in the block;
* the mesh variables (above);
* the functions, constants and parameters of the case (:ref:`Chap:CaseExpressions`).

Six operators take the name of a published or derived variable, or of one component of a vector variable such as ``stepper.field.E.y``, not an expression:

* ``grad(phi)``, the gradient of a scalar, computed with the cell-centered gradient of ``AmrMesh`` after the ghost cells of ``phi`` are filled;
* ``div(v)``, the divergence of a vector, as the sum of the gradients of its components, with the term :math:`v_r/r` in axisymmetric coordinates;
* ``max_all(phi)`` and ``min_all(phi)``, the largest and smallest value over the valid cells of every level that are not covered: a number for a scalar, and for a vector a vector of the largest or smallest value of each component, which may come from different cells;
* ``argmax(phi)`` and ``argmin(phi)``, the position of the cell center where a scalar is largest or smallest, as ``pos`` gives it. Ties go to the first such cell, counting the levels from the coarsest and the boxes in order, on the lowest MPI rank that has one. They take a scalar; for a vector, take its norm in a derived variable, or one component.

The results of ``max_all``, ``min_all``, ``argmax`` and ``argmin`` are the same in every cell, so ``norm(pos - argmax(phi)) < 1e-3`` is true near the maximum of ``phi``.

A derived name may not contain dots. A vector derived variable is written as ``<name>.x``, ``<name>.y`` and ``<name>.z``.

Derived variables are evaluated at cell centers on the gas phase, for each plot file, on the valid cells of every level.
Covered cells are 0, and the values are averaged from finer to coarser levels, weighted by volume fraction.
Each variable an expression reads is filled once per plot file; nothing is kept from one plot file to the next.
In a cell with several volumes, the volumes are not evaluated separately.

.. _Chap:Diagnostics:

Diagnostics
-----------

The ``diagnostics`` block of a case names the columns of :file:`diagnostics.csv` in the output directory, a table of numbers against time.
A column is an integral of a scalar expression over the gas volume or the embedded boundary, or a value:

.. code-block:: json

   "derived": {
     "Emag": "norm(stepper.field.E)"
   },
   "diagnostics": {
     "mass":      { "integrand": "stepper.cdr.phi", "over": "volume" },
     "area_left": { "integrand": "1", "over": "surface", "surface_group": "left" },
     "flux_left": { "integrand": "dot(n, stepper.field.E)", "over": "surface", "surface_group": "left" },
     "E_max":     { "value": "max_all(Emag)" },
     "E_max_at":  { "value": "argmax(Emag)" },
     "Ey_min":    { "value": "min_all(stepper.field.E.y)" },
     "E_range":   { "value": "max_all(stepper.field.E)" }
   }

The names are letters, digits and underscores, not starting with a digit.
Each row holds the time step, the time and the columns, in the order of the case.

* An integrand may use whatever a derived variable may use, including the derived variables.
* A value is evaluated once per row, not in every cell.
  It may use ``max_all``, ``min_all``, ``argmax`` and ``argmin`` of any published or derived variable, the time ``t``, and the functions, constants and parameters of the case, but no variable outside these operators.
* A vector value is written as one column per component, named with ``.x``, ``.y`` and ``.z`` appended as in the plot files: ``E_max_at.x`` and ``E_max_at.y`` in 2D.
  In axisymmetric coordinates ``.x`` is the radius and ``.y`` the axial coordinate.

When rows are written:

* by default, with each plot file;
* every ``driver.diagnostics_interval`` steps, if it is positive: 1 writes a row every step;
* when ``driver.diagnostics_dt`` is positive, at the first step that reaches or passes each multiple of it, with the time of that step. Diagnostics never shorten the time step, so the rows are not exactly ``diagnostics_dt`` apart.

With either option, rows are written on their own schedule and not with the plot files, and a fresh run starts with a row for the initial state.
A row outside a plot file prepares the plot-time data of the time stepper and the cell tagger, as a plot file does, but writes no plot file.

Integrals:

* A volume integral sums the value times the volume fraction and the cell volume over the valid cells of every level that are not covered.
* A surface integral sums the value times the area of the embedded boundary over the valid cut cells of every level.
  With ``surface_group``, it is restricted to the cut cells whose boundary centroid lies closest to that surface group of the domain that ``geometry.domain`` names in the ``.ebg`` file:

  .. code-block:: text

     domain surfaces {
       group left  = label("left")
       group right = remaining()
     }

Volumes and areas are those of the coordinate system, so in axisymmetric coordinates they include the factor :math:`2\pi r`.
The sums are taken box by box and then over the MPI ranks, so the number of OpenMP threads does not change them; the number of ranks may change their last bits.

The file and restarts:

* A fresh run writes :file:`diagnostics.csv` afresh.
* A restart from step :math:`N` keeps the rows up to step :math:`N`, drops the rest, and appends, so that the file describes the run that led to the current state without repeated times.
* If the columns differ from those of the file, the restart renames the old file :file:`diagnostics.to_step_<step>.csv`, after its last step, and starts a new one.
* Changes to the diagnostics block take effect when the run is restarted, as for the derived block.
