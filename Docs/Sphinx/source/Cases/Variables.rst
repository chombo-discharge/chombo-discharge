.. _Chap:CaseVariables:

Variables, derived variables and integrals
==========================================

Published variables
-------------------

The time stepper, its solvers and physics, the cell tagger and the driver each publish their variables, under the path of their block in the case.
These are the variables of the plot files, and the variables that derived variables, integrals and the ``ExpressionTagger`` read:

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
   * - ``driver.levelset``, ``driver.ranks``, ``driver.loads``
     - The level-set functions, and the MPI ranks and computational loads of each realm.

A solver of a single species, such as the CDR solver of ``AdvectionDiffusion``, has no species name in the path: ``stepper.cdr.phi``.

In a plot file, a vector variable is written as one component per direction, with ``.x``, ``.y`` and ``.z`` appended (``stepper.field.E.x``), and a variable with named components with the component name appended (``driver.levelset.gas``).

A solver publishes only the variables its ``plt_vars`` option lists, and the driver those that ``driver.plt_vars`` lists.
Derived variables, integrals and tagger conditions can read only published variables that are plotted, that are scalars or vectors, and that are defined in the cells (not only on the embedded boundary).

The variables of a run are the plotted variables of the plot files it writes; ``h5dump -A -g / <plot file>`` lists them as the ``component_<n>`` attributes.

Mesh variables
--------------

Derived variables, integrals and tagger conditions may also use these variables of the mesh:

.. list-table::
   :widths: 20 80
   :header-rows: 1

   * - Name
     - Value
   * - ``pos``
     - The cell centre, a vector. In RZ, ``pos.x`` is the radius and ``pos.y`` the axial coordinate.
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

Four operators take the name of a published or derived variable, not an expression:

* ``grad(phi)``, the gradient of a scalar, computed with the cell-centred gradient of ``AmrMesh`` after the ghost cells of ``phi`` are filled;
* ``div(v)``, the divergence of a vector, as the sum of the gradients of its components, with the term :math:`v_r/r` in axisymmetric coordinates;
* ``max_all(phi)`` and ``min_all(phi)``, the largest and smallest value of a scalar over the valid cells of every level that are not covered.

A derived name may not contain dots. A vector derived variable is written as ``<name>.x``, ``<name>.y`` and ``<name>.z``.

Derived variables are evaluated at cell centres on the gas phase, for each plot file, on the valid cells of every level.
Covered cells are 0, and the values are averaged from finer to coarser levels, weighted by volume fraction.
Each variable an expression reads is filled once per plot file; nothing is kept from one plot file to the next.
In a cell with several volumes, the volumes are not evaluated separately.

.. _Chap:Integrals:

Integrals
---------

The ``integrals`` block of a case names integrals of scalar expressions over the gas volume or over the embedded boundary:

.. code-block:: json

   "integrals": {
     "mass":      { "integrand": "stepper.cdr.phi", "over": "volume" },
     "area_left": { "integrand": "1", "over": "surface", "surface_group": "left" },
     "flux_left": { "integrand": "dot(n, stepper.field.E)", "over": "surface", "surface_group": "left" }
   }

An integrand may use whatever a derived variable may use, including the derived variables.
For each plot file, the integrals are computed after the derived variables, and :file:`integrals.<segment>.csv` in the output directory gets a row with the time step, the time and the integrals, in the order of the case.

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
