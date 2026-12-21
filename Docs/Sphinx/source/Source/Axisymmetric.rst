.. _Chap:Axisymmetric:

Axisymmetric coordinates
========================

``chombo-discharge`` can be compiled for axisymmetric problems in cylindrical :math:`(r, z)` coordinates.
The computational domain is a two-dimensional box in :math:`(r, z)`, and every cell stands for the ring that it sweeps out when it is rotated about the axis :math:`r = 0`.

Building
--------

Axisymmetric builds use ``DIM=RZ`` on the ``make`` command line, e.g.

.. code-block:: bash

   make -s -j8 OPT=HIGH DEBUG=FALSE MPI=TRUE DIM=RZ

Chombo is then compiled in two dimensions, and ``chombo-discharge`` is compiled with the macro ``CD_RZ``.
The executables and libraries get the suffix ``.RZ`` in their names, so that axisymmetric and Cartesian builds do not overwrite each other, and ``make install`` installs the binary as :file:`dischargerz.ex`.
Cases for this binary have ``"dim": "RZ"``, and ``discharge run`` chooses it from that key (see :ref:`Chap:Control`).
``DIM=RZ`` must be given on the command line, and cannot be set in ``Make.defs.local``.

Conventions
-----------

* The first coordinate is the radius :math:`r` and the second the axial coordinate :math:`z`.
  Vectors such as the electric field have the components :math:`(E_r, E_z)`.
* The domain must lie at :math:`r \geq 0`, i.e. ``mesh.lo_corner`` must have a non-negative first component.
  A domain that starts at :math:`r = 0` has the symmetry axis as its low :math:`r` boundary.
  A domain that starts at :math:`r > 0` is hollow.
* Geometries are bodies of revolution about the axis.
  The implicit functions are evaluated in :math:`(r, z)`, e.g. a sphere centred on the axis is a circle centred at :math:`(0, z_0)`.
* The embedded boundary is generated with ``driver.geometry_generation`` set to ``"polyhedral"``, which computes the cut-cell volumes, areas and centroids with the radius as a weight.
  The other geometry generators are refused.

Discretization
--------------

All finite-volume operators use the physical cell volumes :math:`2\pi r_c\Delta r\Delta z` and face areas :math:`2\pi r_f\Delta z` (radial faces) and :math:`2\pi r_c\Delta r` (axial faces), with the corresponding radius-weighted volume and area fractions in cut cells.
They are collected in the ``Measure`` namespace (``Source/Utilities/CD_Measure.H``), which also gives the Cartesian values in Cartesian builds.
Faces on the axis have zero area, so no flux crosses the axis whatever the boundary condition says.
Coarsening, interpolation between levels, refluxing and cut-cell redistribution are weighted by the radius, so that they conserve the physical mass.

Boundary conditions on the axis
_______________________________

The axis is a boundary of the computational domain and needs a boundary condition in the case file, normally ``bc.x.lo`` of each solver block.

* The field solver and the Eddington SP1 radiative transfer solver require ``["neumann", 0.0]`` on the axis, and stop with an error otherwise.
* For the convection-diffusion-reaction solvers the choice does not matter since the axis faces have zero area, and ``"wall"`` is the natural one:

.. code-block:: json

   "stepper": {
     "field": { "type": "FieldSolverGMG", "bc": { "x": { "lo": ["neumann", 0.0] } } },
     "cdr": { "type": "CdrCTU", "*": { "bc": { "x": { "lo": "wall" } } } }
   }

Particles
---------

A computational particle at :math:`(r, z)` stands for a ring, and its weight is the number of physical particles on the ring.
Particles move in three dimensions: a particle is placed at :math:`(r, 0, z)`, moved, and projected back onto :math:`(r, z)` by :math:`r' = \sqrt{x^2 + y^2}`.
Diffusion steps are three-dimensional Gaussian displacements, so that there is no drift term that is singular on the axis, and a particle never gets a negative radius.
A step that carries a particle through :math:`r = 0` continues on the other side of the axis, at the radius :math:`|r|`, so that the axis never absorbs particles.

Deposition onto the mesh divides by the physical cell volumes.
The part of a CIC or TSC cloud that lies beyond the axis is deposited into the cell mirrored about it, as at every other domain face.
With planar cloud weights this would put too much into the cells next to the axis: for a uniform density, about 9% too much into the axis cell with CIC and 17% with TSC.
A small share of each cloud is therefore moved outward across every radial face, by the amount that makes the deposit of a uniform density exact in every cell.
The clouds still sum to the particle weight.
Interpolation reads the cells mirrored about the axis, where the radial component of a vector changes sign, so that linear fields are interpolated exactly up to the axis.
All the cut-cell deposition methods are available, including ``mirror``.
The mirror image is reflected across the embedded boundary in :math:`(r, z)`, and its weight is multiplied by :math:`r'/r`, the ratio of the image radius to the particle radius, because the volume element is :math:`2\pi r\,dr\,dz`.

Particles that are drawn in a region, e.g. as initial data, are uniform in the three-dimensional volume of that region.
A box in :math:`(r, z)` is the body of revolution of the box, and a sphere or a Gaussian blob centred at :math:`(r_0, z_0)` is the three-dimensional one centred at :math:`(r_0, 0, z_0)`.

.. note::

   Since every computational particle off the axis stands for a ring, a stochastic fluctuation off the axis is a ring too.
   In particle simulations such as ``ItoKMC``, fluctuations in ionization and photoionization can therefore grow into ring-shaped structures off the axis, where a three-dimensional simulation would grow a localized branch.
   This is a property of the stochastic model in axisymmetric coordinates, and increasing the number of computational particles or photons does not remove it.
   Use a fluid model such as ``CdrPlasma`` when a deterministic solution with suppressed fluctuations is wanted, and a three-dimensional particle simulation to study stochastic branching.

Monte Carlo photons
-------------------

``McPhoto`` photons are drawn in a random direction in three dimensions and fly in a straight line from :math:`(r, 0, z)`.
Their path projects onto a curve in :math:`(r, z)`, and the domain and embedded boundaries are crossed where that curve crosses them.
The crossings with the embedded boundaries are found by bisection, or with ``stepper.rte.*.intersection_alg`` set to ``"raycast"`` by marching along the straight line in steps of the distance to the boundary.
That distance, for a body of revolution, is the distance in :math:`(r, z)` from the projected point.
In transient mode a photon carries its azimuthal velocity :math:`v_\theta` as well as :math:`(v_r, v_z)`.
After each step it is placed at azimuth zero again, and its velocity is resolved along the new radial and azimuthal directions.

Output
------

Plot files are written in :math:`(r, z)`.
Axisymmetric plot and checkpoint files record the coordinate system, and a restart from a file written with the other coordinate system is refused.

Limitations
-----------

* ``state`` redistribution in the convection-diffusion-reaction solvers is not supported. The default of ``which_redistribution`` is ``"state"``, so axisymmetric cases set it to ``"volume"`` in ``stepper.cdr["*"]``.
