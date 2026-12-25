.. _Chap:ComputationalGeometry:

ComputationalGeometry
=====================

``ComputationalGeometry`` holds the geometry of a simulation: its electrodes and dielectrics, the implicit functions of the gas and solid phases, and the generation of the cut cells from them.
It reads the geometry from an ``.ebg`` file named by ``geometry.file`` (see `Geometries from .ebg files`_), or has no solid objects with ``"file": "regular"``.

.. tip::

   Here is the :doxy:`ComputationalGeometry C++ API <classComputationalGeometry>`, declared in :doxy:`CD_ComputationalGeometry.H <CD__ComputationalGeometry_8H>`.

Electrodes, dielectrics and phases
----------------------------------

Every object is described by an implicit function, which is positive inside the object and negative outside, and is (an approximation to) a signed distance function where possible (see :ref:`Chap:GeometryRepresentation`).
From the file, ``ComputationalGeometry`` builds

* a list of electrodes, each with its implicit function, whether it is live, and the fraction of the applied voltage it is held at,
* a list of dielectrics, each with its implicit function and relative permittivity,
* the implicit function of the *gas phase*, which is everything outside the electrodes and dielectrics, and
* the implicit function of the *solid phase*, which is the inside of the dielectrics.

The cut cells of both phases are generated from the phase functions, with the method chosen by ``driver.geometry_generation`` (see :ref:`Chap:GeometryGeneration`).
The relative permittivity of the gas is 1.

.. _Chap:Electrode:

:doxy:`Electrode <classElectrode>` holds the implicit function (``getImplicitFunction``), whether the electrode is live (``isLive``) and its voltage fraction (``getFraction``).
The field solver holds a live electrode at the applied voltage times its fraction, and grounds the others.

.. _Chap:Dielectric:

:doxy:`Dielectric <classDielectric>` holds the implicit function and the relative permittivity, which may be constant or a function of position.

Solvers and physics modules reach the parts with ``getElectrodes()`` and ``getDielectrics()``, e.g. to find which object a particle hit, and the phase functions with ``getImplicitFunction(phase::gas)`` and ``getImplicitFunction(phase::solid)``.
Each part also carries the name of its material in the file (``getMaterial``), so that physics modules can tell materials apart.

.. _Chap:EBGFile:

Geometries from .ebg files
--------------------------

``ComputationalGeometry`` reads its electrodes and dielectrics from a file written in the EBGeometry language.
The language itself, with its shapes, operations, regions, materials and domains, is described in the `EBGeometry language guide <https://ebgeometry.github.io/EBGeometry/Language.html>`_, and its grammar and error messages in the `EBGeometry language reference <https://ebgeometry.github.io/EBGeometry/LanguageReference.html>`_.
The language gives material and surface-group properties no meaning of their own.
This section describes the ones ``chombo-discharge`` reads, and how it turns the file into electrodes and dielectrics.

Writing a geometry
__________________

The file :file:`$DISCHARGE_HOME/Source/Geometry/template.ebg` is the starting point for a new geometry; the templates that ``discharge new <Module> <dir>`` copies come with a geometry file of their own.
It describes a live rod above a dielectric slab on a grounded plate, and fits the domain :math:`-1 < x, y, z < 1`:

.. code-block:: text

   ebg 1

   param r_rod = 0.1  # The radius of the rod
   param gap   = 0.3  # The distance from the rod's tip to the slab
   param slab  = 0.2  # The thickness of the slab
   param eps   = 4    # The relative permittivity of the slab

   plate_top = -0.8
   slab_top  = plate_top + slab

   material metal  { kind = "electrode", live = true }
   material ground { kind = "electrode", live = false }
   material solid  { kind = "dielectric", permittivity = eps }

   object overlay {
     region plate = box((-2, -2, -2), (2, plate_top, 2)) material ground
     region slab  = box((-2, plate_top, -2), (2, slab_top, 2)) material solid
     region rod   = capsule((0, slab_top + gap, 0), (0, 2, 0), r_rod).label("rod") material metal
   }

   domain refinement {
     group rod  = label("rod") { max_refine = 2 }
     group rest = remaining() { max_refine = 1 }
   }

Line by line:

* ``ebg 1`` is the version of the language, on the first line of every file.
* A ``param`` is a value that can be set from the case file without changing the ``.ebg`` file, e.g. ``"params": { "gap": 0.5 }`` in the ``geometry`` block.
  ``plate_top`` and ``slab_top`` are plain values, which can not be set from outside.
* Each ``material`` gives its ``kind`` and the keys of that kind, see `Materials and their keys`_.
  ``metal`` is a live electrode, ``ground`` a grounded electrode and ``solid`` a dielectric with relative permittivity ``eps``.
* ``box`` and ``capsule`` are built-in shapes, see the `EBGeometry shape list <https://ebgeometry.github.io/EBGeometry/LanguageShapes.html>`_.
  ``.label("rod")`` names the rod's surface so that the refinement domain can select it.
* ``object overlay`` holds the regions.
  Each region is a shape and a material, and lies on top of the ones written before it, see `Overlay order`_.
  Everything outside the regions is gas.
* ``domain refinement`` limits how far geometric tags refine near the rod and near the other surfaces, see `Refinement limits`_.

To use the file, copy it into the run directory and name it in the case file:

.. code-block:: json

   "geometry": {
     "file": "template.ebg",
     "params": { "gap": 0.5 }
   }

The shapes reach beyond the domain, so that the plate and the slab fill it from side to side and the rod enters through the upper boundary.
The file is 3D; a 2D simulation slices it through :math:`z = 0`, see `Dimensions`_.

Options
_______

The options of ``ComputationalGeometry`` are in the ``geometry`` block of the case file (see :ref:`Chap:ReferenceCase`):

* ``file`` names the file, relative to the run directory, or is ``"regular"`` (the default) for a geometry without solid objects.
  Every MPI rank reads the file itself.
* ``domain`` names a domain of the file; surface integrals use its surface groups (see :ref:`Chap:Diagnostics`).
  A name the file does not define stops the run.
* ``verbose`` makes every member function announce itself in ``pout``.
* ``profile`` reports the levels and timings of the grid generation.
* ``refine_angles`` splits irregular boxes whose normals differ by more than this angle, 5 degrees by default.
* ``tag_boxes`` is a list of boxes restricting geometric tags, see :ref:`Chap:SpatialDiscretization`.
* ``polyhedral`` and ``scan`` hold the options of the polyhedral generator and of the ``chombo-discharge`` generator, chosen by ``driver.geometry_generation``.

``params`` sets the file's params by name, each written as in the file, e.g.

.. code-block:: json

   "geometry": {
     "file": "wirewire.ebg",
     "params": { "r_wire": 0.12 }
   }

A string is passed as it stands, a number or a boolean as JSON writes it, and a list as its elements separated by spaces.
A name the file does not define stops the run, and so does any param with ``"file": "regular"``.
Params can also be set on the command line, e.g. ``geometry.params.r_wire=0.12``.

Materials and their keys
________________________

The file's ``object`` must be an ``overlay``.
Each of its regions needs a material, and each material a ``kind``:

.. list-table::
   :header-rows: 1
   :widths: 15 25 60

   * - ``kind``
     - Key
     - Meaning
   * - ``"electrode"``
     - ``live``
     - Required, ``true`` or ``false``.
       A live electrode is held at the applied voltage times its ``voltage_fraction``; an electrode that is not live is grounded.
   * - 
     - ``voltage_fraction``
     - Optional, 1 by default.
       The fraction of the applied voltage a live electrode is held at, e.g. ``-0.5`` for an electrode at minus half the voltage.
       It has no effect on an electrode that is not live.
   * - ``"dielectric"``
     - ``permittivity``
     - Required.
       The relative permittivity, which is constant and positive.
   * - ``"gas"``
     - 
     - The region is gas, as is everything outside the regions.
       A gas region is only needed where it covers a part of a region written before it.

The applied voltage is the ``voltage`` setting of the case (see :ref:`Chap:CaseFile`), which the field solver reads; it is 1 V without it.
Any other key stops the run, as does any error in the file.
A file without electrode or dielectric regions gives a geometry without solid objects; it can still carry refinement limits.
The message gives the file, line and column where they are known.

Material names
______________

Each electrode and dielectric is named after its region's material.
Physics modules can tell materials apart by these names; ``ItoKMCJSON`` applies emission and surface reactions per material (see :ref:`Chap:ItoKMCMaterials`).

Overlay order
_____________

EBGeometry lays each region of an overlay on top of the ones written before it, so the regions never overlap.
Each electrode and dielectric gets its region's own implicit function, which means that a region written on top of another covers it.
For example, a dielectric written after an electrode coats it.
Electrodes and dielectrics are numbered in the order their regions are written.

Phases
______

The gas phase is everything outside the electrode and dielectric regions, gas regions included.
The solid phase is the dielectric regions.
Each phase function takes its regions as one solid, so two regions in contact have no boundary between them, for example on the surface of a wire inside its insulation.

Dielectrics in contact
______________________

There is one solid phase, so the field solver does not resolve an interface between two dielectrics.
A cell takes the permittivity of the dielectric that contains it.
``ComputationalGeometry`` warns about every pair of dielectric regions that may touch and have different permittivities.

Refinement limits
_________________

A domain named ``refinement`` limits how far geometric tags refine near each of its surface groups.
Each group takes one key, ``max_refine``: a whole number from 0 to 1000 that bounds the finest level the grids reach near the group's surfaces, just as a tag box's depth does.
``remaining()`` selects every surface no other group holds:

.. code-block:: text

   domain refinement {
     group tip  = label("tip") { max_refine = 2 }
     group rest = remaining() { max_refine = 1 }
   }

For a tagged cell, the cell center and each of its corners is mapped to the surface closest to it within the region it is in.
The cell takes the smallest ``max_refine`` among the groups of those surfaces, and the smaller of that and the tag boxes' depth (see :ref:`Chap:SpatialDiscretization`).
A surface in no group sets no limit, and neither does a file without a ``refinement`` domain.
The domain takes no subdomains.
With polyhedral geometry generation the limits also stop the geometry from being resolved finer where ``driver.refine_electrodes`` or ``driver.refine_dielectrics`` alone would resolve it, as described for the tag boxes in :ref:`Chap:SpatialDiscretization`.

Dimensions
__________

The file is 3D.
2D simulations slice it through :math:`z = 0`, and in axisymmetric simulations the :math:`y` axis is the axis of symmetry.

As a further example, the file below describes two insulated wires along :math:`z`, with voltage fractions 0.5 and -0.5.
The sheaths are smoothly joined and written first, so the wires lie on top of them (see `Overlay order`_):

.. code-block:: text

   ebg 1

   param r_wire   = 0.1
   param r_sheath = 0.15
   param offset   = 0.15
   param smooth   = 0.01

   sheaths = smooth_union(infinite_cylinder((0, offset, 0), r_sheath, "z"),
                          infinite_cylinder((0, -offset, 0), r_sheath, "z"), smooth = smooth)

   material insulation { kind = "dielectric", permittivity = 4 }
   material positive   { kind = "electrode", live = true, voltage_fraction = 0.5 }
   material negative   { kind = "electrode", live = true, voltage_fraction = -0.5 }

   object overlay {
     region sheath = sheaths material insulation
     region first  = infinite_cylinder((0, offset, 0), r_wire, "z") material positive
     region second = infinite_cylinder((0, -offset, 0), r_wire, "z") material negative
   }
