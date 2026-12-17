.. _Chap:ComputationalGeometry:

ComputationalGeometry
=====================

``ComputationalGeometry`` is the class that implements geometries in ``chombo-discharge``.
In principle, geometries consist of electrodes and dielectrics but there are many problems where the actual nature of the EB is irrelevant (such as fluid flow).
For other problems, such as ones involving electric fields, the classification into electrodes and dielectrics are obviously important.

.. tip::

   Here is the `ComputationalGeometry C++ API <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classComputationalGeometry.html>`_.
   
``ComputationalGeometry`` reads the geometry from an ``.ebg`` file, see :ref:`Chap:EBGFile`.
With ``ComputationalGeometry.file = regular`` the geometry has no solid objects.
The file fills in the class members specified in :numref:`ComputationalGeometryMembers`.

.. _ComputationalGeometryMembers:		    
.. literalinclude:: ../../../../Source/Geometry/CD_ComputationalGeometry.H
   :language: c++
   :caption: Data members of ``ComputationalGeometry`` that describe the geometry. The highlighted members are filled in from the file.
   :lines: 529-611
   :emphasize-lines: 55, 60, 83
   :dedent: 2

Here, ``m_eps0`` is the *relative gas permittivity* (which is virtually always 1), ``m_electrodes`` are the electrodes for the geometry and ``m_dielectrics`` are the dielectrics for the geometry.
A geometry built from EBGeometry expressions compiles them into ``m_ebgPool`` by passing it to ``EBGeometryIF``.
These are described in detail below.

Implicit functions and compound geometries
------------------------------------------

``ComputationalGeometry`` always uses implicit functions for describing the geometry, see :ref:`Chap:GeometryRepresentation`.
These functions are analytic functions that describe the inside and outside regions of a solid object, and usually appear in the form :math:`f: \mathbb{R}^3\rightarrow \mathbb{R}`.
We point out that there *is* support in ``chombo-discharge`` for turning surface meshes into such functions, and arbitrary complex geometries can therefore be generated.
In ``chombo-discharge`` we always use signed distance functions wherever we can. 

When geometries are created, the ``ComputationalGeometry`` class first builds the implicit functions of the two material phases, gas and solid.
The *solid* phase is the part of the computational domain inside the dielectrics, while the *gas phase* is the part of the computational domain that is outside both the electrodes and the dielectrics.
Both are built from the regions of the ``.ebg`` file, see the paragraphs on overlay order and phases in :ref:`Chap:EBGFile`.

.. _Chap:Electrode:

Electrode
---------

The ``Electrode`` class is responsible for describing an electrode and also its boundary electrostatic boundary condition.
Internally, this class is lightweight and consists only of a tuple that holds an implicit function and an associated boolean value that tells whether or not the level-set function is at a live voltage or not.
The constructor for the electrode class is given in :numref:`List:Electrode`.

.. _List:Electrode:
.. literalinclude:: ../../../../Source/Geometry/CD_Electrode.H
   :caption: Constructor for the ``Electrode`` object.
   :lines: 37-44
   :language: c++
   :dedent: 2

In the code block above, the ``a_baseIF`` argument is the implicit function for the electrode object, and the ``a_live`` argument is used by some solvers in order to determine if the electrode is at a live voltage or not.
For example, if ``a_live`` is set to false, :ref:`Chap:FieldSolver` will fetch this value and determine that the electrode is at ground. 
Otherwise, if ``a_live`` is set to true then :ref:`Chap:FieldSolver` will determine that the electrode is at live voltage, and the ``a_voltageFraction`` argument is an optional argument that allows the user to set the potential to a specified fraction of the live voltage.
This is also used throughout other physics modules in ``chombo-discharge``.
The user can also set a specified fraction of the live voltage by setting the ``a_voltageFraction`` parameter to a relative fraction of the applied voltage.

.. tip::

   Here is the `Electrode C++ API <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classElectrode.html>`_ 

.. _Chap:Dielectric:

Dielectric
----------

The ``Dielectric`` class describes a dielectric similar to how ``Electrode`` describes an electrode object. 
This class is lightweight and consists of a tuple that holds a level-set function and the relative associated permittivity (just like ``Electrode`` holds an implicit function and a relative voltage). 
The constructors for this class are

.. literalinclude:: ../../../../Source/Geometry/CD_Dielectric.H
   :caption: Constructors for the ``Dielectric`` object.
   :language: c++
   :lines: 38-52
   :dedent: 2

where the ``a_baseIF`` argument is the level-set function and the second argument sets the permittivity.
In the constructor, the relative permittivity can be set to a constant (first constructor) or to a spatially varying value (second constructor).
Several solvers will then use the permittivities as specified by the user.

.. tip::

   Here is the  `Dielectric C++ API <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classDielectric.html>`_

Retrieving parts
----------------

It is possible to retrieve the implicit functions for the electrodes and dielectrics through the following member functions:

.. literalinclude:: ../../../../Source/Geometry/CD_ComputationalGeometry.H
   :caption: Member functions for retrieving the defined electrodes and dielectrics. 
   :language: c++
   :lines: 122-134
   :dedent: 2

Obtaining the implicit functions for each part can be useful when determining which object is closest to some physical location :math:`\mathbf{x}`.
This is frequently used when, e.g., colliding particles with the embedded boundaries and we want to determine which electrode or dielectric the particle collided with.

Retrieving compound implicit functions
--------------------------------------

When generating the geometry we compute the implicit functions for each *phase*, the gas-phase, the dielectric-phase, and the electrodes.
They are built from the regions of the ``.ebg`` file, see :ref:`Chap:EBGFile`.

To retrieve the implicit function corresponding to a particular phase, use

.. code-block:: c++

   const RefCountedPtr<BaseIF>& getImplicitFunction(const phase::which_phase a_phase) const;

where ``a_phase`` will be ``phase::gas`` or ``phase::solid``.
This function will return the implicit function corresponding to all boundaries that contain the gas phase (``phase::gas``) or dielectric phase (``phase::solid``).
There is no corresponding function for the interior of the electrodes as the solutions are uninteresting in these regions.

.. _Chap:EBGFile:

Geometries from .ebg files
--------------------------

``ComputationalGeometry`` reads its electrodes and dielectrics from a file written in the EBGeometry language.
The language itself, with its shapes, operations, regions, materials and domains, is described in the `EBGeometry language guide <https://ebgeometry.github.io/EBGeometry/Language.html>`_, and its grammar and error messages in the `EBGeometry language reference <https://ebgeometry.github.io/EBGeometry/LanguageReference.html>`_.
The language gives material and surface-group properties no meaning of their own.
This section describes the ones ``chombo-discharge`` reads, and how it turns the file into electrodes and dielectrics.

Writing a geometry
__________________

The file below is the starting point for a new geometry.
The Python setup tools of every physics module copy it into a new application as :file:`template.ebg`, and it is found in :file:`$DISCHARGE_HOME/Source/Geometry/template.ebg`.
It describes a live rod above a dielectric slab on a grounded plate, and fits the domain :math:`-1 < x, y, z < 1`:

.. literalinclude:: ../../../../Source/Geometry/template.ebg
   :caption: The starting point for a new geometry.
   :language: none

Line by line:

* ``ebg 1`` is the version of the language, on the first line of every file.
* A ``param`` is a value that can be set from the input file without changing the ``.ebg`` file, e.g. ``ComputationalGeometry.param.gap = 0.5``.
  ``plate_top`` and ``slab_top`` are plain values, which can not be set from outside.
* Each ``material`` gives its ``kind`` and the keys of that kind, see `Materials and their keys`_.
  ``metal`` is a live electrode, ``ground`` a grounded electrode and ``solid`` a dielectric with relative permittivity ``eps``.
* ``box`` and ``capsule`` are built-in shapes, see the `EBGeometry shape list <https://ebgeometry.github.io/EBGeometry/LanguageShapes.html>`_.
  ``.label("rod")`` names the rod's surface so that the refinement domain can select it.
* ``object overlay`` holds the regions.
  Each region is a shape and a material, and lies on top of the ones written before it, see `Overlay order`_.
  Everything outside the regions is gas.
* ``domain refinement`` limits how far geometric tags refine near the rod and near the other surfaces, see `Refinement limits`_.

To use the file, set ``ComputationalGeometry.file = template.ebg`` in the input file.
The shapes reach beyond the domain, so that the plate and the slab fill it from side to side and the rod enters through the upper boundary.
The file is 3D; a 2D simulation slices it through :math:`z = 0`, see `Dimensions`_.

Input options
_____________

The input options of ``ComputationalGeometry`` are all required:

* ``ComputationalGeometry.file`` names the file, relative to the run directory, or is ``regular`` for a geometry without solid objects.
  Every MPI rank reads the file itself.
* ``ComputationalGeometry.verbose`` makes every member function announce itself in ``pout``.
* ``ComputationalGeometry.profile`` reports the levels and timings of the grid generation.
* ``ComputationalGeometry.refine_angles`` splits irregular boxes whose normals differ by more than this angle; a negative value uses ``Driver.refine_angles``.
* ``ComputationalGeometry.num_tag_boxes`` is the number of boxes restricting geometric tags, see :ref:`Chap:SpatialDiscretization`.

``ComputationalGeometry.param.<name> = <value>`` sets the file's ``param <name>``, written as in the file, e.g. ``ComputationalGeometry.param.r_wire = 0.12``.
A name the file does not define stops the run, and so does any ``ComputationalGeometry.param.<name>`` with ``ComputationalGeometry.file = regular``.
ParmParse reads the value first: it drops double quotes, takes an ``=`` as the start of another option, and takes a ``-`` followed by a letter as a flag.
A value with a string, a keyword argument or a leading ``-name`` therefore belongs in the file; write ``0 - name`` for the negated param.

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

The applied voltage is set by the application, which passes it to the field solver.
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
With polyhedral geometry generation the limits also stop the geometry from being resolved finer where ``Driver.refine_electrodes`` or ``Driver.refine_dielectrics`` alone would resolve it, as described for the tag boxes in :ref:`Chap:SpatialDiscretization`.

Dimensions
__________

The file is 3D.
2D simulations slice it through :math:`z = 0`, and in axisymmetric simulations the :math:`y` axis is the axis of symmetry.

The test :file:`$DISCHARGE_HOME/Exec/Tests/Geometry/EBGFile` describes two insulated wires in a file:

.. literalinclude:: ../../../../Exec/Tests/Geometry/EBGFile/wirewire.ebg
   :caption: Two insulated wires as an ``.ebg`` file.
   :language: none
