.. _Chap:Basics:

``Chombo-3`` basics
===================

The C++ parts of this documentation use class names from ``Chombo``.
This page is a brief introduction to the most relevant ``Chombo`` data structures; for in-depth explanations see the `Chombo manual <https://github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2/tree/master/doc>`_.

Real
----

``Real`` is a typedef'ed structure for holding a single floating point number.
Compiling with double precision will typedef ``Real`` as ``double``, otherwise it is typedef'ed as ``float``.

RealVect
--------

``RealVect`` is a spatial vector.
It holds two ``Real`` components in 2D and three ``Real`` components in 3D.
The ``RealVect`` class has floating point arithmetic, e.g., addition, subtraction, multiplication etc.

Most of ``chombo-discharge`` is written in dimension-independent code, and for cases where ``RealVect`` is initialized with components the constructor uses ``Chombo`` macros for expanding the correct number of arguments.
For example

.. code-block:: c++

   RealVect v(D_DECL(vx, vy, vz));

will expand to ``RealVect v(vx,vy)`` in 2D and ``RealVect v(vx, vy, vz)`` in 3D.

IntVect
-------

``IntVect`` is an integer spatial vector, and is used for indexing data structures. 
It works in much the same way as ``RealVect``, except that the components are integers.

Box
---

The ``Box`` object describes a box in Cartesian space.
The boxes are indexed by the low and high corners, both of which are an ``IntVect``.
A ``Box`` may be cell-centered, face-centered in one direction, or node-centered.
For example

.. code-block:: c++

   Box bx(IntVect::Zero, IntVect::Unit); // A cell-centered box
   bx.surroundingNodes();                // Now the node-centered box around those cells
   bx.enclosedCells();                   // Cell-centered again

``surroundingNodes`` grows the box by one in every direction and makes it node-centered; ``surroundingNodes(dir)`` does the same in one direction, which gives the faces normal to ``dir``.

``Box`` is frequently used throughout ``chombo-discharge`` when iterating over grid cells.

EBCellFAB and FArrayBox
-----------------------

The ``EBCellFAB`` object is an array for holding cell-centered data in an embedded boundary context.
The ``EBCellFAB`` has two data structures: An ``FArrayBox`` which is a Cartesian array, and an additional data structure that holds data in multi-valued grid cells.
Doing arithmetic with ``EBCellFAB`` usually requires one to iterate over all the cell in the ``FArrayBox``, and then also to iterate over the *irregular cells* (i.e., cut-cells) later.
A ``VoFIterator`` is an object designed to iterate over the irregular cells, and must be defined by the set of cells that it will iterate over and the graph that describes the cell connectivity.

.. important::

   The ``FArrayBox`` stores the data in column major order.

Vector
------

``Vector<T>`` is a one-dimensional array with constant-time random access, range checked in debug builds.
It uses ``std::vector`` under the hood and can access the most commonly used ``std::vector`` functionality through the public member functions.
E.g. to obtain an element in the vector

.. code-block:: c++

   Vector<T> my_vector(10, T());

   T& element = my_vector[5];

Likewise, ``push_back``, ``resize`` etc works in much the same way as for ``std::vector``.

RefCountedPtr
-------------

``RefCountedPtr<T>`` is a pointer class in ``Chombo`` with reference counting. 
That is, when objects that hold a reference to some ``RefCountedPtr<T>`` object go out of scope the reference counter is decremented.
If the reference counter reaches zero, the object that ``RefCountedPtr<T>`` points to is deallocated.
Using ``RefCountedPtr<T>`` is much preferred over using a raw pointer ``T*`` to 1) avoid memory leaks and 2) compress code since no explicit deallocations need to be called. 

.. tip::
   
   In modern C++-speak, ``RefCountedPtr<T>`` can be thought of as a *very* simple version of ``std::shared_ptr<T>``. 

DisjointBoxLayout
-----------------

The ``DisjointBoxLayout`` class describes a grid on an AMR level where all the boxes are *disjoint*, i.e., boxes which do not overlap.
``DisjointBoxLayout`` is built upon a union of non-overlapping boxes having the same grid resolution and with unique rank-to-box ownership.
The constructor is

.. code-block:: c++

   Vector<Box> boxes(...);  // Vector of disjoint boxes
   Vector<int> ranks(...);  // Ownership of each box
   
   DisjointBoxLayout dbl(boxes, ranks);

In simple terms,  ``DisjointBoxLayout`` is the decomposed grid on each level in which MPI ranks have unique ownership of specific parts of the grid.

The ``DisjointBoxLayout`` is not distributed: every MPI rank knows all the boxes of the level and who owns them, but allocates data only on the boxes it owns.
A ``DataIterator`` visits the boxes the rank owns, and a ``LayoutIterator`` visits all the boxes of the level:

.. code-block:: c++

   for (DataIterator dit = dbl.dataIterator(); dit.ok(); ++dit) {
     // A box that this rank owns, dbl[dit()]
   }

   for (LayoutIterator lit = dbl.layoutIterator(); lit.ok(); ++lit) {
     // Any box of the level, dbl[lit()]; its data may live on another rank
   }

A ``LayoutIterator`` is used for global operations such as counting the cells of a level; reading data through it that another rank owns is an error.
In ``chombo-discharge``, loops over the owned boxes are written as OpenMP loops over the indices of the ``DataIterator``, see :ref:`Chap:MeshIteration`.
   

LevelData
---------

The ``LevelData<T>`` template structure holds data on all the grid patches of one AMR level.
The data is distributed with the domain decomposition specified by ``DisjointBoxLayout``, and each patch contains exactly one instance of ``T``.
``LevelData<T>`` uses a factory pattern for creating the ``T`` objects, so if you have new data structures that should fit within ``LevelData<T>`` structure you must also implement a factory method for ``T``, as well as an appropriate linearization function for ``T``.

The ``LevelData<T>`` object provides the domain decomposition method in ``Chombo`` and ``chombo-discharge``.
Often, ``T`` is an ``EBCellFAB``.

The data of a box is reached by indexing with the iterator:

.. code-block:: c++

   for (DataIterator dit = dbl.dataIterator(); dit.ok(); ++dit) {
     T& boxData = myData[dit()];
   }

``LevelData<T>`` also includes the concept of ghost cells and exchange operations.


EBISLayout and EBISBox
----------------------

The ``EBISLayout`` holds the geometric information over one ``DisjointBoxLayout`` level.
Typically, the ``EBISLayout`` is used for fetching the geometric moments that are required for performing computations near cut-cells. 
``EBISLayout`` can be thought of as an object which provides all EB-related information on a specific grid level.
The EB information consists of, e.g., cell flags (i.e., is the cell a cut-cell?), volume fractions, normal vectors, etc. 
This information is stored in a class ``EBISBox``, which holds all the EB information for one specific grid patch.
To obtain the EB-information for a specific grid patch, one will call:

.. code-block:: c++

   EBISLayout ebisl;
   for (DataIterator dit = dbl.dataIterator(); dit.ok(); ++dit) {
     const EBISBox& ebisbox = ebisl[dit()];
   }

where ``EBISBox`` contains the geometric information over only one grid patch.
One can thus think of the ``EBISLayout`` as a ``LayoutData<EBISBox>`` structure. 

As an example, to iterate over all the cut-cells defined for a cell-centered data holder on an AMR-level one would do:

.. code-block:: c++

   constexpr int comp = 0;

   // Assume that these exist. 
   LevelData<EBCellFAB> myData;
   EBISLayout ebisl;

   // Iterate over all the patches on a grid level.
   for (DataIterator dit = dbl.dataIterator(); dit.ok(); ++dit){
      const Box      cellBox = dbl[dit()];
      const EBISBox& ebisbox = ebisl[dit()];

      EBCellFAB& patchData = myData[dit()];      

      // Get all the cut-cells in the grid patch
      const IntVectSet ivs     = ebisbox.getIrregIVS(cellBox);
      const EBGraph&   ebgraph = ebisbox.getEBGraph();

      // Define a VoFIterator for the cut-cells and iterate over all the cut-cells.
      for (VoFIterator vofit(ivs, ebgraph); vofit.ok(); ++vofit){
         const VolIndex& vof = vofit();

	 patchData(vof, comp) = ...
      }
   }

Here, ``EBGraph`` is the graph that describes the connectivity of the cut cells.

.. _Chap:BaseIF:

BaseIF
------

The ``BaseIF`` is a ``Chombo`` class which encapsulates an implicit function (recall that all SDFs are also implicit functions, see :ref:`Chap:GeometryRepresentation`).
``BaseIF`` is therefore used for fundamentally constructing a geometric object.
Many examples of ``BaseIF`` are found in ``Chombo`` itself, and ``chombo-discharge`` includes additional ones.

To implement a new implicit function, the user must inherit from ``BaseIF`` and implement the pure function

.. code-block:: c++

   virtual Real BaseIF::value(const RealVect& a_point) const = 0;

In ``chombo-discharge`` the function of an object is positive inside the object and negative outside it.
``Chombo`` generates the cut cells of the region where the function is negative, so the gas phase is described by a function that is negative outside every electrode and dielectric (see :ref:`Chap:ComputationalGeometry`).
