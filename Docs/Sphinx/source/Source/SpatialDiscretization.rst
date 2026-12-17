.. _Chap:SpatialDiscretization:

Spatial discretization
----------------------

Cartesian AMR
_____________

``chombo-discharge`` uses Cartesian patch-based structured adaptive mesh refinement (AMR) provided by ``Chombo`` :cite:`chombo`.
In patch-based AMR the domain is subdivided into a collection of hierarchically nested grid levels, see :numref:`Fig:PatchBasedAMR`, where each grid level consists of a set of rectangular grid blocks. 
I.e., a *grid level* is composed of a union of grid patches sharing the same grid resolution, with the additional requirement that the patches on a grid level are *non-overlapping*.
With AMR, such levels can be hierarchically nested; finer grid levels exist on top of coarser ones.
In patch-based AMR there are only a few fundamental requirements on how such grids are constructed.
For example, a refined grid level must exist completely within its parent (i.e., coarser) grid.
In other words, grid levels :math:`l-1` and :math:`l+1` are spatially separated by a non-zero number of grid cells on level :math:`l`.

.. _Fig:PatchBasedAMR:
.. figure:: /_static/figures/PatchBasedAMR.png
   :width: 60%
   :align: center

   Cartesian patch-based refinement showing two grid levels.
   The fine-grid level lives on top of the coarse level, and consists of two patches (red and blue colors) with two layers of ghost cells (dashed lines and orange shaded region). 

The resolution on level :math:`l+1` is typically finer than the resolution on level :math:`l` by an integer (usually power of two).

.. important::
   
   ``chombo-discharge`` only supports refinement factors of 2 and 4, with a few limitations for factor 4 refinement.

Embedded boundaries
___________________

``chombo-discharge`` uses an embedded boundary (EB) formulation for describing complex geometries.
With EBs, the Cartesian grid is directly intersected by the geometry.
This is fundamentally different from unstructured grids where one generates a volume mesh that conforms to the surface mesh of the input geometry.
Since EBs are directly intersected by the geometry, there is no fundamental need for a surface mesh for describing the geometry.
Moreover, Cartesian EBs have a data layout which remains (almost) fully structured.
The connectivity of neighboring grid cells is still trivially found by fundamental strides along the data rows/columns, which allows extending the efficiency of patch-based AMR to complex geometries.
:numref:`Fig:ComplexPatches` shows an example of patch-based grid refinement for a complex surface.

.. _Fig:ComplexPatches:
.. figure:: /_static/figures/ComplexPatches.png
   :width: 50%
   :align: center

   Patch-based refinement (factor 4 between levels) of a complex surface. Each color shows a patch, which is a rectangular computational unit.

Since EBs are directly intersected by the geometry, pathological cases can arise where coarsening of a grid cell leads to a coarser cell consisting of multiple volumes.
One can easily envision this case by intersecting a thin body with a Cartesian grid, as shown in :numref:`Fig:MultiCells`.
This figure shows a thin body which is intersected by a Cartesian grid, and this grid is then coarsened.
At the coarsened level, one of the grid cells has two cell fragments on opposite sides of the body.
Such multi-valued cells (a.k.a *multi-cells*) are fundamentally important for EB applications when coarsening is involved. 
Note that there is no fundamental difference between single-cut and multi-cut grid cells.
This distinction exists primarily due to the fact that if all grid cells were single-cut cells the entire EB data structure would fit in a Cartesian grid block (say, of :math:`N_x \times N_y \times N_z` grid cells).
However, because of multi-cells, EB data structures are not purely Cartesian.
Data structures need to live on more complex graphs that describe the multi-cells and, furthermore, describe the cell connectivity between cut-cell volumes. 
Without multi-cells it would be impossible to describe most complex geometries, and it is extremely difficult to obtain performant geometric multigrid methods which intrinsically rely on this type of coarsening. 

.. _Fig:MultiCells:
.. figure:: /_static/figures/MultiCells.png
   :width: 50%
   :align: center

   Example of how multi-valued cells occur during grid coarsening.
   Left: Original grid.
   Right: Coarsened grid where one grid cell is multi-valued.


.. _Chap:GeometryRepresentation:

Geometry representation
_______________________

``chombo-discharge`` uses (approximations to) signed distance functions (SDFs) for describing geometries.
Signed distance fields are functions :math:`f: \mathbb{R}^3\rightarrow \mathbb{R}` that describe the distance from the object.
These functions are also *implicit functions*, i.e., :math:`f\left(\mathbf{x}\right)=0` describes the surface of the object, :math:`f\left(\mathbf{x}\right) > 0` describes a point inside the object and :math:`f\left(\mathbf{x}\right) < 0` describes a point outside the object.

Many EB applications only use the implicit function formulation, but ``chombo-discharge`` requires (an approximation to) the signed distance field for the following reasons:

#. The SDF can be used for robustly load balancing the geometry generation with orders of magnitude speedup over naive approaches. 
#. The SDF is useful for resolving particle collisions with boundaries, and permit mesh-less ray-tracing of computational particles.

To illustrate the difference between an SDF and an implicit function, consider the implicit functions for a sphere at the origin with radius :math:`R`:

.. math::
   :nowrap:
   
   \begin{align}
   d_1\left(\mathbf{x}\right) &= R - \left|\mathbf{x}\right|, \\
   d_2\left(\mathbf{x}\right) &= R^2 - \mathbf{x}\cdot\mathbf{x}.
   \end{align}

Here, only :math:`d_1\left(\mathbf{x}\right)` is a signed distance function.    

In ``chombo-discharge``, SDFs can be generated through analytic expressions, constructive solid geometry, or by supplying polygon tessellation.
NURBS geometries are not supported.
Fundamentally, all geometric objects are described using ``BaseIF`` objects from ``Chombo``, see :ref:`Chap:BaseIF`.

Constructive solid geometry (CSG)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Constructive solid geometry can be used to generate complex shapes from geometric primitives.
For example, to describe the union between two SDFs :math:`d_1\left(\mathbf{x}\right)` and :math:`d_2\left(\mathbf{x}\right)`:

.. math::

   d\left(\mathbf{x}\right) = \textrm{min}\left(d_1\left(\mathbf{x}\right), d_2\left(\mathbf{x}\right)\right)

Note that the result is an implicit function but is *not* an SDF.
However, the union typically approximates the signed distance field quite well near the surface.
``Chombo`` natively supports many ways of performing CSG.

.. _Chap:EBGeometry:

EBGeometry
^^^^^^^^^^

While functions like :math:`R - \left|\mathbf{x}\right|` are quick to compute, a polygon surface may consist of hundreds of thousands of primitives (e.g., triangles).
Generating signed distance function from polygon tessellations is quite involved as it requires computing the signed distance to the closest feature, which can be a planar polygon (e.g., a triangle), edge, or a vertex. 
``chombo-discharge`` supports such functions through the `EBGeometry <https://github.com/rmrsk/EBGeometry>`_ package.

.. warning::

   The signed distance function for a polygon surface is only well-defined if it is manifold-2, i.e., it is watertight and does not self-intersect.

Searching through all features (faces, edge, vertices) is unacceptably slow, and ``EBGeometry`` therefore uses a bounding volume hierarchy for accelerating these searches.
The bounding volume hierarchy is top-down constructed, using a root bounding volume (typically a cube) that encloses all triangles.
Using heuristics, the root bounding volume is then subdivided into two separate bounding volumes that contain roughly half of the primitives each.
The process is then recursed downwards until specified recursion criteria are met.
Additional details are provided in the `EBGeometry documentation <https://rmrsk.github.io/EBGeometry/>`_.

.. figure:: /_static/figures/Armadillo.png
   :width: 50%
   :align: center

   Example of an SDF reconstruction and cut-cell grid from a surface tessellation in ``chombo-discharge``.

.. _Chap:GeometryGeneration:

Geometry generation
___________________

``Chombo`` approach
^^^^^^^^^^^^^^^^^^^

The default geometry generation method in ``Chombo`` is to locate cut-cells on the finest AMR level first and then generate the coarser levels cells through grid coarsening.
This will look through all cells on the finest level, so for a domain which is effectively :math:`N\times N\times N` cells there are :math:`\mathcal{O}\left(N^3\right)` implicit function queries.
In 2D, the complexity is :math:`\mathcal{O}\left(N^2\right)`.
However, as :math:`N` becomes large, say :math:`N=10^5`, geometric queries of this type quickly become a bottleneck and the algorithm becomes practically unusable. 

``chombo-discharge`` pruning
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``chombo-discharge`` has made modifications to the geometry generation routines in ``Chombo``, resolving a few bugs and, most importantly, using the signed distance function for load balancing the geometry generation step.
This modification to ``Chombo`` yields a reduction of the original :math:`\mathcal{O}\left(N^3\right)` scaling in ``Chombo`` grid generation to an :math:`\mathcal{O}\left(N^2\right)` scaling in ``chombo-discharge``.
Typically, we find that this makes geometry generation computationally trivial for geometries consisting of relatively small object surface areas.

To understand this process, note that the SDF satisfies the Eikonal equation

.. math::
   :nowrap:
      
   \begin{equation}
   \left|\nabla f\right| = 1, 
   \end{equation}
   
and so it is well-behaved for all :math:`\mathbf{x}`.
The SDF can thus be used to prune large regions in space where cut-cells don't exist. 
For example, consider a Cartesian grid patch with cell size :math:`\Delta x` and cell-centered grid points :math:`\mathbf{x}_{\mathbf{i}} = \left(\mathbf{i} + \mathbf{\frac{1}{2}}\right)\Delta x` where :math:`\mathbf{i} \in \mathbb{Z}^3` are grid cells in the patch, as shown in :numref:`Fig:Pruning`.
We know that cut cells do not exist in the grid patch if :math:`\left|f\left(\mathbf{x}_{\mathbf{i}}\right)\right| > \frac{\sqrt{3}\Delta x}{2}` for all :math:`\mathbf{i}` in the patch.
One can use this to perform a quick scan of the SDF on a *coarse* grid level first, for example on :math:`l=0`, and recurse deeper into the grid hierarchy to locate cut-cells on the other levels. 
Typically, a level is decomposed into Cartesian subregions, and each subregion can be scanned independently of the other subregions, so the problem lends itself naturally to parallelization.
By default, partitioning of subregions is done using a Morton curve. 
Subregions that can't contain cut-cells are designated as *inside* or *outside*, depending on the sign of the SDF.
There is no point in recursively refining these to look for cut-cells at finer grid levels, owing to the nature of the SDF they can be safely pruned from subsequent scans at finer levels. 
The subregions that did contain cut-cells are refined and decomposed into sub-subregions. 
This procedure recurses until :math:`l=l_{\text{max}}`, at which point we have determined all sub-regions in space where cut-cells can exist (on each AMR level), and pruned the ones that don't.
This process is shown in :numref:`Fig:Pruning`. 
Once all the grid patches that contain cut-cells have been found, these patches are distributed (i.e., load balanced) to the various MPI ranks for computing the discrete grid information.

.. _Fig:Pruning:
.. figure:: /_static/figures/Pruning.png
   :width: 75%
   :align: center

   Pruning cut-cells with the signed distance field.
   Red-colored grid patches are grid patches entirely contained inside the EB.
   Green-colored grid patches are entirely outside the EB, while blue-colored grid patches contain cut-cells.

The above load balancing strategy is very simple, and it reduces the original :math:`O(N^3)` complexity in 3D to :math:`O(N^2)` complexity, while in 2D the complexity is reduced from :math:`O(N^2)` to :math:`O(N)`.
The strategy works for all SDFs although, strictly speaking, an SDF is not fundamentally needed.
If a well-behaved Taylor series can be found for an implicit function, the bounds on the series can also be used to infer the location of the cut-cells, and the same algorithm can be used.
For example, generating compound objects with CSG are typically sufficiently well behaved (provided that the components are SDFs). 
However, implicit functions like :math:`d\left(\mathbf{x}\right) = R^2 - \mathbf{x}\cdot\mathbf{x}` must be used with caution.

..
   When polygonal surfaces are involved the above process might lead to load imbalance if the input grids to :ref:`Chap:EBGeometry` do not produce well-balanced bounding volume hierarchies (which is often the case).
   In this case it might be beneficial to shuffle the cut-cell boxes among the ranks by specifying ``ScanShop.box_sorting = shuffle``, which will normally lead to well-balanced cut-cell grid generation.
   Other options are ``ScanShop.box_sorting = morton`` and ``ScanShop.box_sorting = std``.
   The default behavior is to use a Morton space-filling curve for organizing the cut-cell patches among the ranks. 

Polyhedral moments
^^^^^^^^^^^^^^^^^^

The two approaches above concern *where* cut-cells are located.
A separate question is what the discrete moments of a cut-cell actually are, and ``chombo-discharge`` offers a second answer to it, selected by

.. code-block:: text

   Driver.geometry_generation = polyhedral

``Chombo`` computes the moments of a cut-cell by integrating the implicit function over the cell, which makes the face apertures third-order accurate.
It never forms a surface: the moments are the primary object, and there is no geometry behind them from which they could be recomputed.
The polyhedral method instead reconstructs a surface explicitly and *defines* the moments to be its integrals.

The surface is built from two sets of values that no cell owns alone.
The implicit function is evaluated at the cell corners, which the :math:`2^D` cells meeting at a node share, and the parameter at which it changes sign is found on each cell edge, which the four cells meeting along it share.
Two neighbouring cells therefore reconstruct the same surface bit for bit rather than to within a tolerance, which is what makes a face aperture agree when it is computed from either side.
From these, each cell face contributes the fluid part of that face, closed off by a straight chord between its crossings, and the interface contributes triangles spanning the loop those crossings form.
Together they bound a closed polyhedron, and the volume fraction, the centroids, the apertures and the boundary area are exact integrals of it.

The price is the chord.
Where ``Chombo`` integrates the arc the interface really follows, this integrates the straight line between its endpoints, so the apertures drop from third order to second on curved geometry.
Two cases are unaffected: a planar interface, where the chord *is* the interface, and two dimensions, where the interface inside a cut-cell genuinely is the straight line between its two crossings and nothing is being approximated at all.

What is gained is that the moments are the moments of a body, and so they satisfy the relations that are applied to them.
The divergence theorem on a constant field,

.. math::
   :nowrap:

   \begin{equation}
   \sum_{d}\left(\alpha_{d,\text{hi}} - \alpha_{d,\text{lo}}\right)\mathbf{e}_d = a_B\mathbf{n},
   \end{equation}

holds to rounding for every cut-cell rather than approximately, which matters because it is the relation ``PolyGeom`` uses to derive the boundary area and normal from the apertures.
More importantly for what this is intended to support, the eight cells of a subdivided body sum back to the body they came from exactly, so refinement of a single cut-cell becomes a partition rather than a reconstruction.

Almost everything else is left as ``Chombo`` has it: the graph, and the classification of every cell the surface enters as a single sheet.
The exception is a cell the surface enters as more than one sheet, described below, so a run with ``polyhedral`` has the same cut-cell topology as one without it except in those cells.
A cell whose reconstructed polyhedron fails to close aborts the run rather than being silently approximated.
No geometry tested so far has produced one, and while the generator is being developed a cell it cannot close is an edge case worth seeing rather than one worth approximating around.
There is deliberately no input-file option for this, so that relaxing it is an edit to ``ComputationalGeometry`` rather than something a run can do by accident.

.. note::

   Output from ``polyhedral`` is not comparable with output from the other methods on curved geometry, by design.
   Benchmark files must be regenerated rather than compared across the switch.

Grid spacing per direction
~~~~~~~~~~~~~~~~~~~~~~~~~~

The polyhedral method also generates the geometry on grids whose spacing differs between directions, and it is the only method that does: with the others the run stops if the spacing is not the same in every direction.
The surface is reconstructed in the unit cell as before, from the implicit function evaluated at the physical positions of the corners and along the physical edges.
Volume fractions, apertures and their centroids are unchanged by a stretch of the cell along the axes, so they keep their meaning.
The boundary area and normal are not, and are computed from the physical face areas instead.
By the divergence theorem, a constant field has zero divergence over the cell only if

.. math::
   :nowrap:

   \begin{equation}
   \frac{a_B\mathbf{n}}{V} = -\sum_{d}\frac{\alpha_{d,\text{hi}} - \alpha_{d,\text{lo}}}{\Delta x_d}\mathbf{e}_d,
   \end{equation}

where :math:`V` is the volume of the cell and :math:`a_B` the physical boundary area.
The normal :math:`\mathbf{n}` is the physical unit normal.
The boundary area is stored in units of the area of a face normal to :math:`x`, :math:`\Delta y\Delta z` in 3D and :math:`\Delta y` in 2D, so that the stored area divided by :math:`\Delta x` is the boundary area per unit volume.
With the same spacing in every direction this is the boundary area ``Chombo`` stores.
The boundary centroid weights the pieces of the interface in a cell by their physical areas.

Positions relative to a cell, such as the boundary centroid, stay in the unit cell.
A test of which side of the EB such a position lies on uses the normal of the same plane in the unit cell, with components :math:`n_d\Delta x_d`, normalized (``Location::unitCellNormal``).
This includes the selection of neighbours for least squares stencils, the merging of small cells in state redistribution, and the drawing of random positions in cut-cells.

The elliptic operators use the spacing of each direction in the regular stencils and on the domain faces, and the boundary area divided by :math:`\Delta x` on the EB.
Physical areas of the EB, for example for surface charge and currents, are the stored boundary area times :math:`\Delta y\Delta z` in 3D and :math:`\Delta y` in 2D.
The test ``Exec/Tests/Electrostatics/Anisotropic`` solves for the potential in a coaxial cable with a dielectric on a grid whose spacing differs between directions, and requires the error against the exact solution to converge at an order of at least 1.8.
The suites also run a number of tests on a grid with twice the spacing in :math:`y` (the tests named ``*Stretched2d``), covering advection and diffusion, radiative transfer, particles, and the CdrPlasma, ItoKMC and DischargeInception modules.

One sheet to a cell
~~~~~~~~~~~~~~~~~~~

A cut-cell is meant to hold one sheet of interface, and the fluid on one side of it.
A feature thinner than a cell breaks that: a plate through the middle of a cell, or two wires passing through it, puts two sheets into one cell, and the corner values and edge crossings carry too little to say what the feature is.
``Chombo`` makes such a cell a single volume covering two disconnected pieces of fluid, which lets fluid pass straight through a barrier that should stop it.
The polyhedral method fills the cell instead, on any level where no finer level describes it, which keeps the cell single-valued and keeps the barrier a barrier.
A regular neighbour of a filled cell is kept as a cut-cell holding the whole of itself, as ``Chombo`` does next to a covered cell.
Such features resolve themselves once the mesh is fine enough to see them, so refinement is the remedy and filling is what happens where there is none left.

A second case needs no filling.
A cell holding a single sheet can still lose it when it is cut into finer cells.
Where the fan of triangles that makes up its interface folds sharply, a child cell can hold its fluid in two pieces, and that child's own children are then not joined through their faces.
The mesh generator finds such cells as it builds the geometry: every cut-cell of a box that no other rule refines is cut, phase by phase, down to ``AmrMesh.max_eb_depth``, and a box holding a cell that falls apart on the way is refined.
The finer cells are then rebuilt from the implicit function, where the fold is no longer there.
This is always on.

Refinement cannot remove such a cell on ``AmrMesh.max_eb_depth`` itself, since nothing finer is built from the implicit function.
A simulation whose ``AmrMesh.max_sim_depth`` is finer than ``AmrMesh.max_eb_depth`` cuts its finest cut-cells from those of ``AmrMesh.max_eb_depth``, and is warned about this once when it starts.
Whether any cell would still lose its single-valuedness when cut to a given ratio finer than ``AmrMesh.max_eb_depth`` can be checked with

.. code-block:: text

   PolyhedralGeometryShop.max_refinement   = 2      # Ratio to check (2, 4 or 8). 1, the default, skips the check.
   PolyhedralGeometryShop.unresolved_cells = warn   # What to do with a failing cell. Only 'warn' is implemented.

which names the failing cells and asks for a higher geometric resolution.
The check costs a subdivision of every cut-cell whose interface is not planar, typically two to three times the cost of building the geometry, which is why it is off by default.

.. _Chap:MeshGeneration:

Mesh generation
_______________

``chombo-discharge`` supports two grid generation algorithms:

#. The classical Berger-Rigoutsos algorithm :cite:`Berger1991`.
#. A *tiled* algorithm :cite:`Gunney2016`.
   
Both algorithms work by taking a set of flagged cells on each grid level and generating new boxes that cover the flags.
Only *properly nested* grids are generated, in which case two grid levels :math:`l-1` and :math:`l+1` are separated by a non-zero number of grid cells on level :math:`l`.
This requirement is not fundamentally required for quadtree and octree grids, but is nevertheless usually imposed. 
For patch based AMR, the rationale for this requirement is that stencils on level :math:`l+1` should only reach into grid cells on levels :math:`l` and :math:`l+1`, which greatly simplifies the definition of numerical stencils on each level.
For example, ghost cells on level :math:`l+1` can then be interpolated from data only on levels :math:`l` and :math:`l+1`.

Berger-Rigoutsos algorithm
^^^^^^^^^^^^^^^^^^^^^^^^^^

The Berger-Rigoutsos grid algorithm is implemented in ``Chombo`` and can be called by ``chombo-discharge``.
The classical Berger-Rigoutsos algorithm is inherently serial in the sense that it collects the flagged cells onto each MPI rank and then generates the boxes, see :cite:`Berger1991` for implementation details. 
Typically, it is not used at large scale in 3D due to its memory consumption. 

.. _BRMeshRefine:
.. figure:: /_static/figures/BRMeshRefine.png
   :width: 25%
   :align: center

   Classical cartoon of patch-based refinement. Bold lines indicate entire grid blocks.

Tiled mesh refinement
^^^^^^^^^^^^^^^^^^^^^
``chombo-discharge`` also supports a tiled algorithm where the grid boxes on each block are generated according to a predefined tiled pattern.
If a tile contains a single tag, the entire tile is flagged for refinement.
The tile size is set by ``AmrMesh.min_block_size``.
The tiled algorithm produces grids that are visually similar to octrees, but is slightly more general since it also supports refinement factors other than 2 and is not restricted to domain extensions that are an integer factor of 2 (e.g. :math:`2^{10}` cells in each direction).
Moreover, the algorithm is extremely fast and has low memory consumption even at large scales.

When ``AmrMesh.max_block_size`` is larger than ``AmrMesh.min_block_size`` the flagged tiles are subsequently *merged* into fewer, larger, possibly anisotropic boxes, where no box exceeds ``AmrMesh.max_block_size`` in any direction.
The merging is a recursive longest-axis bisection (a KD-tree, i.e. Berger-Rigoutsos applied to the tile grid), splitting at empty gaps in the tag pattern: it is a deterministic function of the (globally consistent) tiles and a fixed splitting rule, so every MPI rank produces the same boxes.
Because every box remains a union of aligned ``min_block_size`` tiles, the point-to-box lookup used by the particle infrastructure stays :math:`\mathcal{O}(1)`.
When ``AmrMesh.min_block_size`` equals ``AmrMesh.max_block_size`` no merging is performed and the result is one box per tile, which is the most common configuration.

Grid generation is *top-down* over a grid of super-tiles (a super-tile being one ``AmrMesh.max_block_size`` block of tiles): a fully-tagged super-tile becomes a single box directly, and individual ``AmrMesh.min_block_size`` tiles are materialized only inside partially-tagged super-tiles, i.e. at the boundary of the refined region.
The intermediate data that is gathered across MPI ranks therefore scales with the refined *surface* (plus the number of boxes), not the refined *volume*, which keeps the memory footprint low even when refining very large regions.

.. _TiledMeshRefine:
.. figure:: /_static/figures/TiledMeshRefine.png
   :width: 25%
   :align: center

   Classical cartoon of tiled patch-based refinement. Bold lines indicate entire grid blocks. 

.. _Chap:RefinementPhilosophy:

Cell refinement philosophy
__________________________

``chombo-discharge`` can flag cells for refinement using various methods:

#. Refine all embedded boundaries down to a specified refinement level. See :ref:`Chap:Driver`.
#. Refine embedded boundaries based on estimations of the surface curvature in the cut-cells. See :ref:`Chap:Driver`.
#. Manually add refinement flags (by specifying boxes where cells will be refined). See :ref:`Chap:CellTagger`. 
#. Physics-based or data-based refinement where the user fetches data from solver classes (e.g., discretization errors, the electric field) and uses that for refinement. See :ref:`Chap:CellTagger`. 

The first two cases are covered by the :ref:`Chap:Driver` class in ``chombo-discharge``.
In the first case :ref:`Chap:Driver` will simply fetch arguments from an input script which specifies the refinement depth for the embedded boundaries. 
In the second case, the :ref:`Chap:Driver` class will visit every cut-cell and check if the normal vectors in neighboring cut-cell deviate by more than a specified threshold angle. 
Given two normal vectors :math:`\mathbf{n}` and :math:`\mathbf{n}^\prime`, the cell is refined if

.. math::

   \mathbf{n}\cdot\mathbf{n}^\prime \geq \cos\theta_c,

where :math:`\theta_c` is a threshold angle for grid refinement, ``Driver.refine_angles``.

The geometry itself is resolved by the same test: when it is generated, a box holding the surface is split into finer boxes where neighbouring normals turn by more than the angle.
By default it uses ``Driver.refine_angles``, so the geometry is resolved where the Driver refines.
It can be given its own angle with

.. code-block:: text

   ComputationalGeometry.refine_angles = 45  # Angle (degrees) the geometry splits boxes at. Negative, the default, uses Driver.refine_angles.

A larger angle than the Driver's makes the geometry cheaper to generate.
Where the Driver then refines further than the geometry was resolved, the finer cells are cut from the coarser cells' polyhedra rather than from the implicit function.
The surface there is therefore no more accurate than on the level where the geometry stopped, and cutting the cells costs time when the grids are made.
A smaller angle resolves the geometry where the Driver does not refine, which costs time and memory and gains nothing.

Multi-valued cells are refined as well.
Where, and how far, these geometric tags refine can be restricted with boxes in physical space, each with a depth:

.. code-block:: text

   ComputationalGeometry.num_tag_boxes = 2               # Number of boxes. 0, the default, restricts nothing.
   ComputationalGeometry.tag_box1_lo    = -1.0 -1.0 -1.0  # Low corner of the first box
   ComputationalGeometry.tag_box1_hi    =  1.0  1.0  1.0  # High corner of the first box
   ComputationalGeometry.tag_box1_depth = 2               # Geometric tags refine at most 2 levels inside it
   ComputationalGeometry.tag_box2_lo    = -0.1 -0.1 -0.1
   ComputationalGeometry.tag_box2_hi    =  0.1  0.1  0.1
   ComputationalGeometry.tag_box2_depth = 5

The corners take two components in 2D and three in 3D, and every high corner must lie above its low corner in each direction.
A geometric tag on level :math:`l` is kept only if :math:`l` is less than the depth at the tag's cell center.
Where boxes overlap, the largest depth among them applies.
Outside every box the depth is zero, so geometric tags do not refine there at all; without any boxes they are not restricted.
The tags are restricted before they are grown by ``Driver.grow_geo_tags``.
A geometry can change the rule by overriding ``ComputationalGeometry::getMaxGeometricTagDepth``; ``EBGFile`` takes the smaller of the boxes' depth and its own limits, see :ref:`Chap:EBGFile`.
With polyhedral geometry generation the geometry is restricted too: a box that holds a surface only because ``Driver.refine_electrodes`` or ``Driver.refine_dielectrics`` reaches it is split only where the depth lets the tags refine one of its cut cells.
Every cut cell of the box counts, so a surface that shares a box with one the tags refine further can be resolved finer than its own depth, never coarser.
Boxes split for the angle, for a cell edge the surface crosses twice, or for a cell that falls into more than one piece are still split to ``AmrMesh.max_eb_depth``.
The other generators resolve the geometry to ``AmrMesh.max_eb_depth`` along every surface whatever the depth.

The other two cases are more complicated, and are covered by the :ref:`Chap:CellTagger` classes.
