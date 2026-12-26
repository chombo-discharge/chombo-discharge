.. _Chap:SurfaceODESolver:

Surface ODE solver
==================

:doxy:`SurfaceODESolver\<N\> <classSurfaceODESolver>` holds :math:`N \geq 1` variables :math:`\vec{\phi}` (default :math:`N=1`) in every cut cell, i.e. on the embedded boundary, and their right-hand side :math:`\vec{F}`, for equations

.. math::

   \frac{\partial \vec{\phi}}{\partial t} = \vec{F}

without coupling between cells.
The time steppers use it for the surface charge density on dielectrics, with :math:`\vec{F}` the charge flux onto the surface, and for surface species populations.
As with :ref:`Chap:MeshODESolver`, the solver stores, regrids and writes the data; the time stepper integrates.

:math:`\vec{\phi}` and :math:`\vec{F}` are ``EBAMRIVData`` with :math:`N` components (see :ref:`Chap:MeshData`), returned by ``getPhi()`` and ``getRHS()``.
``setPhi`` and ``setRHS`` set them from one value for all components, a ``std::array<Real, N>``, or mesh data.
``resetElectrodes(value)`` and ``resetDielectrics(value)`` set :math:`\vec{\phi}` in the cut cells on electrodes or on dielectrics only (which cells are which follows from :ref:`Chap:ComputationalGeometry`), e.g. to keep the surface charge on electrodes at zero; the overloads that take mesh data do the same to that data.
``computeMass`` gives the surface integral of a component.

On a regrid, ``preRegrid`` stores :math:`\vec{\phi}` before the new grids are made, and ``regrid`` puts it on the new grids.
The option ``regrid`` selects how the cut cells :math:`\mathbf{i}_{\textrm{fine}}` that refine a coarse cut cell :math:`\mathbf{i}_{\textrm{coar}}` are filled:

* ``conservative`` (default) conserves the surface integral,

  .. math::

     \vec{\phi}_{\mathbf{i}_{\textrm{fine}}} = r^{D-1}\frac{\alpha_{\mathbf{i}_{\textrm{coar}}}}{\sum_{\mathbf{i}_{\textrm{fine}}}\alpha_{\mathbf{i}_{\textrm{fine}}}}\vec{\phi}_{\mathbf{i}_{\textrm{coar}}},

  where :math:`\alpha` are the boundary area fractions and :math:`r` the refinement ratio.
* ``arithmetic`` copies the coarse value, :math:`\vec{\phi}_{\mathbf{i}_{\textrm{fine}}} = \vec{\phi}_{\mathbf{i}_{\textrm{coar}}}`.

Checkpoints contain :math:`\vec{\phi}` only.
The options go in the solver block, ``stepper.surface`` in the time steppers that have one (e.g. ``Field``, ``CdrPlasma`` and ``ItoKMC``), and can all be changed while running:

.. code-block:: json

   "surface": { "regrid": "conservative", "plot_vars": ["phi"] }

``plot_vars`` takes ``phi`` and ``rhs``.
See :ref:`Chap:ReferenceSurfaceODESolver` for all options.
