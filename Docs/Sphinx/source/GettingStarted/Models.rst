.. _Chap:Models:

The models
==========

A case chooses its model with ``stepper.type``, the time stepper.
Each time stepper belongs to a physics module, whose template ``discharge new <module> <dir>`` copies.
Every option of each time stepper is listed in :ref:`Chap:ReferenceTimeSteppers`.

.. list-table:: Time steppers.
   :widths: 24 16 60
   :header-rows: 1

   * - ``stepper.type``
     - Module
     - What it simulates
   * - ``CdrPlasmaGodunovStepper``, ``CdrPlasmaImExSdcStepper``
     - ``CdrPlasma``
     - Streamer and glow discharges as drift-diffusion-reaction equations for the species densities, coupled to the electric field and radiative transfer, with the chemistry given in the case.
       See :ref:`Chap:CdrPlasmaModel`.
   * - ``ItoKMCGodunovStepper``, ``ItoKMCBackgroundEvaluator``
     - ``ItoKMC``
     - Discharges with electrons as computational particles that drift and diffuse (Îto diffusion), reactions by kinetic Monte Carlo, and photons as particles.
       See :ref:`Chap:ItoKMC`.
   * - ``DischargeInceptionStepper``
     - ``DischargeInception``
     - Inception voltages and the probability of discharge inception, from the ionization integral along electron avalanches and the availability of seed electrons.
       See :ref:`Chap:DischargeInceptionModel`.
   * - ``FieldStepper``
     - ``Electrostatics``
     - The electric field around electrodes and dielectrics, with space and surface charge.
       See :ref:`Chap:ElectrostaticsModel`.
   * - ``AdvectionDiffusion``
     - ``AdvectionDiffusion``
     - One scalar density advected and diffused in a given flow.
       See :ref:`Chap:AdvectionDiffusionModel`.
   * - ``BrownianWalker``
     - ``BrownianWalker``
     - Particles that drift and diffuse, as Brownian walkers.
       See :ref:`Chap:BrownianWalkerModel`.
   * - ``RadiativeTransferStepper``
     - ``RadiativeTransfer``
     - Radiative transfer, as a diffusion approximation or by Monte Carlo photons.
       See :ref:`Chap:RadiativeTransferModel`.
   * - ``TracerParticleStepper``
     - ``TracerParticle``
     - Tracer particles that follow a velocity field.
       See :ref:`Chap:TracerParticleModel`.
   * - ``MeshODEStepper``
     - ``MeshODE``
     - An ordinary differential equation in every cell, with the right-hand side given in the case.
       See :ref:`Chap:MeshODEModel`.
   * - ``GeometryStepper``
     - ``Geometry``
     - Nothing: it generates the geometry and the grids, for checking a geometry.
       See :ref:`Chap:GeometryModel`.

The time stepper owns its solvers, whose classes the case chooses in the solver blocks of the stepper, such as ``stepper.field.type`` (:ref:`Chap:ReferenceSolvers`), and its cell tagger, ``stepper.tagger.type`` (:ref:`Chap:ReferenceCellTaggers`).
New models are written in C++ and registered with a short :file:`main.cpp` built against the installed library (see :ref:`Chap:CustomBinary`); :ref:`Chap:DesignOverview` shows where a module plugs into the library.
