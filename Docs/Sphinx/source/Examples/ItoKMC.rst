.. _Chap:ExamplesItoKMC:

ItoKMC
======

The examples in :file:`Exec/Examples/ItoKMC` are particle models of discharges, using the ``ItoKMC`` module described
in :ref:`Chap:ItoKMC`.
They use ``ItoKMCGodunovStepper`` with ``FieldSolverGMG`` for the field, ``ItoSolver`` for the particle species,
``McPhoto`` for the ionizing photons, ``ItoKMCJSON`` for the plasma chemistry (see :ref:`Chap:ItoKMCJSON`), and
an ``ExpressionTagger`` on the Townsend coefficients for refinement (see :ref:`Chap:CaseTaggers`).
The reactions are advanced with kinetic Monte Carlo, with the algorithm set by ``stepper.physics.algorithm``.
Species can be Ito particles or CDR densities, chosen per species by its ``solver`` in the chemistry; cases with CDR
species also have a ``CdrCTU`` block in ``stepper.cdr``.

.. code-block:: json

   {
     "stepper": {
       "type": "ItoKMCGodunovStepper",
       "field": { "type": "FieldSolverGMG" },
       "ito": { "type": "ItoSolver" },
       "cdr": { "type": "CdrCTU" },
       "rte": { "type": "McPhoto" },
       "physics": { "type": "ItoKMCJSON", "algorithm": "hybrid_midpoint", "chemistry": {} },
      "tagger": {
         "type": "ExpressionTagger",
         "refine": [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "above": 0.8 }],
         "coarsen": [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "below": 0.1 }]
       }
     }
   }

Most cases write the chemistry out in ``stepper.physics.chemistry``.
The :file:`chemistry.json` files beside them are the same chemistry with comments, and are not read by the cases.

AirBasic
--------

:file:`Exec/Examples/ItoKMC/AirBasic` runs a model of a streamer discharge in air from a needle and a stepped rod
electrode pointing down the y axis (:file:`rodneedledisk.ebg`), at 35 kV.
The electrons are Ito particles, and the ions :math:`\mathrm{O_2^+}`, :math:`\mathrm{O_2^-}` and
:math:`\mathrm{N_2^+}` are immobile CDR species.
The reactions are ionization of :math:`\mathrm{N_2}` and :math:`\mathrm{O_2}`, two- and three-body attachment to
:math:`\mathrm{O_2}`, and photon emission and photoionization.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Data files: :file:`bolsig_air.dat` (transport data and rates), :file:`N2_molar_fraction.dat` (the molar fraction of
  :math:`\mathrm{N_2}` against height), :file:`initial_particles.dat` (the initial particles).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

AirDBD
------

:file:`Exec/Examples/ItoKMC/AirDBD` runs a model of a streamer discharge over a dielectric surface: a live wheel
electrode at 20 kV standing on its rim above a dielectric box of permittivity 4 (:file:`profile.ebg`).
All species are Ito particles.
In addition to the gas-phase chemistry, the case defines surface and solid species on the dielectric and reactions
between them:

.. code-block:: json

   {
     "surface species": [{ "id": "e_s", "Z": -1, "initial density": 0.0 }],
     "surface reactions": [
       { "reaction": "e_s -> e", "rate": 1000.0 },
       { "reaction": "e_s -> e_d", "rate": 1000.0 },
       { "reaction": "e_d -> e_s" }
     ]
   }

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Data files: :file:`bolsig_air.dat`, :file:`N2_molar_fraction.dat`, :file:`initial_particles.dat`.
  :file:`energy_sharing.json` is a different chemistry that the cases do not use.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

See :ref:`Chap:ItoKMCSurfaceSpecies` and :ref:`Chap:ItoKMCSolidSpecies` for the surface and solid species.

Bagheri2018
-----------

:file:`Exec/Examples/ItoKMC/Bagheri2018` runs case 3 of the positive-streamer comparison of :cite:t:`Bagheri2018` in
axisymmetric coordinates, with the Ito-KMC model.
The setup is the same as in the ``CdrPlasma`` version (see :ref:`Chap:ExamplesCdrPlasma`): a 1.25 cm plane-plane gap
with 15 kV/cm, background ionization :math:`10^9\,\mathrm{m^{-3}}`, and a Gaussian seed of positive ions next to the
upper electrode.
The electrons are Ito particles, with the analytic transport coefficients of the paper for dry air, the ions M_plus and M_minus
are immobile CDR species, and photoionization uses Monte Carlo photons with the absorption function of Zheleznyak.

Only case 3 is included.
In axisymmetric coordinates each computational particle is a ring, and the cells next to the axis have so little
volume that they hold few computational particles.
Without photoionization (cases 1 and 2) these cells are starved of particles, the largest field moves off the axis, and
the streamer branches into a ring that stalls.
In case 3 photoionization keeps supplying electrons on the axis ahead of the head, and the streamer stays on the axis.
Unlike the paper, the chemistry adds a neutral Gaussian seed of electron-ion pairs at the ion seed, with peak density
:math:`10^{14}\,\mathrm{m^{-3}}`, which leaves the space charge unchanged and starts the avalanches near the axis.

* Case files: :file:`case3.json` (axisymmetric).
* Data files: :file:`chemistry3.json` (read through ``stepper.physics.chemistry_file``),
  :file:`bagheri2018_coefficients.dat` (transport table), :file:`make_chemistry.py` (writes both), and :file:`rod.ebg`
  (an optional rod electrode on the axis, added with ``geometry.file=rod.ebg``).
* Run with

  .. code-block:: bash

     discharge run case3.json -np 8

* The case writes the same quantities as the ``CdrPlasma`` version to :file:`diagnostics.csv`, with the electrons
  counted as the volume integral of their density ``stepper.ito.e.phi``.

ComparisonCdrPlasma
-------------------

:file:`Exec/Examples/ItoKMC/ComparisonCdrPlasma` runs the same streamer discharge with a fluid model
(``CdrPlasmaGodunovStepper``) and a particle model (``ItoKMCGodunovStepper``), so that the results can be compared
directly.
The case is a rod-needle electrode (:file:`rodneedledisk.ebg`) at 35 kV in a grounded 8 cm by 8 cm box of
atmospheric air, derived from ``AirBasic``.
The electrons are the only mobile species: Ito particles in the particle model, and a CDR density in the fluid model.
The three ion species are immobile in both.
The geometry, mesh, voltage, transport data (:file:`bolsig_air.dat`), reactions and initial seed are shared, and both
taggers refine on the same criterion with the same thresholds.

* Case files: :file:`cdr_plasma2d.json` and :file:`cdr_plasma3d.json` (fluid model), :file:`ito_kmc2d.json` and
  :file:`ito_kmc3d.json` (particle model). :file:`cdr_chemistry.json` and :file:`ito_chemistry.json` are the two
  chemistries with comments.
* Run with

  .. code-block:: bash

     discharge run ito_kmc2d.json -np 8
     discharge run cdr_plasma2d.json -np 8

``CdrPlasmaJSON`` takes the gas pressure in atmospheres while ``ItoKMCJSON`` takes it in Pascal, so the two chemistries
say ``1`` and ``101325`` for the same gas.
The cases write one plot file every 1 ns (``"output_dt": 1e-09``) and stop at 5 ns, so both models produce plot files
at the same six output times.
The two models do not agree exactly: the Ito-KMC results carry statistical noise and depend on the target number of
particles per cell and the merging algorithm, and the two steppers select their time steps by different rules.

PartialDischarge
----------------

:file:`Exec/Examples/ItoKMC/PartialDischarge` (a work in progress) runs a model of a discharge in a void: a spherical
gas void of radius 50 µm in a dielectric of permittivity 5 that fills the domain (:file:`void.ebg`), at 25 kV.
All species are Ito particles, and the case defines secondary emission from the dielectric.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Data files: :file:`bolsig_air.dat`. :file:`N2_molar_fraction.dat` and :file:`initial_particles.dat` are not read by
  the cases.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

The simulation is fully stochastic and starts from a single physical electron, and the random seed differs between
runs (``"random": {"seed": -1}``).
There is a substantial probability that the initial electron attaches before it ionizes, in which case the simulation
still proceeds but no discharge starts.
Another common event is that the initial electron ionizes but the resulting ions do not cause secondary electron
emission at the cathode side of the void.

WireWire
--------

:file:`Exec/Examples/ItoKMC/WireWire` (a work in progress) runs a model of a Townsend or streamer discharge between two
twisted insulated wires (:file:`wirewire.ebg`), with voltage fractions 0.5 and -0.5 and an applied voltage of 1.5 kV.
All species are Ito particles.
The particles and the fluid quantities live on separate grids (``"dual_grid": true``), and the particle grids are load
balanced by the particles (``"load_balance_particles": true``).

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Data files: :file:`bolsig_air.dat`.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8
