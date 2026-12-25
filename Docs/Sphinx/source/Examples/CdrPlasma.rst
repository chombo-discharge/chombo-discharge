.. _Chap:ExamplesCdrPlasma:

CdrPlasma
=========

The examples in :file:`Exec/Examples/CdrPlasma` are fluid models of streamer discharges, using the ``CdrPlasma``
module described in :ref:`Chap:CdrPlasmaModel`.
All of them use ``CdrPlasmaGodunovStepper`` with ``FieldSolverGMG`` for the field, ``CdrCTU`` for the plasma species,
``CdrPlasmaJSON`` for the plasma chemistry (see :ref:`Chap:CdrPlasmaJSON`) and an ``ExpressionTagger`` on the
Townsend coefficients for refinement (see :ref:`Chap:CaseTaggers`).
They differ in the geometry, the chemistry and the radiative transfer solver: ``EddingtonSP1`` gives a deterministic
Helmholtz reconstruction of the photoionization, and ``McPhoto`` with discrete photons a stochastic one.

The solvers are chosen by ``type`` in the stepper block, and the chemistry is either written in
``stepper.physics.chemistry`` or read from the file named by ``stepper.physics.chemistry_file``:

.. code-block:: json

   {
     "stepper": {
       "type": "CdrPlasmaGodunovStepper",
       "field": { "type": "FieldSolverGMG" },
       "cdr": { "type": "CdrCTU" },
       "rte": { "type": "EddingtonSP1" },
       "physics": { "type": "CdrPlasmaJSON", "integrator": "explicit_midpoint", "chemistry": {} },
      "tagger": {
         "type": "ExpressionTagger",
         "refine": [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "above": 1.0 }],
         "coarsen": [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "below": 0.2 }]
       }
     }
   }

Bagheri2018
-----------

:file:`Exec/Examples/CdrPlasma/Bagheri2018` runs the positive-streamer comparison of :cite:t:`Bagheri2018` in
axisymmetric coordinates.
A positive streamer starts from a Gaussian seed of ionization next to the upper electrode of a 1.25 cm plane-plane gap,
with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The model has drift-diffusion electrons and immobile ions, with the analytic transport coefficients of the paper for
dry air.

* Case files: :file:`case1.json`, :file:`case2.json` and :file:`case3.json`, all axisymmetric (``"dim": "RZ"``).

  * Case 1: background ionization :math:`10^{13}\,\mathrm{m^{-3}}`, no photoionization.
  * Case 2: background ionization :math:`10^{9}\,\mathrm{m^{-3}}`, no photoionization.
  * Case 3: background ionization :math:`10^{9}\,\mathrm{m^{-3}}`, photoionization with the three-term Helmholtz fit
    of Bourdon et al.

* Data files: :file:`chemistry1.json`, :file:`chemistry2.json` and :file:`chemistry3.json` hold the chemistry of each
  case, and read the transport table :file:`bagheri2018_coefficients.dat`. The script :file:`make_chemistry.py` writes
  all four. :file:`rod.ebg` is an optional rod electrode on the axis.

* Run with

  .. code-block:: bash

     discharge run case1.json -np 8

The cases write the quantities of the paper's figures to :file:`diagnostics.csv` every nanosecond (see
:ref:`Chap:Diagnostics`): the time, the streamer length :math:`L = L_z - z_\mathrm{max}`, where :math:`z_\mathrm{max}`
is the height of the largest field, the largest field, the number of electrons and the total charge, in the units of
the paper:

.. code-block:: json

   "parameters": { "L_z": 0.0125 },
   "derived": { "Emag": "norm(stepper.field.E)" },
   "diagnostics": {
     "t_ns":        { "value": "1e9 * t" },
     "L_cm":        { "value": "100 * (L_z - argmax(Emag).y)" },
     "E_max_kV_cm": { "value": "1e-5 * max_all(Emag)" },
     "N_e":         { "integrand": "stepper.cdr.e.phi", "over": "volume" },
     "Q_nC":        { "integrand": "1e9 * qe * (stepper.cdr.M_plus.phi - stepper.cdr.M_minus.phi - stepper.cdr.e.phi)",
                      "over": "volume" }
   }

The rows are written at the first step at or after each nanosecond, which here is exactly on it, because
``driver.output_dt`` makes the time steps land on every nanosecond.
The voltage is the case's ``voltage`` block, and the chemistry comes from a file:

.. code-block:: json

   {
     "voltage": { "kind": "constant", "value": 18750.0 },
     "stepper": {
       "physics": { "type": "CdrPlasmaJSON", "chemistry_file": "chemistry1.json" }
     }
   }

The electrodes are the domain boundaries (``"geometry": {"file": "regular"}``), as in the paper.
Running with ``geometry.file=rod.ebg`` adds the rod electrode.

DeterministicAir
----------------

:file:`Exec/Examples/CdrPlasma/DeterministicAir` runs model streamer discharges in air in a high-voltage vessel
geometry: a rod electrode above a mushroom-shaped electrode (:file:`vessel2d.ebg`, :file:`vessel3d.ebg`).
The electrons and ions are drift-diffusion species, and photoionization uses ``EddingtonSP1`` (a Helmholtz
reconstruction with three photon species).
The transport data is the BOLSIG+ table :file:`bolsig_air.dat`.

* Case files: :file:`positive2d.json` and :file:`negative2d.json` (2D), :file:`positive3d.json` (3D),
  :file:`rz.json` (axisymmetric).
* Run with

  .. code-block:: bash

     discharge run positive2d.json -np 8

The polarity is the sign of the voltage, which is constant in time:

.. code-block:: json

   {
     "voltage": { "kind": "constant", "value": 80000.0 },
     "geometry": { "file": "vessel2d.ebg" }
   }

The 2D cases apply :math:`\pm 80` kV, the 3D case 30 kV and the axisymmetric case 40 kV.
The chemistry is written out in ``stepper.physics.chemistry``; :file:`air_chemistry.json` is the same chemistry with
comments.
Typical output for positive (top) and negative (bottom) streamers:

.. image:: ../../../../Exec/Examples/CdrPlasma/DeterministicAir/positive2d.png
   :width: 48%

.. image:: ../../../../Exec/Examples/CdrPlasma/DeterministicAir/negative2d.png
   :width: 48%

ProfiledSurface
---------------

:file:`Exec/Examples/CdrPlasma/ProfiledSurface` runs a Cartesian 2D model of a positive streamer over a profiled
dielectric.
The geometry :file:`profile.ebg` is a live rod above a dielectric plate (permittivity 3) whose top face has circular
grooves.
The electrons and ions are drift-diffusion species, photoionization uses ``EddingtonSP1``, and the transport data is
read from :file:`transport_air.dat`.

* Case files: :file:`positive_circle2d.json` (2D, 25 kV).
* Run with

  .. code-block:: bash

     discharge run positive_circle2d.json -np 8

``driver.refine_dielectrics`` refines the mesh around the dielectric surface as well as around the electrode.
The chemistry is written out in ``stepper.physics.chemistry``; :file:`air_chemistry.json` is the same chemistry with
comments.

.. image:: ../../../../Exec/Examples/CdrPlasma/ProfiledSurface/ProfiledSurface2d.png
   :width: 100%

Sprite
------

:file:`Exec/Examples/CdrPlasma/Sprite` runs a model of a sprite discharge.
The model is set up with a positive cloud charge that asymptotically decays with a specified rate.
The remaining field resembles a dipole field from the cloud and ground, which initiates a sprite discharge at
approximately 80 km altitude.
The electrons and ions are drift-diffusion species, and the ionizing photons are transported with ``McPhoto``.

* Case files: :file:`sprite2d.json` (2D), :file:`sprite3d.json` (3D). The 3D case generates hundreds of millions of
  grid cells and needs a cluster or supercomputer.
* Data files: :file:`bolsig_air.dat` (transport data), :file:`ENMSIS_Atmosphere.dat` (density, temperature and
  pressure of the atmosphere against height), :file:`tanh.dat` (a height profile of the background density, including
  the ionosphere). :file:`air_chemistry2d.json` and :file:`air_chemistry3d.json` are the chemistries of the cases with
  comments.
* Run with

  .. code-block:: bash

     discharge run sprite2d.json -np 8

The domain is 400 km wide and 200 km high, with no embedded boundaries.
The gas is read from the atmosphere table, and the tagger refines a fixed box around the altitude where the sprite
starts in addition to its field-based criteria:

.. code-block:: json

   {
     "stepper": {
       "physics": {
         "chemistry": {
           "gas": { "law": "table", "file": "ENMSIS_Atmosphere.dat", "height": 0, "density": 1, "temperature": 2, "pressure": 3 }
         }
       },
       "tagger": {
         "type": "ExpressionTagger",
         "ref_boxes": [{ "lo": [-100000.0, 70000.0, 0.0], "hi": [100000.0, 85000.0, 0.0], "level": 4 }]
       }
     }
   }

.. image:: ../../../../Exec/Examples/CdrPlasma/Sprite/sprite2d.png
   :width: 48%

.. image:: ../../../../Exec/Examples/CdrPlasma/Sprite/sprite3d.png
   :width: 48%

StochasticAir
-------------

:file:`Exec/Examples/CdrPlasma/StochasticAir` runs the same kind of model as ``DeterministicAir``, in the same vessel
geometry, but the ionizing photons are discrete Monte Carlo photons, so the photoionization is stochastic:

.. code-block:: json

   {
     "stepper": {
       "rte": { "type": "McPhoto" },
       "physics": { "type": "CdrPlasmaJSON", "discrete_photons": true }
     }
   }

* Case files: :file:`positive2d.json` and :file:`negative2d.json` (2D, :math:`\pm 80` kV), :file:`positive3d.json`
  (3D, 15 kV), :file:`rz.json` (axisymmetric, 30 kV).
* Data files: :file:`bolsig_air.dat` (transport data). :file:`air_chemistry.json` is the chemistry of the cases with
  comments.
* Run with

  .. code-block:: bash

     discharge run positive2d.json -np 8

Typical output for positive (top) and negative (bottom) streamers:

.. image:: ../../../../Exec/Examples/CdrPlasma/StochasticAir/positive2d.png
   :width: 48%

.. image:: ../../../../Exec/Examples/CdrPlasma/StochasticAir/negative2d.png
   :width: 48%
