.. _Chap:ExamplesDischargeInception:

DischargeInception
==================

The examples in :file:`Exec/Examples/DischargeInception` compute discharge inception voltages and probabilities with
the ``DischargeInceptionStepper``, described in :ref:`Chap:DischargeInceptionModel`.
The stepper uses ``FieldSolverGMG`` for the field and ``CdrCTU`` for ion transport, and the ``DischargeInceptionTagger``
refines the mesh where :math:`\alpha \Delta x` exceeds ``refine_alpha``, for voltages up to ``max_voltage``.

The gas data is given in ``stepper.physics`` as functions, with no C++ code: the Townsend coefficients ``alpha`` and
``eta`` are tables of the field read from a BOLSIG+ file, and further coefficients are expressions.
Constants that the expressions use are set in the top-level ``parameters`` block:

.. code-block:: json

   {
     "parameters": { "pressure": 1.0, "temperature": 300, "gamma_ions": 0.001, "N": "pressure * atm / (kB * temperature)" },
     "stepper": {
       "type": "DischargeInceptionStepper",
       "mode": "stationary",
       "k_inception": 12,
       "output_file": "report.txt",
       "physics": {
         "alpha": {
           "kind": "table",
           "file": "bolsig_air.dat",
           "header": "E/N (Td)\tTownsend ioniz. coef. alpha/N (m2)",
           "of": "E",
           "scale": ["N * 1E-21", "N"]
         },
         "secondary_emission": { "kind": "expression", "expr": "gamma_ions" }
       }
     }
   }

In stationary mode (``"mode": "stationary"``) the stepper computes the inception voltage for a range of voltages and
takes no time steps (``"driver": {"max_steps": 0}``); the inception voltages are written to :file:`report.txt` and the
fields to the plot files.
In transient mode (``"mode": "transient"``) it follows a voltage curve in time.

MechanicalShaft
---------------

:file:`Exec/Examples/DischargeInception/MechanicalShaft` solves a discharge inception problem for a complex geometry
consisting of an electrode and an insulator: a grooved dielectric shaft through a live hollow electrode
(:file:`shaft.ebg`).
It uses data for atmospheric-pressure air from :file:`transport_data.txt`, and adds field emission from the electrode
as an expression of the field with the work function ``phi`` and field enhancement factor ``beta`` from
``parameters``.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D). Both run in stationary mode. The 3D case needs
  a lot of computational resources, and must be scaled down to run on a laptop or workstation.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

PartialDischarge
----------------

:file:`Exec/Examples/DischargeInception/PartialDischarge` solves a discharge inception problem for a void in a solid
insulator: a spherical void of radius 100 µm in a dielectric of permittivity 4 that fills the domain
(:file:`void.ebg`).
The gas data is read from :file:`bolsig_air.dat`.
The void wall carries a surface charge, given as an expression of position:

.. code-block:: json

   {
     "parameters": { "sigma0": -1e-07 },
     "stepper": {
       "physics": {
         "sigma": { "kind": "expression", "expr": "sigma0 * pow(sin(atan2(pos.y, sqrt(pos.x * pos.x + pos.z * pos.z))), 3)" }
       }
     }
   }

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D), both in stationary mode.
* Other files: :file:`template.ebg` and :file:`template2d.ebg` are geometries of three dielectric spheres (3D) and
  circles (2D) that the cases do not use.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

Vessel
------

:file:`Exec/Examples/DischargeInception/Vessel` solves a discharge inception problem for a high-voltage vessel
geometry: a rod electrode above a mushroom-shaped electrode (:file:`vessel2d.ebg`, :file:`vessel3d.ebg`).
It uses data for atmospheric-pressure air from :file:`transport_data.txt`.

* Case files: :file:`example2d.json` (2D, stationary mode) and :file:`example3d.json` (3D, transient mode).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8
     discharge run example3d.json -np 8

The 2D case computes the inception voltage for a starting electron that evolves into a critical avalanche, at positive
and negative polarity:

.. image:: ../../../../Exec/Examples/DischargeInception/Vessel/InceptionVoltagePlus.png
   :width: 48%

.. image:: ../../../../Exec/Examples/DischargeInception/Vessel/InceptionVoltageMinu.png
   :width: 48%

The 3D case runs in transient mode for a lightning impulse, given as an expression of time with its constants in
``parameters``:

.. code-block:: json

   {
     "parameters": { "peak": 50000.0, "start": 1e-09, "tail_time": 5e-05, "front_time": 1.2e-06 },
     "voltage": { "kind": "expression", "expr": "peak * (exp(-(t + start) / tail_time) - exp(-(t + start) / front_time))" }
   }

The case also defines the ion mobility, diffusion and density, and the detachment rate from negative ions, for
computing the discharge inception probability, and advects the negative ions during the impulse.
The figures below show the reconstructed K-value at one time step, and the instantaneous voltage with the
corresponding inception probability, which in this case is due to electron detachment from negative ions.

.. image:: ../../../../Exec/Examples/DischargeInception/Vessel/InceptionProbability.png
   :width: 48%

.. image:: ../../../../Exec/Examples/DischargeInception/Vessel/InceptionRegion3D.png
   :width: 48%

WireWire
--------

:file:`Exec/Examples/DischargeInception/WireWire` solves a discharge inception problem for two contacting insulated
wires (:file:`wirewire.ebg`), with voltage fractions 0.5 and -0.5 so that the wires are at opposite potentials.
The gas data is read from :file:`bolsig_air.dat`.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D), both in stationary mode.
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8
