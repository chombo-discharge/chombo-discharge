## Exec/Examples/DischargeInception/Vessel

This example solves a discharge inception problem for a high-voltage vessel geometry: a rod electrode above a
mushroom-shaped electrode (`vessel2d.ebg`, `vessel3d.ebg`).

The cases use input data for atmospheric-pressure air, computed with BOLSIG+ (`transport_data.txt`).

Case files:

* `example2d.json`: 2D case in stationary mode (no transient evolution).
* `example3d.json`: 3D case in transient mode, for a lightning impulse.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The stepper writes its report (the inception voltages, in stationary mode) to `report.txt`, and the fields to HDF5
files in the `plt` folder.

## Stationary mode (2D)

The two figures below show the inception voltage for a starting electron evolving into a critical avalanche at
positive and negative polarity.

<img src="InceptionVoltagePlus.png" alt="Positive polarity" width="400"/>
<img src="InceptionVoltageMinu.png" alt="Negative polarity" width="400"/>

## Transient mode (3D)

The voltage is a lightning impulse, given as an expression of time in the case file. The case defines the ion mobility
and ion density for computing the discharge inception probability, and advects the negative ions during the impulse.

The figure below shows the reconstructed K-value (at an arbitrary time step in the simulation).

<img src="InceptionProbability.png" alt="Inception probability" width="400"/>

The next figure shows the instantaneous voltage and the corresponding discharge inception probability, which in this
case is due to electron detachment from negative ions.

<img src="InceptionRegion3D.png" alt="Inception region" width="400"/>
