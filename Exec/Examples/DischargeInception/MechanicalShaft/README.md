## Exec/Examples/DischargeInception/MechanicalShaft

This example solves a discharge inception problem for a complex geometry consisting of an electrode and an insulator:
a grooved dielectric shaft through a live hollow electrode (`shaft.ebg`).

The case uses input data for atmospheric-pressure air, computed with BOLSIG+ (`transport_data.txt`), and runs in
stationary mode (no transient evolution).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case. It requires a lot of computational resources, and needs to be scaled down to run on a
  laptop or workstation.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The inception voltages are written to `report.txt`, and the fields to HDF5 files in the `plt` folder.
