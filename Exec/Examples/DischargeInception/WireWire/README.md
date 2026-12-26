## Exec/Examples/DischargeInception/WireWire

This example solves a discharge inception problem for two contacting insulated wires (`wirewire.ebg`), with voltage
fractions 0.5 and -0.5.

The case uses input data for atmospheric-pressure air, computed with BOLSIG+ (`bolsig_air.dat`), and runs in
stationary mode (no transient evolution).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case. It might require substantial computational resources, and might need to be scaled down
  to run on a laptop or workstation.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The inception voltages are written to `report.txt`, and the fields to HDF5 files in the `plt` folder.
