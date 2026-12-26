## Exec/Examples/DischargeInception/PartialDischarge

This example solves a discharge inception problem for a void in a solid insulator (`void.ebg`), with a surface charge
on the void wall.

The case uses input data for atmospheric-pressure air, computed with BOLSIG+ (`bolsig_air.dat`), and runs in
stationary mode (no transient evolution).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case. It might require substantial computational resources, and might need to be scaled down
  to run on a laptop or workstation.

Other files:

* `template.ebg`, `template2d.ebg`: geometries of three dielectric spheres (3D) or circles (2D), which no case reads.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The inception voltages are written to `report.txt`, and the fields to HDF5 files in the `plt` folder.
