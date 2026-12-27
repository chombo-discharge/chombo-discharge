## Exec/Examples/Electrostatics/Armadillo

This example solves the Poisson equation for the electric field around a single electrode in the shape of an
armadillo. The geometry `armadillo.ebg` reads the surface mesh `armadillo.stl`, which was supplied externally.

Case files:

* `armadillo3d.json`: 3D case.

This example takes several minutes to complete, and should be run with MPI:

```
discharge run armadillo3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.

The figure below shows the electric field magnitude on the surface (with an effective resolution of 512x512x512).

<img src="ElectricField.png" alt="Electric field" width="400"/>
