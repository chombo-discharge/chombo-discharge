## Exec/Examples/Electrostatics/MechShaft

This example solves the Poisson equation for the electric field around a simplified mechanical bushing: a grooved
dielectric shaft through a live hollow electrode (`shaft.ebg`).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

The 3D case takes a few minutes to complete, and should be run with MPI:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.

The figure below shows the electric field magnitude sliced through the center of the domain.

<img src="example3d.png" alt="Electric field" width="800"/>
