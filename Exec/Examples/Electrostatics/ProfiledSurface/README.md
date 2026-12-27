## Exec/Examples/Electrostatics/ProfiledSurface

This example solves the Poisson equation for the electric field around a live wheel electrode above a dielectric plate
with a profiled surface (`profile_2d.ebg`, `profile_3d.ebg`), using `FieldSolverGMG`.

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.

## Output

Output is written to HDF5 files in the `plt` folder.

2D                  | 3D
:------------------:|:-------------------------:
![](2d.png)         |  ![](3d.png)
