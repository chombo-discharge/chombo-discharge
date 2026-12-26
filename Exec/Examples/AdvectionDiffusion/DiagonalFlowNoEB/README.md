## Exec/Examples/AdvectionDiffusion/DiagonalFlowNoEB

This example solves an advection-diffusion problem with a flow diagonal to the grid, without embedded boundaries.
A Gaussian blob is advected by a constant velocity and diffuses while the mesh is refined around it.

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
