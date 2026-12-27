## Exec/Examples/AdvectionDiffusion/PipeFlow

This example solves an advection-diffusion problem with a flow diagonal to the grid inside a pipe.
The pipe is defined in `pipe.ebg`: the gas fills a pipe along the diagonal of the xy plane, and the region outside it is
an electrode.

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
