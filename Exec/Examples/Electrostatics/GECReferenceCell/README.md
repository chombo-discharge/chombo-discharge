## Exec/Examples/Electrostatics/GECReferenceCell

This example solves the Poisson equation for the electric field in the GEC reference cell (`gec.ebg`): two electrode
assemblies facing each other across a gap, each an inner electrode (the lower one live), a ring electrode around it and
an insulator behind both, inside a grounded vessel.

Case files:

* `example2d.json`: 2D case, with refinement ratios that alternate between 4 and 2.
* `example3d.json`: 3D case.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
Output is written to HDF5 files in the `plt` folder.
