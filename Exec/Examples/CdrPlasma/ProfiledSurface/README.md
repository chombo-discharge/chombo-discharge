## Exec/Examples/CdrPlasma/ProfiledSurface

This example runs a Cartesian 2D model of a positive streamer over a profiled dielectric.
The geometry (`profile.ebg`) is a live rod above a dielectric plate whose top face has circular grooves.

The model uses drift-diffusion for the electrons and ions, and a Helmholtz reconstruction for the ionizing photons.
For an explanation of the chemistry parameters, see the
[chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/CdrPlasmaModel.html#json-interface).

Case files:

* `positive_circle2d.json`: 2D positive streamer.

Data files:

* `transport_air.dat`: transport data for air.
* `air_chemistry.json`: the plasma chemistry (reactions and initial conditions), with comments. The case file holds
  the same chemistry in `stepper.physics.chemistry` and does not read this file.

To run:

```
discharge run positive_circle2d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The algorithms and initial conditions are set in the case file.

## Output

Output is written to HDF5 files in the `plt` folder.

<img src="ProfiledSurface2d.png" alt="2D streamer" width="100%"/>
