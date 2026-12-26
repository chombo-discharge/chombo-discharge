## Exec/Examples/ItoKMC/AirDBD

This example runs a model of 2D and 3D streamer discharges over a dielectric surface: a live wheel electrode above a
dielectric box (`profile.ebg`). It uses the Ito-KMC model, with surface and solid species on the dielectric.
For an explanation of the chemistry parameters, see the
[chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/ItoKMC.html#json-0d-chemistry-interface).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

Data files:

* `bolsig_air.dat`: transport data for air, computed with BOLSIG+.
* `N2_molar_fraction.dat`: the molar fraction of N2.
* `initial_particles.dat`: the initial particles.
* `chemistry.json`: the plasma chemistry, with comments. The case files hold the same chemistry in
  `stepper.physics.chemistry` and do not read this file.
* `energy_sharing.json`: a different chemistry, which no case reads.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The algorithms and initial conditions are set in the case files. Output is written to HDF5 files in the `plt` folder.
