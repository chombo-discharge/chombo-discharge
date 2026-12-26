## Exec/Examples/ItoKMC/PartialDischarge

This example (which is a work in progress) runs a model of 2D and 3D streamer discharges in a void geometry: a gas void
in a dielectric (`void.ebg`). It uses the Ito-KMC model.
For an explanation of the chemistry parameters, see the
[chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/ItoKMC.html#json-0d-chemistry-interface).

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

Data files:

* `bolsig_air.dat`: transport data for air, computed with BOLSIG+.
* `chemistry.json`: the plasma chemistry, with comments. The case files hold the same chemistry in
  `stepper.physics.chemistry` and do not read this file.
* `N2_molar_fraction.dat`, `initial_particles.dat`: data files that no case reads.

To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The algorithms and initial conditions are set in the case files. Output is written to HDF5 files in the `plt` folder.

## Caveats

This simulation is fully stochastic and starts from a single physical electron.
There is a substantial probability that the initial electron attaches before it ionizes, in which case the simulation
still proceeds but no discharge starts.
Another common event is that the initial electron ionizes but the resulting ions do not cause secondary electron
emission at the cathode side of the void.
