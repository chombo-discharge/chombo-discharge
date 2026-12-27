## Exec/Examples/CdrPlasma/StochasticAir

This example runs model 2D, 3D and axisymmetric streamer discharges in a high-voltage vessel geometry: a rod electrode
above a mushroom-shaped electrode (`vessel2d.ebg`, `vessel3d.ebg`).

The model uses drift-diffusion for the electrons and ions, and Monte Carlo transport for the ionizing photons, which
makes the photoionization stochastic. For an explanation of the chemistry parameters, see the
[chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/CdrPlasmaModel.html#json-interface).

Case files:

* `positive2d.json` and `negative2d.json`: 2D positive and negative streamers.
* `positive3d.json`: 3D positive streamer.
* `rz.json`: axisymmetric positive streamer.

Data files:

* `bolsig_air.dat`: transport data for air, computed with BOLSIG+.
* `air_chemistry.json`: the plasma chemistry, with comments. The case files hold the same chemistry in
  `stepper.physics.chemistry` and do not read this file.
* `transport_data.txt`: a transport table that no case reads.

To run:

```
discharge run positive2d.json -np 8
discharge run positive3d.json -np 8
discharge run rz.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The algorithms and initial conditions are set in the case files.

## Output

Output is written to HDF5 files in the `plt` folder.
The panels below show typical output for positive (top) and negative (bottom) streamers.

<img src="positive2d.png" alt="Positive streamer" width="400"/>
<img src="negative2d.png" alt="Negative streamer" width="400"/>
