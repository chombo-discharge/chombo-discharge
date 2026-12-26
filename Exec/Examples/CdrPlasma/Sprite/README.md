## Exec/Examples/CdrPlasma/Sprite

This example runs a model of a sprite discharge in 2D and 3D.
The model is set up with a positive cloud charge that asymptotically decays with a specified rate.
The remaining field resembles a dipole field from the cloud and ground, which initiates a sprite discharge at
approximately 80 km altitude.

The model uses drift-diffusion for the electrons and ions, and Monte Carlo transport for the ionizing photons.
For an explanation of the chemistry parameters, see the
[chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/CdrPlasmaModel.html#json-interface).

Case files:

* `sprite2d.json`: 2D case.
* `sprite3d.json`: 3D case. It generates a lot of mesh (hundreds of millions of grid cells) and needs a cluster or
  supercomputer.

Data files:

* `bolsig_air.dat`: transport data for air, computed with BOLSIG+.
* `ENMSIS_Atmosphere.dat`: density, temperature and pressure of the atmosphere as functions of height.
* `tanh.dat`: a height profile of the background density, including the ionosphere, used for the initial conditions.
* `air_chemistry2d.json`, `air_chemistry3d.json`: the plasma chemistry (reactions and initial conditions), with
  comments. The case files hold the same chemistry in `stepper.physics.chemistry` and do not read these files.

To run:

```
discharge run sprite2d.json -np 8
discharge run sprite3d.json -np <num_ranks>
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.
The algorithms and initial conditions are set in the case files.

## Output

Output is written to HDF5 files in the `plt` folder.

2D sprite discharge |  3D sprite discharge
:------------------:|:-------------------------:
![](sprite2d.png)   |  ![](sprite3d.png)
