## Exec/Examples/ItoKMC/ComparisonCdrPlasma

This example runs the *same* streamer discharge problem with two different plasma models, so that the results can be
compared directly:

* A fluid model, `Physics/CdrPlasma`, using `CdrCTU` for transport and `McPhoto` for radiative transfer.
* A particle model, `Physics/ItoKMC`, using `ItoSolver` for the electrons, `McPhoto` for radiative transfer, and a
  kinetic Monte Carlo description of the plasma chemistry.

The electrons are the only species that move: they are Ito particles in the Ito-KMC model and a CDR density in the
CdrPlasma model. The three ion species are immobile in both. The geometry, mesh, applied voltage, transport data,
chemistry, and initial seed are shared.

The case is a rod-needle electrode (`rodneedledisk.ebg`) at 35 kV in a grounded 8 cm x 8 cm box of atmospheric air, and
is derived from `Exec/Examples/ItoKMC/AirBasic`.

Case files:

* `cdr_plasma2d.json`, `cdr_plasma3d.json`: the fluid model in 2D and 3D.
* `ito_kmc2d.json`, `ito_kmc3d.json`: the particle model in 2D and 3D.

Data files:

* `bolsig_air.dat`: transport data (BOLSIG+) for both models.
* `cdr_chemistry.json`, `ito_chemistry.json`: the chemistry of the fluid and particle models, with comments. The case
  files hold the same chemistry in `stepper.physics.chemistry` and do not read these files.

## Notes on the comparison

Both chemistries read the electron mobility, diffusion coefficient, mean energy, Townsend coefficients, and all
reaction rates from the same `bolsig_air.dat`, and both cell taggers refine on the same criterion with the same
thresholds. Note that `CdrPlasmaJSON` takes the gas pressure in atmospheres while `ItoKMCJSON` takes it in Pascal, so
the two chemistries say `1` and `101325` for the same gas.

The two models do not agree exactly. The Ito-KMC results carry statistical noise and depend on the target number of
particles per cell and the superparticle merging algorithm; the two time steppers also select their time steps by
different rules, so the runs take a different number of steps to reach the same time.

## Running

```
discharge run ito_kmc2d.json -np 8
discharge run cdr_plasma2d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.

## Output

Output is written to HDF5 files in the `plt` folder. The cases write one plot file every 1 ns and stop at 5 ns, so both
models produce plot files at the same six output times.
