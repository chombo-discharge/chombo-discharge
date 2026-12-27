## Exec/Examples/KineticMonteCarlo/AirDischarge

This example runs a kinetic Monte Carlo solver for a simple discharge model in air, without spatial resolution.
The transport data is computed with BOLSIG+ (`bolsig_air.dat`), and the user sets a uniform background field.

The example is a standalone program: it reads the plasma chemistry through `ItoKMCJSON` and advances the reactions
with the chosen algorithm, without a mesh or a time stepper.

Case files:

* `example.json`: the case. `app.num_initial_electrons` is the initial number of electrons, `app.E` the background
  field, `app.dt` the time step and `app.stop_time` the stop time. `stepper.physics.algorithm` selects the reaction
  algorithm.

Data files:

* `chemistry.json`: the plasma chemistry, read through `stepper.physics.chemistry_file`.
* `bolsig_air.dat`: transport data for air, computed with BOLSIG+.

## Compiling

```
make -j8 DIM=2
```

## Running

```
mpirun -np 8 ./main2d.<config>.ex example.json
```

## Output

The output goes to what are normally the `pout.*` files. To make it easy to compare reaction algorithms, these are
named by the algorithm instead, e.g. `prc.0`, `ssa.0` or `explicit_euler.0` instead of `pout.0`.
The files contain data in the format

"Time" "Species population numbers (array)"

When run with MPI, each rank uses a different random seed and writes a different state.
