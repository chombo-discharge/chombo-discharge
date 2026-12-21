## Exec/Examples/KineticMonteCarlo/Schlogl

This example runs a kinetic Monte Carlo solver for the Schlogl model.
The rate constants are the same as in [Cao et al., J. Chem. Phys. 124, 044109 (2006)](https://doi.org/10.1063/1.2159468).
For each run of the model the population converges to one of the two stable states.

The example is a standalone program: it defines the reactions in `main.cpp` and advances them without a mesh or a time
stepper.

Case files:

* `example.json`: the case. `app.algorithm` selects the algorithm (`ssa`, `tau` or `hybrid`), and the other entries
  of the `app` block are the number of steps and the solver parameters.

## Compiling

```
make -j8 DIM=2
```

## Running

```
mpirun -np 8 ./main2d.<config>.ex example.json
```

## Output

The output goes to the `pout.*` files, which contain data in the format

"Time" "KMC solution"

When run with MPI, each rank uses a different random seed and writes a different state.
