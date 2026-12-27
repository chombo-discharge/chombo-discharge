## Exec/Examples/Electrostatics/PETSc

Example of `FieldSolverAMG`, which assembles the electrostatic operator as a PETSc matrix and solves it with a PETSc
Krylov method preconditioned by algebraic multigrid.

The problem is the same as in `Exec/Examples/Electrostatics/ProfiledSurface`: a live wheel electrode above a dielectric
plate with a profiled surface (`profile_2d.ebg`, `profile_3d.ebg`). The mesh is refined around the electrode and the
dielectric, and the case files are those of `ProfiledSurface` with a `FieldSolverAMG` block in `stepper.field`. The
embedded-boundary stencils of `FieldSolverAMG` (`eb_order = 1`, `eb_weight = 4`) are those of `FieldSolverGMG` with
`gmg_bc_order = 1` and `gmg_bc_weight = 4`, so the plot files can be compared with those of the `ProfiledSurface`
cases, which use `FieldSolverGMG`.

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.
* `regression2d.json`, `regression3d.json`: coarser versions of the same problem, for the test suite.

PETSc must be installed, `PETSC_DIR` set, and the shared binaries built with `USE_PETSC=TRUE`. To run:

```
discharge run example2d.json -np 8
discharge run example3d.json -np 8
```

See `Exec/Examples/README.md` for how to build the shared binaries and use the `discharge` command.

The solver settings are in `stepper.field`. `petsc_verbosity` prints the residual at every Krylov iteration (1), the
true residual as well (2), and the solver and preconditioner (3). Other PETSc options can be given with the prefix
`-fieldsolveramg_` through the `PETSC_OPTIONS` environment variable, e.g.

```
PETSC_OPTIONS="-fieldsolveramg_ksp_view" mpirun -x PETSC_OPTIONS -np 8 $(discharge binary example2d.json) run example2d.json
```

## Output

Output is written to HDF5 files in the `plt` folder: the potential, the space charge, the electric field and the
surface charge on every level.
