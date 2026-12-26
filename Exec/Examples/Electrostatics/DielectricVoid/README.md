## Exec/Examples/Electrostatics/DielectricVoid

Electrostatics in the geometry of `Exec/Examples/ItoKMC/PartialDischarge`: a gas void (a sphere in 3D, a cylinder in
2D) inside a dielectric, in a uniform field set up by the potentials 0 and 1 on the low and high y sides of the domain.
The mesh and geometry are those of the PartialDischarge example.

The void is small compared to the domain, so the exact solution is that of a void in an infinite dielectric: a uniform
field inside the void, and the uniform field plus a dipole outside it. After the solve, the example compares the
following with the exact solution, in the cells near the void:

* A: the computed potential at the cell centers;
* B: the electric field from the computed potential, at the cell centers;
* C: the electric field from the exact potential (the gradient operator alone), at the cell centers;
* D: B interpolated to the cell centroids, which is what the plot files show;
* E: the exact electric field interpolated from the cell centers to the centroids (the interpolation alone);
* F: C interpolated to the centroids.

The errors are written to `pout.0`, per phase, level and cell type (regular or cut), together with the cut cells with
the largest error D. Neglecting the images of the dipole in the domain sides gives the exact solution an error of the
order of (radius/domain size)^2 in 2D and (radius/domain size)^3 in 3D, which bounds how small the measured errors can
become.

Case files:

* `example2d.json`: 2D case.
* `example3d.json`: 3D case.

The void radius and permittivity are `geometry.params.radius` and `geometry.params.permittivity`, which the program
also reads for the exact solution. `app.num_worst` is the number of worst cut cells to list per phase, and
`app.max_radius` the distance from the void center, in void radii, of the cells in the diagnostics.

The field solver is the class of `stepper.field`: `FieldSolverGMG`, or `FieldSolverAMG` with its options, which needs
`USE_PETSC=TRUE`. To refine a box as well, e.g. to put the whole void on the finest level, add a `RefinementBoxTagger`
block to the stepper and set `driver.initial_regrids` to 1:

```json
"tagger": {
  "type": "RefinementBoxTagger",
  "verbosity": -1,
  "buffer": 0,
  "ref_boxes": [{"lo": [-7.5e-05, -7.5e-05, 0.0], "hi": [7.5e-05, 7.5e-05, 0.0], "level": 6}]
}
```

## Compiling

The diagnostics are computed by a program in this directory. To compile it, type

```
make -j8 USE_PETSC=TRUE MPI=TRUE DIM=2
make -j8 USE_PETSC=TRUE MPI=TRUE DIM=3
```

or leave out `USE_PETSC=TRUE` to build without `FieldSolverAMG`.

## Running

```
mpirun -np 8 ./main2d.<config>.ex example2d.json
mpirun -np 8 ./main3d.<config>.ex example3d.json
```
