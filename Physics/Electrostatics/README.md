# Physics/Electrostatics
This physics module runs one of the electrostatic field solvers.
It does not feature mesh refinement, but this is possible to implement by adding a CellTagger to the module. 

The source files consist of the following:

* **CD_FieldStepper.H/cpp** Implementation of TimeStepper, for solving the Poisson equation. 

## Running
A simulation is described by a case file. Start from one of the cases in `Exec/Tests/Electrostatics`, edit it, and run it with the shared
executable in `Exec/Discharge`:

```shell
mpirun -np 4 $DISCHARGE_HOME/Exec/Discharge/main2d.<config>.ex case.json
```

Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
