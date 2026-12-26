# Physics/MeshODE
This physics module solves for an ODE problem of a single scalar quantity. 

The source files consist of the following:

* **CD_MeshODEStepper.H** Implementation of TimeStepper, for advancing the equations of motion.

## Running
A simulation is described by a case file. Start from one of the cases in `Exec/Tests/MeshODE`, edit it, and run it with the shared
executable in `Exec/Discharge`:

```shell
mpirun -np 4 $DISCHARGE_HOME/Exec/Discharge/main2d.<config>.ex case.json
```

Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
