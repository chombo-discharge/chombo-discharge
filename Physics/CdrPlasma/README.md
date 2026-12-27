# Physics/CdrPlasma
This physics module solves the minimal plasma model

The folders contains

* **PlasmaModels** Implementations of various plasma models. 
* **TimeSteppers** Implementations of the various time integration algorithms.
* **CellTaggers** Implementations of various cell taggers.
* **Data** Various data (e.g. transport data). 

## Running
A simulation is described by a case file. Start from one of the cases in `Exec/Tests/CdrPlasma`, edit it, and run it with the shared
executable in `Exec/Discharge`:

```shell
mpirun -np 4 $DISCHARGE_HOME/Exec/Discharge/main2d.<config>.ex case.json
```

Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
