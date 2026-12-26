# Physics/RadiativeTransfer
This physics module solves for a radiative transfer problem. This module contains files for setting up the initial conditions and integrators. It does not feature adaptive mesh refinement. 

The source files consist of the following:

* **CD_RadiativeTransferSpecies.H/cpp** Implementation of RtSpecies, for setting up a radiative transfer equation. 
* **CD_RadiativeTransferStepper.H and CD_RadiativeTransferStepperImplem.H** Implementation of TimeStepper, for advancing the radiative transfer equation, either stationary or transient. 

## Running
A simulation is described by a case file. Start from one of the cases in `Exec/Tests/RadiativeTransfer`, edit it, and run it with the shared
executable in `Exec/Discharge`:

```shell
mpirun -np 4 $DISCHARGE_HOME/Exec/Discharge/main2d.<config>.ex case.json
```

Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
