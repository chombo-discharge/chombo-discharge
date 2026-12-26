# Physics/BrownianWalker
This physics module solves for advection-diffusion process of a single scalar quantity. This module contains files for setting up the initial conditions
and species, integrators, and a cell tagger for refining grid cells. 

The source files consist of the following:

* **CD_BrownianWalkerSpecies.H/cpp** Implementation of ItoSpecies, for setting up initial conditions and turning on/off advection and diffusion.
* **CD_BrownianWalkerTagger.H/cpp**  Implementation of CellTagger, for flagging cells for refinement and coarsening.
* **CD_BrownianWalkerStepper.H/cpp** Implementation of TimeStepper, for advancing the advection-diffusion equation. 

## Running
A simulation is described by a case file. Start from one of the cases in `Exec/Tests/BrownianWalker`, edit it, and run it with the shared
executable in `Exec/Discharge`:

```shell
mpirun -np 4 $DISCHARGE_HOME/Exec/Discharge/main2d.<config>.ex case.json
```

Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
