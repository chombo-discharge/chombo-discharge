# Physics/AdvectionDiffusion
This physics module solves for an advection-diffusion process of a single scalar quantity. This module contains files for setting up the initial conditions
and advected species, basic integrators, and a cell tagger for refining grid cells. 

The source files consist of the following:

* **CD_AdvectionDiffusionSpecies.H** Implementation of CdrSpecies, for setting up initial conditions and turning on/off advection and diffusion.
* **CD_AdvectionDiffusionTagger.H/cpp**  Implementation of CellTagger, for flagging cells for refinement and coarsening.
* **CD_AdvectionDiffusionStepper.H/cpp** Implementation of TimeStepper, for advancing the advection-diffusion equation. 

## Running
A simulation is described by a case file. Start a case directory from the template of this module, then check and run it:

```shell
discharge new AdvectionDiffusion mycase
cd mycase
discharge check case.json
discharge run case.json -np 4
```

The template is `Templates/case.json` in this folder. Running cases is described in the
[documentation](https://chombo-discharge.github.io/chombo-discharge/Cases/Running.html).
