# Physics/RadiativeTransfer
This physics module solves for a radiative transfer problem. This module contains files for setting up the initial conditions and integrators. It does not feature adaptive mesh refinement. 

The source files consist of the following:

* **CD_RadiativeTransferSpecies.H/cpp** Implementation of RtSpecies, for setting up a radiative transfer equation. 
* **CD_RadiativeTransferStepper.H and CD_RadiativeTransferStepperImplem.H** Implementation of TimeStepper, for advancing the radiative transfer equation, either stationary or transient. 

## Running
A simulation is described by a case file. Start a case directory from the template of this module, then check and run it:

```shell
discharge new RadiativeTransfer mycase
cd mycase
discharge check case.json
discharge run case.json -np 4
```

The template is `Templates/case.json` in this folder. Running cases is described in the
[documentation](https://chombo-discharge.github.io/chombo-discharge/Cases/Running.html).
