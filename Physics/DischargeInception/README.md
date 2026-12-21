# Physics/DischargeInception
This physics module predicts discharge inception. 
The user must supply transport coefficients, geometry, and electron sources. 

## Running
A simulation is described by a case file. Start a case directory from the template of this module, then check and run it:

```shell
discharge new DischargeInception mycase
cd mycase
discharge check case.json
discharge run case.json -np 4
```

The template is `Templates/case.json` in this folder. Running cases is described in the
[documentation](https://chombo-discharge.github.io/chombo-discharge/Cases/Running.html).
