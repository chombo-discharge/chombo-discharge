## Exec/Tests/ItoKMC/JSON

Regression tests for the Ito-KMC model with the JSON plasma chemistry: a rod in 2D and a needle in 3D, in air.

* Cases (the chemistry is in each case): `regression2d.json`, `regression3d.json`, `regression_background2d.json`, `regression_stretched2d.json`

For an explanation of the parameters in the chemistry file, see the [chombo-discharge documentation](https://chombo-discharge.github.io/chombo-discharge/Applications/ItoKMC.html#json-0d-chemistry-interface).

# Running the test

```discharge run regression2d.json -np <num_proc>```

or in 3D

```discharge run regression3d.json -np <num_proc>```

# Output

Output is given to HDF5 files in the plt folder.
