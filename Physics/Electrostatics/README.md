# Physics/Electrostatics
This physics module runs one of the electrostatic field solvers.
It does not feature mesh refinement, but this is possible to implement by adding a CellTagger to the module. 

The source files consist of the following:

* **CD_FieldStepper.H/cpp** Implementation of TimeStepper, for solving the Poisson equation. 

## Setting up a new application
To set up a new problem, use the Python script. For example:

```shell
python setup.py -base_dir=/home/foo/MyApplications -app_name=MyElectrostatics
```

To install within chombo-discharge:

```shell
python setup.py -base_dir=$DISCHARGE_HOME/MyApplications -app_name=MyElectrostatics
```

The application will be installed to $DISCHARGE_HOME/MyApplications/MyElectrostatics.
The setup copies a starting geometry, `template.ebg`, into the application. Edit it, set `ComputationalGeometry.file = template.ebg` in the inputs file, and set the initial conditions there too. Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).

## Modifying the application
Users are free to modify this application, e.g. adding support for mesh refinement or setting up more complex boundary conditions. 
