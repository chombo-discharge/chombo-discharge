# Physics/DischargeInception
This physics module predicts discharge inception. 
The user must supply transport coefficients, geometry, and electron sources. 

## Setting up a new application
To set up a new problem, use the Python script. For example:

```shell
python setup.py -base_dir=/home/foo/MyApplications -app_name=MyDischargeInception
```

To install within chombo-discharge:

```shell
python setup.py -base_dir=$DISCHARGE_HOME/MyApplications -app_name=MyDischargeInception
```

The application will then be installed to $DISCHARGE_HOME/MyApplications/MyDischargeInception.
The setup copies a starting geometry, `template.ebg`, into the application. Edit it, set `ComputationalGeometry.file = template.ebg` in the inputs file, and set the transport coefficients and electron sources in the application. Writing a geometry is described in the [documentation](https://chombo-discharge.github.io/chombo-discharge/Source/ComputationalGeometry.html#writing-a-geometry).
