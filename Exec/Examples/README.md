# Examples

This folder contains ready-to-run example cases for the chombo-discharge physics modules.
The examples are set up so that they run on desktops, but scale to supercomputers.

The examples are organized by physics module (from `$DISCHARGE_HOME/Physics`), with one directory per example.
Each directory is a case directory: one or more case files (`.json`), usually a geometry file (`.ebg`), and the data
files that the cases read (transport tables, chemistry files, and so on). The `dim` key of a case file says whether it
is a 2D, 3D or axisymmetric (`RZ`) case.

## Running an example

Most examples run with the shared chombo-discharge binaries. With chombo-discharge installed (`make install`), or
with `DISCHARGE_HOME` set and the binaries in `$DISCHARGE_HOME/Exec/Discharge` built, run a case from its directory
with the `discharge` command (`$DISCHARGE_HOME/Bin/discharge` in a source tree):

```
discharge check example2d.json
discharge run example2d.json -np 8
```

`check` validates the case without running it; `run` runs it, through `mpirun` when `-np` is given. Settings can be
overridden on the command line with dotted paths, e.g.

```
discharge run example2d.json -np 8 driver.max_steps=10
```

In a job script, `discharge binary example2d.json` prints the binary that runs the case:

```
mpirun -np 8 $(discharge binary example2d.json) run example2d.json
```

In a source tree, the shared binaries are built with

```
cd $DISCHARGE_HOME/Exec/Discharge
make -j8 DIM=2
make -j8 DIM=3
make -j8 DIM=RZ
```

## Examples with their own program

A few examples add C++ code of their own and have a `main.cpp` and a `GNUmakefile`:

* `BrownianWalker/ParticleMerge`
* `CdrPlasma/Bagheri2018`
* `Electrostatics/DielectricVoid`
* `ItoKMC/Bagheri2018`
* `KineticMonteCarlo/AirDischarge`
* `KineticMonteCarlo/Schlogl`

These are compiled in their own directory, and the executable is given the case file, e.g.

```
make -j8 DIM=2
mpirun -np 8 ./main2d.<config>.ex example2d.json
```

The README in each directory gives the details.
