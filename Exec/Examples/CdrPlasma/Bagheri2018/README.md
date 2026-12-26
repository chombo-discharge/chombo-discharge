## Exec/Examples/CdrPlasma/Bagheri2018

This example runs the positive-streamer comparison of

B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
Plasma Sources Sci. Technol. 27 095002 (2018),

in axisymmetric coordinates.
A positive streamer starts from a Gaussian seed of ionization next to the upper electrode of a 1.25 cm plane-plane gap,
with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The model has drift-diffusion electrons and immobile ions, with the analytic transport coefficients of the paper for
dry air.

Case files:

* `case1.json`: background ionization 1e13 m^-3, no photoionization.
* `case2.json`: background ionization 1e9 m^-3, no photoionization.
* `case3.json`: background ionization 1e9 m^-3, photoionization with the three-term Helmholtz fit of Bourdon et al.

Data files:

* `chemistry1.json`, `chemistry2.json`, `chemistry3.json`: the plasma chemistry of each case, read through
  `stepper.physics.chemistry_file`.
* `bagheri2018_coefficients.dat`: the transport table that the chemistry files read.
* `make_chemistry.py`: writes the transport table and the chemistry files.
* `rod.ebg`: an optional rod electrode on the axis, attached to the live upper boundary.

The electrodes are the domain boundaries, as in the paper. To add the rod electrode, run with
`geometry.file=rod.ebg`.

## Compiling

The example has its own program, which adds a time stepper that writes the report below and applies the voltage
`app.voltage` of the case file. Compile it in axisymmetric coordinates:

```
make -j8 DIM=RZ
```

## Running

```
mpirun -np 8 ./main2d.<config>.RZ.ex case1.json
```

## Output

The program writes the time, the streamer length L, the largest field E_max, the number of electrons, and the total
charge to `app.report_file` (`case1.dat`, `case2.dat`, `case3.dat`) every `app.report_interval`, as in the figures of
the paper. Plot files are written to the `plt` folder.
