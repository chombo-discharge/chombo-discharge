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

## Running

```
discharge run case1.json -np 8
```

## Output

The `diagnostics` block of the case writes the quantities of the paper's figures to `diagnostics.csv` every
nanosecond (`driver.diagnostics_dt`): the time in ns, the streamer length L = L_z - z_max in cm, where z_max is the
height of the largest field, the largest field E_max in kV/cm, the number of electrons N_e, and the total charge Q in
nC. Plot files are written to the `plt` folder.
