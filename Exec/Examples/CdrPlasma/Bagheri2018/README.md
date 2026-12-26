## Exec/Examples/CdrPlasma/Bagheri2018

This example runs the positive-streamer comparison of

B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
Plasma Sources Sci. Technol. 27 095002 (2018),

in axisymmetric coordinates.
A positive streamer starts from a Gaussian seed of ionization next to the upper electrode of a 1.25 cm plane-plane gap, with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The model has drift-diffusion electrons and immobile ions, with the paper's analytic transport coefficients for dry air.

* Input script: case1.json, case2.json and case3.json
* Plasma chemistry: chemistry1.json, chemistry2.json and chemistry3.json, corresponding to the ones above. 
* Transport table: bagheri2018_coefficients.dat
* make_chemistry.py writes the transport table and the chemistry files.

The three cases are

* case 1: background ionization 1e13 m^-3, no photoionization,
* case 2: background ionization 1e9 m^-3, no photoionization,
* case 3: background ionization 1e9 m^-3, photoionization with the three-term Helmholtz fit of Bourdon et al.

The electrodes are the domain boundaries, as in the paper.
`ComputationalGeometry.file = rod.ebg` adds a rod electrode on the axis to the live upper boundary.

# Compilation

To compile:

```make -s -j<num_proc> OPT=HIGH DEBUG=FALSE MPI=TRUE DIM=RZ```

# Running the example

To run with MPI:

```mpirun -np <num_proc> main2d.*.RZ.ex case1.json```

# Output

The program writes the time, the streamer length L, the largest field E_max, the number of electrons, and the total charge to `case#.dat`, as in the paper's figures.
Plot files are written to the plt folder.
