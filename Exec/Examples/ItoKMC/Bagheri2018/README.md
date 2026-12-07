## Exec/Examples/ItoKMC/Bagheri2018

This example runs the positive-streamer comparison of

B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
Plasma Sources Sci. Technol. 27 095002 (2018),

in axisymmetric coordinates, with the Ito-KMC model.
A positive streamer starts from a Gaussian seed of positive ions next to the upper electrode of a 1.25 cm plane-plane gap, with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The electrons are Ito particles, with the paper's analytic transport coefficients for dry air, and the ions M+ and M- are immobile Ito particles.
The setup is the same as in Exec/Examples/CdrPlasma/Bagheri2018.

* Input script: case1.inputs, case2.inputs and case3.inputs
* Plasma chemistry: case1.json, case2.json and case3.json, corresponding to the ones above.
* Transport table: bagheri2018_coefficients.dat
* make_chemistry.py writes the transport table and the chemistry files.

The three cases are

* case 1: background ionization 1e13 m^-3, no photoionization,
* case 2: background ionization 1e9 m^-3, no photoionization,
* case 3: background ionization 1e9 m^-3, photoionization with Monte Carlo photons and Zheleznyak's absorption function.

The electrodes are the domain boundaries, as in the paper.

Unlike the paper, the chemistry files add a neutral Gaussian seed of electron-ion pairs at the ion seed, with peak density 1e14 m^-3.
It leaves the space charge unchanged and starts the avalanches near the axis.
In axisymmetric coordinates each computational particle is a ring, and without the pairs the few background particles near the ion seed lie off the axis, so that the avalanches start as rings around it.

# Compilation

To compile:

```make -s -j<num_proc> OPT=HIGH DEBUG=FALSE MPI=TRUE DIM=RZ```

# Running the example

To run with MPI:

```mpirun -np <num_proc> main2d.*.RZ.ex case1.inputs```

# Output

The program writes the time, the streamer length L, the largest field E_max, the number of electrons, and the total charge to `case#.dat`, as in the paper's figures.
Plot files are written to the plt folder.
