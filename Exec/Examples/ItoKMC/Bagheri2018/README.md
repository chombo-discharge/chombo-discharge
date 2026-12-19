## Exec/Examples/ItoKMC/Bagheri2018

This example runs the positive-streamer comparison of

B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
Plasma Sources Sci. Technol. 27 095002 (2018),

in axisymmetric coordinates, with the Ito-KMC model.
A positive streamer starts from a Gaussian seed of positive ions next to the upper electrode of a 1.25 cm plane-plane gap, with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The electrons are Ito particles, with the paper's analytic transport coefficients for dry air, and the ions M+ and M- are immobile CDR species.
The setup is the same as in Exec/Examples/CdrPlasma/Bagheri2018.

* Input script: case3.json
* Plasma chemistry: chemistry3.json
* Transport table: bagheri2018_coefficients.dat
* make_chemistry.py writes the transport table and the chemistry file.

Only the paper's case 3 is included: background ionization 1e9 m^-3, and photoionization with Monte Carlo photons and Zheleznyak's absorption function.
Cases 1 and 2 have no photoionization, and the streamer then grows from the electrons that are already ahead of the head.
In axisymmetric coordinates each computational particle is a ring, and the cells next to the axis hold so little volume that they hold few computational particles.
Without photoionization these cells are starved of particles, the largest field moves off the axis, and the streamer branches into a ring that stalls.
In case 3 photoionization keeps supplying electrons on the axis ahead of the head, and the streamer stays on the axis.

The electrodes are the domain boundaries, as in the paper.
`ComputationalGeometry.file = rod.ebg` adds a rod electrode, 1 mm across, that reaches from the upper electrode down to one radius (0.5 mm) above the centre of the seed.

Unlike the paper, the chemistry file adds a neutral Gaussian seed of electron-ion pairs at the ion seed, with peak density 1e14 m^-3.
It leaves the space charge unchanged and starts the avalanches near the axis.
In axisymmetric coordinates each computational particle is a ring, and without the pairs the few background particles near the ion seed lie off the axis, so that the avalanches start as rings around it.

# Compilation

To compile:

```make -s -j<num_proc> OPT=HIGH DEBUG=FALSE MPI=TRUE DIM=RZ```

# Running the example

To run with MPI:

```mpirun -np <num_proc> main2d.*.RZ.ex case3.json```

# Output

The program writes the time, the streamer length L, the largest field E_max, the number of electrons, and the total charge to `case3.dat`, as in the paper's figures.
Plot files are written to the plt folder.
