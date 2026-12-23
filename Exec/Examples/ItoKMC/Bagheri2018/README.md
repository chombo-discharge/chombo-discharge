## Exec/Examples/ItoKMC/Bagheri2018

This example runs the positive-streamer comparison of

B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
Plasma Sources Sci. Technol. 27 095002 (2018),

in axisymmetric coordinates, with the Ito-KMC model.
A positive streamer starts from a Gaussian seed of positive ions next to the upper electrode of a 1.25 cm plane-plane
gap, with 15 kV/cm across the gap, and propagates towards the grounded lower electrode.
The electrons are Ito particles, with the analytic transport coefficients of the paper for dry air, and the ions M_plus and
M_minus are immobile CDR species.
The setup is the same as in `Exec/Examples/CdrPlasma/Bagheri2018`.

Case files:

* `case3.json`: the case 3 of the paper.

Data files:

* `chemistry3.json`: the plasma chemistry, read through `stepper.physics.chemistry_file`.
* `bagheri2018_coefficients.dat`: the transport table that the chemistry file reads.
* `make_chemistry.py`: writes the transport table and the chemistry file.
* `rod.ebg`: an optional rod electrode, 1 mm across, that reaches from the upper electrode down to one radius
  (0.5 mm) above the centre of the seed.

Only case 3 of the paper is included: background ionization 1e9 m^-3, and photoionization with Monte Carlo photons and
the absorption function of Zheleznyak.
Cases 1 and 2 have no photoionization, and the streamer then grows from the electrons that are already ahead of the
head.
In axisymmetric coordinates each computational particle is a ring, and the cells next to the axis have so little volume
that they hold few computational particles.
Without photoionization these cells are starved of particles, the largest field moves off the axis, and the streamer
branches into a ring that stalls.
In case 3 photoionization keeps supplying electrons on the axis ahead of the head, and the streamer stays on the axis.

The electrodes are the domain boundaries, as in the paper. To add the rod electrode, run with `geometry.file=rod.ebg`.

Unlike the paper, the chemistry file adds a neutral Gaussian seed of electron-ion pairs at the ion seed, with peak
density 1e14 m^-3.
It leaves the space charge unchanged and starts the avalanches near the axis.
Without the pairs, the few background particles near the ion seed lie off the axis, so that the avalanches start as
rings around it.

## Compiling

The example has its own program, which adds a time stepper that writes the report below and applies the voltage
`app.voltage` of the case file. Compile it in axisymmetric coordinates:

```
make -j8 DIM=RZ
```

## Running

```
mpirun -np 8 ./main2d.<config>.RZ.ex case3.json
```

## Output

The program writes the time, the streamer length L, the largest field E_max, the number of electrons, and the total
charge to `case3.dat` every `app.report_interval`, as in the figures of the paper.
Plot files are written to the `plt` folder.
