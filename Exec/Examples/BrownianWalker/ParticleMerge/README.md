## Exec/Examples/BrownianWalker/ParticleMerge

This example measures what the super-particle merging of `ItoSolver` does to a particle population that is already
correct, so that every deviation it reports is caused by the merge.

It is a `BrownianWalkerStepper` application, so it runs real time steps through the full machinery: transport, remap,
deposit, regrid, merge. `ParticleMergeStepper` seeds `new_particles_per_cell` fresh unit-weight particles per cell
before every advance, on top of whatever survived the previous merge, and the base stepper then transports the union
and merges it back down to `particles_per_cell` of the `ItoSolver`. Repeating this exposes errors that compound, which
is the failure mode that matters for an operator that is applied once per step for thousands of steps.

The cases set `stepper.diffusion` to `false`, so the only motion is the advective field. With
`stepper.velocity_field` set to `constant` the population translates rigidly, which leaves it uniform and keeps the
merge the only thing acting on its shape. There is no geometry and no chemistry.

The grid has two or three levels. `ParticleMergeTagger` refines a fixed slab, bounded in one direction and spanning the
domain in the others, so the coarse-fine boundary is a flat plane at a position the user chooses. Because the refined
region does not depend on the solution it does not move, and the same geometry is seen on every round. This matters
because the sub-cell artifacts of a merge are locked to the local cell width: the levels alias on lattices whose
periods differ by the refinement ratio, and they meet at that plane. The report is broken out per level so that the
levels can be compared directly.

### What it reports, per level

- **Sub-cell position distribution.** Histograms of the position within the owning cell, plus the Fourier amplitudes
  `|Z_k| = |<exp(2*pi*i*k*u)>|` for `k = 1..8`. A correct merge leaves these at the shot floor (`~1/sqrt(N)`). A merge
  that places each group at its centroid drives the particles onto a sub-cell lattice, which shows up as a large
  `|Z_k|` at `k = ppc^(1/D)`.
- **Sub-cell spread.** `E[(u-0.5)^2]`, which is `1/12 = 0.0833333` for a uniform distribution. Centroid placement
  contracts it.
- **Per-cell density.** The per-cell weight before and after the merge. A merge that leaves the density alone
  reproduces it exactly; one that moves weight across cell faces does not, and the error compounds over rounds.
- **Block frequency.** Mean density against the phase of the cell within its patch. A merge that treats
  patch-boundary cells differently from interior cells shows up here and nowhere else, which matters because that
  error moves when the decomposition does.
- **Weight distribution.** `N_eff = (sum w)^2 / (sum w^2)` per cell, the share of the heaviest particle in its cell,
  and the weight range. `N_eff` equal to the target means that the mass of the cell is spread evenly over its
  particles.
- Total weight, population, and particles per cell.

Cells covered by a finer level are excluded from both the seeding and the statistics: they hold no particles, because a
particle lives on the finest level that covers it, so counting them would report empty cells that are not empty. Note
that the density ratio spans transport *and* merge (advection moves particles between cells too), while the sub-cell,
weight-spread and block-frequency numbers describe the post-merge population directly.

### Case files

* `example2d.json`: 2D case, with a refined slab normal to y. It writes the particles but not the statistics.
* `example3d.json`: 3D case, with a refined slab normal to y. It writes the statistics but not the particles.

### Running

The stepper and tagger are defined in this directory, so the example has its own program. Compile and run it with

```
make -j8 DIM=2
mpirun -np 8 ./main2d.<config>.ex example2d.json
```

and likewise with `DIM=3` and `example3d.json`.

`stepper.print_stats = true` writes the per-level report to `pout.0` on every step. `stepper.plot_particles = true`
writes the particles on every plot step to `particles/<solver name>/<solver name>.step*.<dim>d.h5part`, which can be
opened directly in a particle viewer; the sub-cell lattice is visible by eye. These files can be large.

Change `merge_method` in the `"*"` block of `stepper.ito` to compare the merge algorithms. The most instructive
contrasts:

- `kd_cell` with `kd_placement` set to `centroid`, `sample` and `random` in turn: the same partition, differing only
  in where the particle of each leaf is put.
- `kd_partition` set to `weight` and `count`: the same placement, differing only in how a node is divided. Watch
  `N_eff`.
- `kd_cell` against `kd_patch` and `kd_amr`: the same two axes over a wider scope. Their leaves are not confined to one
  cell, so they can merge across a cell face; watch the per-cell density instead.
- `stepper.tagger.ref_boxes`: move or resize the refined slab, or make the list empty to run on a single level.

### Options

`ParticleMergeStepper` derives from `BrownianWalkerStepper` and reads the options of the base class from the `stepper`
block, together with the two it adds: `new_particles_per_cell` and `print_stats`. The tagger reads `stepper.tagger`.
