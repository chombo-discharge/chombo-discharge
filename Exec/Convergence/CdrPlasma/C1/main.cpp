/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Spatial convergence test for CdrPlasma on a uniform grid.
 * @author Robert Marskar
 */

// Std includes
#include <array>
#include <cmath>

// Our includes
#include <CD_Driver.H>
#include <CD_ParallelOps.H>
#include <CD_FieldSolverFactory.H>
#include <CD_FieldSolverGMG.H>
#include <CD_CdrLayoutImplem.H>
#include <CD_CdrGodunov.H>
#include <CD_RtLayoutImplem.H>
#include <CD_EddingtonSP1.H>
#include <CD_CdrPlasmaJSON.H>
#include <CD_ComputationalGeometry.H>
#include <CD_CdrPlasmaGodunovStepper.H>
#include <CD_CdrPlasmaStreamerTagger.H>

using namespace ChomboDischarge;
using namespace Physics::CdrPlasma;

// This program runs convergence testing on a uniform grid for an CdrPlasma problem. When there
// are two solutions available (coarse and fine solutions), we can coarsen the fine-grid solution
// and compute the coarse-grid error as
//
//    e = coarsen(phi_fine) - phi_coar
//
// We then compute the various error norms.

/**
 * @brief The sums of kappa*phi and of kappa over the VoFs of each cell of the coarsest level.
 * @details Component 0 holds the sum of kappa*phi and component 1 the sum of kappa. Covered cells hold zero in both.
 * The sums depend only on the grids, so they can be compared with those of a run with other grids and another
 * geometry build.
 * @param[in] a_amr Mesh.
 * @param[in] a_phi Solution.
 * @return The sums on the coarsest grids.
 */
static RefCountedPtr<LevelData<FArrayBox>>
cellSums(const AmrMesh& a_amr, const EBAMRCellData& a_phi)
{
  const DisjointBoxLayout& dbl   = a_amr.getGrids(a_phi.getRealm())[0];
  const EBISLayout&        ebisl = a_amr.getEBISLayout(a_phi.getRealm(), phase::gas)[0];

  auto sums = RefCountedPtr<LevelData<FArrayBox>>(new LevelData<FArrayBox>(dbl, 2, IntVect::Zero));

  const DataIterator& dit  = dbl.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const EBISBox&   ebisbox = ebisl[din];
    const EBCellFAB& phi     = (*a_phi[0])[din];
    const IntVectSet cells(dbl[din]);
    FArrayBox&       sum = (*sums)[din];

    sum.setVal(0.0);

    for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
      const VolIndex& vof   = vofit();
      const Real      kappa = ebisbox.volFrac(vof);

      sum(vof.gridIndex(), 0) += kappa * phi(vof, 0);
      sum(vof.gridIndex(), 1) += kappa;
    }
  }

  return sums;
}

/**
 * @brief Max, L1 and L2 norms of e = coarsen(phi_fine) - phi_coar on the coarser grid.
 * @details The finer sums are copied onto the refined coarser grids. In each coarser cell, coarsen(phi_fine) is the
 * sum of kappa*phi over its finer cells divided by the sum of kappa, and phi_coar is the coarser sum of kappa*phi
 * divided by the coarser kappa. Cells that are covered on either grid are skipped. L1 and L2 are weighted by the
 * coarser volumes kappa*dx^D.
 * @param[in] a_coar   Sums of the coarser solution, see cellSums.
 * @param[in] a_fine   Sums of the finer solution, see cellSums.
 * @param[in] a_coarDx Grid spacing of the coarser grid.
 * @param[in] a_refRat Refinement ratio between the two grids.
 * @return The max, L1 and L2 norms.
 */
static std::array<Real, 3>
errorNorms(const LevelData<FArrayBox>& a_coar,
           const LevelData<FArrayBox>& a_fine,
           const RealVect&             a_coarDx,
           const int                   a_refRat)
{
  const DisjointBoxLayout& coarDBL = a_coar.disjointBoxLayout();

  DisjointBoxLayout refinedDBL;
  refine(refinedDBL, coarDBL, a_refRat);

  LevelData<FArrayBox> fine(refinedDBL, 2, IntVect::Zero);
  a_fine.copyTo(fine);

  const Real dV = a_coarDx.product();

  Real Linf = 0.0;
  Real L1   = 0.0;
  Real L2   = 0.0;

  const DataIterator& dit  = coarDBL.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(max : Linf) reduction(+ : L1, L2)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const FArrayBox& coarSum = a_coar[din];
    const FArrayBox& fineSum = fine[din];

    for (BoxIterator bit(coarDBL[din]); bit.ok(); ++bit) {
      const IntVect iv = bit();

      Real fineKappaPhi = 0.0;
      Real fineKappa    = 0.0;

      for (BoxIterator fit(refine(Box(iv, iv), a_refRat)); fit.ok(); ++fit) {
        fineKappaPhi += fineSum(fit(), 0);
        fineKappa += fineSum(fit(), 1);
      }

      const Real coarKappa = coarSum(iv, 1);

      if (fineKappa > 0.0 && coarKappa > 0.0) {
        const Real e = std::abs(fineKappaPhi / fineKappa - coarSum(iv, 0) / coarKappa);

        Linf = std::max(Linf, e);
        L1 += coarKappa * e * dV;
        L2 += coarKappa * e * e * dV;
      }
    }
  }

  return std::array<Real, 3>{ParallelOps::max(Linf), ParallelOps::sum(L1), std::sqrt(ParallelOps::sum(L2))};
}

int
main(int argc, char* argv[])
{

  ChomboDischarge::initialize(argc, argv);

  // These are the grid resolutions that we run this program for. For the 32^2 grid the "exact solution" is the
  // coarsened solution of the 64^2 grid etc.
  constexpr int refRat = 2;

  std::vector<IntVect> nCells{32 * IntVect::Unit,
                              64 * IntVect::Unit,
                              128 * IntVect::Unit,
                              256 * IntVect::Unit,
                              512 * IntVect::Unit};

  // Cell sums of the solution on the coarser grid, and its grid spacing.
  RefCountedPtr<LevelData<FArrayBox>> coarSums;
  RealVect                            coarDx = RealVect::Zero;

  // Storage for max, L1, and L2 solution error norms.
  std::vector<std::array<Real, 3>> norms;

  for (const auto& cells : nCells) {

    // Set geometry and AMR
    RefCountedPtr<ComputationalGeometry> compgeom = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
    RefCountedPtr<AmrMesh>               amr      = RefCountedPtr<AmrMesh>(new AmrMesh());

    // Set up physics
    RefCountedPtr<CdrPlasmaPhysics> physics     = RefCountedPtr<CdrPlasmaPhysics>(new CdrPlasmaJSON());
    RefCountedPtr<CdrPlasmaStepper> timestepper = RefCountedPtr<CdrPlasmaStepper>(new CdrPlasmaGodunovStepper(physics));
    RefCountedPtr<CellTagger>       tagger      = RefCountedPtr<CellTagger>(
      new CdrPlasmaStreamerTagger(physics, timestepper, amr, compgeom));

    // Create solver factories
    auto poi_fact = new FieldSolverFactory<FieldSolverGMG>();
    auto cdr_fact = new CdrFactory<CdrSolver, CdrGodunov>();
    auto rte_fact = new RtFactory<RtSolver, EddingtonSP1>();

    // Instantiate solvers
    auto poi = poi_fact->newSolver();
    auto cdr = cdr_fact->newLayout(physics->getCdrSpecies());
    auto rte = rte_fact->newLayout(physics->getRtSpecies());

    // Send solvers to TimeStepper
    timestepper->setFieldSolver(poi);
    timestepper->setCdrSolvers(cdr);
    timestepper->setRadiativeTransferSolvers(rte);

    // Run the various cases
    amr->setCoarsestGrid(cells);
    amr->buildDomains();

    // Set up the Driver and run it
    RefCountedPtr<Driver> engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));
    engine->setupAndRun();

    // A check of the case stops after the first run.
    if (dischargeCheckOnly) {
      break;
    }

    // Compute the solution errors if there is a coarser solution available, then let this solution be the coarser one.
    const RefCountedPtr<LevelData<FArrayBox>> sums = cellSums(*amr, *cdr->getPhis()[0]);

    if (!coarSums.isNull()) {
      norms.emplace_back(errorNorms(*coarSums, *sums, coarDx, refRat));
    }

    coarSums = sums;
    coarDx   = amr->getDx()[0];

    // Clean up memory
    delete poi_fact;
    delete cdr_fact;
    delete rte_fact;
  }

  // Print the solution errors
#ifdef CH_MPI
  if (procID() == 0) {
#endif
    // clang-format off
    std::cout << "# cells\t" << "Linf error\t" << "L1 error\t" << "L2 error\n";

    for (int i = 0; i < norms.size(); i++) {
      std::cout << nCells[i][0] << "\t"
		<< std::get<0>(norms[i]) << "\t"
		<< std::get<1>(norms[i]) << "\t"
                << std::get<2>(norms[i]) << "\n";
    }
    // clang-format on
#ifdef CH_MPI
  }
#endif

  ChomboDischarge::finalize();
}
