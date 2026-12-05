/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGradient.cpp
 * @brief  Implementation of CD_EBGradient.H
 * @author Robert Marskar
 */

// Chombo includes
#include <ParmParse.H>
#include <EBArith.H>
#include <EBCellFactory.H>
#include <BaseIVFactory.H>
#include <NeighborIterator.H>
#include <CH_Timer.H>

// Our includes
#include <CD_Timer.H>
#include <CD_EBGradient.H>
#include <CD_ParallelOps.H>
#include <CD_LeastSquares.H>
#include <CD_VofUtils.H>
#include <CD_LoadBalancing.H>
#include <CD_BoxLoops.H>
#include <CD_NamespaceHeader.H>

constexpr int EBGradient::m_comp;
constexpr int EBGradient::m_nComp;

EBGradient::EBGradient(const EBLevelGrid&                             a_eblg,
                       const EBLevelGrid&                             a_eblgFine,
                       const EBLevelGrid&                             a_eblgFiCo,
                       const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fiCoFineCells,
                       const bool                                     a_hasFine,
                       const RealVect&                                a_dx,
                       const int                                      a_refRat,
                       const int                                      a_order,
                       const int                                      a_weighting,
                       const IntVect                                  a_ghostVector) noexcept
{
  CH_TIME("EBGradient::EBGradient");

  this->define(a_eblg,
               a_eblgFine,
               a_eblgFiCo,
               a_fiCoFineCells,
               a_hasFine,
               a_dx,
               a_refRat,
               a_order,
               a_weighting,
               a_ghostVector);
}

void
EBGradient::define(const EBLevelGrid&                             a_eblg,
                   const EBLevelGrid&                             a_eblgFine,
                   const EBLevelGrid&                             a_eblgFiCo,
                   const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fiCoFineCells,
                   const bool                                     a_hasFine,
                   const RealVect&                                a_dx,
                   const int                                      a_refRat,
                   const int                                      a_order,
                   const int                                      a_weighting,
                   const IntVect                                  a_ghostVector) noexcept
{
  CH_TIME("EBGradient::define");

  CH_assert(a_order > 0);
  CH_assert(a_weighting >= 0);

  m_eblg          = a_eblg;
  m_eblgFine      = a_eblgFine;
  m_eblgFiCo      = a_eblgFiCo;
  m_fiCoFineCells = a_fiCoFineCells;
  m_dataLocation  = Location::Cell::Center;
  m_dx            = a_dx;
  m_refRat        = a_refRat;
  m_order         = a_order;
  m_weighting     = a_weighting;
  m_ghostVector   = a_ghostVector;
  m_hasFine       = a_hasFine;
  m_hasEBCF       = false;

  // Second order one-sided differences reach two cells away, which must exist both in the data and in the EBISBox.
  m_stencilWidth = (m_ghostVector.min() >= 2 && m_eblg.getEBISL().getGhost() >= 2) ? 2 : 1;

  // The two-level stencils refine coarse cells up to the stencil width outside the coarse box, which the copied
  // layout must hold.
  CH_assert(!m_hasFine || m_eblgFiCo.getGhost() >= m_refRat * m_stencilWidth);

  if (m_hasFine) {
    m_dxFine = m_dx / m_refRat;
  }
  else {
    m_dxFine = RealVect::Unit;
  }

  // Define the level stencils. These are regular finite-difference stencils.
  this->defineLevelStencils();

  bool      makeEBCF = true;
  ParmParse pp("EBGradient");
  pp.query("ebcf", makeEBCF);

  // If there's finer level there might also be an EBCF crossing. Those can be tricky to deal with because
  // the stencil on this level (i.e., the coarse level) might reach underneath the finer level and obtain bogus data.
  // This loop defines a few masks for figuring out which cells lie on the CF region, and which cells can't be used
  // for finite differencing. Once those masks have been defined, we iterate through them and see if there are cells
  // where we can't find good stencils. If we do find such cells, we trigger m_hasEBCF which will define
  // a new set of grids where we run a least squares procedure. THOSE stencils are "dual-level" stencils
  // that ONLY reach into valid regions (i.e., not covered by a finer grid level).
  if (m_hasFine && makeEBCF) {

    // Masks with transient lifetimes.
    LevelData<FArrayBox> coarMaskCF;
    LevelData<FArrayBox> coarMaskInvalid;

    // Define masks on the input grids.
    this->defineMasks(coarMaskCF, coarMaskInvalid);

    // Define iterators for the input grid AND define the simplified buffer grids.
    this->defineIteratorsEBCF(coarMaskCF, coarMaskInvalid);

    if (m_hasEBCF) {
      this->defineStencilsEBCF(coarMaskInvalid);
    }

    this->defineBuffers();
  }

  // Define optimized stencils.
  this->makeAggStencils();

  m_isDefined = true;
}

EBGradient::~EBGradient() noexcept
{
  CH_TIME("EBGradient::~EBGradient");
}

void
EBGradient::computeLevelGradient(LevelData<EBCellFAB>& a_gradient, const LevelData<EBCellFAB>& a_phi) const noexcept
{
  CH_TIMERS("EBGradient::computeLevelGradient");
  CH_TIMER("EBGradient::computeLevelGradient::regular_cells", t1);
  CH_TIMER("EBGradient::computeLevelGradient::irregular_cells", t2);
  CH_TIMER("EBGradient::computeLevelGradient::set_covered_cells", t3);

  CH_assert(m_isDefined);
  CH_assert(a_gradient.nComp() == SpaceDim);
  CH_assert(a_phi.nComp() == 1);
  CH_assert(a_phi.ghostVect() == m_ghostVector);
  CH_assert(a_gradient.ghostVect() == m_ghostVector);

  // TLDR: This routine computes the level gradient, i.e. using finite difference stencils isolated to this level.
  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const int                nbox  = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       grad    = a_gradient[din];
    const EBCellFAB& phi     = a_phi[din];
    const EBISBox&   ebisBox = ebisl[din];

    if (!ebisBox.isAllCovered()) {

      // Regular kernel -- this is the kernel used in regular cells. It just uses 2nd order centered differencing
      // for the first derivative.
      BaseFab<Real>&       gradFAB = grad.getSingleValuedFAB();
      const BaseFab<Real>& phiFAB  = phi.getSingleValuedFAB();
      const RealVect       idx     = 1. / (2.0 * m_dx);

      auto regularKernel = [&](const IntVect& iv) -> void {
        for (int dir = 0; dir < SpaceDim; dir++) {
          gradFAB(iv, dir) = idx[dir] * (phiFAB(iv + BASISV(dir), m_comp) - phiFAB(iv - BASISV(dir), m_comp));
        }
      };

      // Now apply the kernels using our nifty BoxLoops.
      CH_START(t1);
      BoxLoops::loop<D_DECL(1, 1, 1)>(dbl[din], regularKernel);
      CH_STOP(t1);

      // Irregular cells done using AggStencil. Which is faster.
      CH_START(t2);
      for (int dir = 0; dir < SpaceDim; dir++) {
        EBCellFAB alias(Interval(dir, dir), grad);
        m_aggLevelStencils[dir][din]->apply(alias, phi, 0, 0, 1, false);
      }
      CH_STOP(t2);
    }

    // Covered data is always bogus.
    CH_START(t3);
    for (int dir = 0; dir < SpaceDim; dir++) {
      a_gradient[din].setCoveredCellVal(0.0, dir);
    }
    CH_STOP(t3);
  }
}

void
EBGradient::computeNormalDerivative(LevelData<EBFluxFAB>& a_gradient, const LevelData<EBCellFAB>& a_phi) const noexcept
{
  CH_TIMERS("EBGradient::computeNormalDerivative");
  CH_TIMER("EBGradient::computeNormalDerivative::regular_faces", t1);
  CH_TIMER("EBGradient::computeNormalDerivative::irregular_faces", t2);

  CH_assert(a_gradient.nComp() == SpaceDim);
  CH_assert(a_phi.nComp() == 1);

  // TLDR: This routine computes the level gradient, i.e. using finite difference stencils isolated to this level. It
  // only does this for interior faces, and it only computes the component of the gradient that is normal to the face.
  const DisjointBoxLayout& dbl    = m_eblg.getDBL();
  const DataIterator&      dit    = dbl.dataIterator();
  const EBISLayout&        ebisl  = m_eblg.getEBISL();
  const ProblemDomain&     domain = m_eblg.getDomain();
  const RealVect           idx    = 1. / m_dx; // Needed for the kernels.
  const int                nbox   = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box        cellBox = dbl[din];
    const EBCellFAB& phi     = a_phi[din];
    const EBISBox&   ebisBox = ebisl[din];
    const EBGraph&   ebgraph = ebisBox.getEBGraph();

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB&           grad        = a_gradient[din][dir];
      BaseFab<Real>&       regGradient = grad.getSingleValuedFAB();
      const BaseFab<Real>& regPhi      = phi.getSingleValuedFAB();

      // Get all cells that do abut the domain edge.
      Box interiorCells = cellBox;
      interiorCells.grow(dir, 1);
      interiorCells &= domain;
      interiorCells.grow(dir, -1);

      // Turn the interiorCells Box to a face-centered box in the dir-direction. When we do this we get all faces that
      // are oriented along the direction dir, but which are not boundary faces. Also fetch the pre-built multi-cut face
      // iterator for this direction.
      const Box     interiorFaces = surroundingNodes(interiorCells, dir);
      FaceIterator& faceit        = m_multiCutFaceIter[din][dir];

      // C++ kernel for regular grid faces. Note that we iterate over the IntVects in the face-centered boxes, so
      // the cell on the high side of the face has index iv and on the low side it has index iv - shift.
      const IntVect shift = BASISV(dir);

      auto regularFaceDerivative = [&](const IntVect& iv) -> void {
        regGradient(iv, dir) = idx[dir] * (regPhi(iv, m_comp) - regPhi(iv - shift, m_comp));
      };

      // Cut-cell version of the above.
      auto irregularFaceDerivative = [&](const FaceIndex& face) -> void {
        const VolIndex& vofHi = face.getVoF(Side::Hi);
        const VolIndex& vofLo = face.getVoF(Side::Lo);

        grad(face, dir) = idx[dir] * (phi(vofHi, m_comp) - phi(vofLo, m_comp));
      };

      // Launch our C++ kernels.
      CH_START(t1);
      BoxLoops::loop<D_DECL(1, 1, 1)>(interiorFaces, regularFaceDerivative);
      CH_STOP(t1);
      CH_START(t2);
      BoxLoops::loop(faceit, irregularFaceDerivative);
      CH_STOP(t2);
    }
  }
}

void
EBGradient::computeAMRGradient(LevelData<EBCellFAB>&       a_gradient,
                               const LevelData<EBCellFAB>& a_phi,
                               const LevelData<EBCellFAB>& a_phiFine) const noexcept
{
  CH_TIMERS("EBGradient::computeAMRGradient");
  CH_TIMER("EBGradient::computeAMRGradient::ebcf_calculate", t1);

  CH_assert(m_isDefined);
  CH_assert(a_gradient.nComp() == SpaceDim);
  CH_assert(a_phi.nComp() == 1);
  CH_assert(a_phiFine.nComp() == 1);

  // TLDR: This routine computes the two-level gradient. It first computes the level gradient and then iterates through
  //       all cells that require a "two-level" view of the gradient.
  this->computeLevelGradient(a_gradient, a_phi);

  // Do corrections near the EBCF.
  if (m_hasFine && m_hasEBCF) {
    const DisjointBoxLayout& dbl   = m_eblg.getDBL();
    const EBISLayout&        ebisl = m_eblg.getEBISL();

    const DataIterator dit = dbl.dataIterator();

    // The copier writes the same cells of the buffer on every call; the others keep the value they were defined with.
    LevelData<EBCellFAB>& phiFiCo = m_phiFiCo;

    a_phiFine.copyTo(phiFiCo, m_copier);

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB&       gradient = a_gradient[din];
      const EBCellFAB& phi      = a_phi[din];
      const EBCellFAB& phiFine  = phiFiCo[din];

      const BaseIVFAB<VoFStencil>& stencilsCoar = m_ebcfStencilsCoar[din];
      const BaseIVFAB<VoFStencil>& stencilsFine = m_ebcfStencilsFine[din];

      auto kernel = [&](const VolIndex& vof) -> void {
        const VoFStencil& stencilCoar = stencilsCoar(vof, m_comp);
        const VoFStencil& stencilFine = stencilsFine(vof, m_comp);

        for (int dir = 0; dir < SpaceDim; dir++) {
          gradient(vof, dir) = 0.0;
        }

        for (int i = 0; i < stencilCoar.size(); i++) {
          const VolIndex& coarVoF    = stencilCoar.vof(i);
          const Real&     coarWeight = stencilCoar.weight(i);
          const int&      coarVar    = stencilCoar.variable(i);

          gradient(vof, coarVar) += coarWeight * phi(coarVoF, m_comp);
        }

        for (int i = 0; i < stencilFine.size(); i++) {
          const VolIndex& fineVoF    = stencilFine.vof(i);
          const Real&     fineWeight = stencilFine.weight(i);
          const int&      fineVar    = stencilFine.variable(i);

          gradient(vof, fineVar) += fineWeight * phiFine(fineVoF, m_comp);
        }
      };

      CH_START(t1);
      BoxLoops::loop(m_ebcfIterator[din], kernel);
      CH_STOP(t1);
    }
  }
}

void
EBGradient::defineLevelStencils() noexcept
{
  CH_TIMERS("EBGradient::defineLevelStencils");
  CH_TIMER("EBGradient::defineLevelStencils::define_dbl", t1);
  CH_TIMER("EBGradient::defineLevelStencils::define_bndry_ivs", t2);
  CH_TIMER("EBGradient::defineLevelStencils::define_iterators", t3);
  CH_TIMER("EBGradient::defineLevelStencils::irreg_loop", t4);

  // clang-format off
  // TLDR: This just defines finite-difference stencils on this level. We need explicit stencils at the domain boundary AND at
  //       the EB. There are other cases, too, but those are handled by defineStencilsEBCF.
  // clang-format on
  CH_START(t1);
  const DisjointBoxLayout& dbl    = m_eblg.getDBL();
  const DataIterator&      dit    = dbl.dataIterator();
  const EBISLayout&        ebisl  = m_eblg.getEBISL();
  const ProblemDomain&     domain = m_eblg.getDomain();

  m_levelStencils.define(dbl);
  m_levelIterator.define(dbl);
  m_multiCutFaceIter.define(dbl);

  const int nbox = dit.size();
  CH_STOP(t1);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    CH_START(t2);
    const Box&     cellBox = dbl[din];
    const EBISBox& ebisbox = ebisl[din];
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    // Find cells where we need explicit stencils.
    IntVectSet bndryIVS = ebisbox.getIrregIVS(cellBox);
    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const Box outsideBox = adjCellBox(cellBox, dir, sit(), 1);
        if (!(domain.contains(outsideBox))) {
          bndryIVS |= IntVectSet(adjCellBox(cellBox, dir, sit(), -1));
        }
      }
    }
    CH_STOP(t2);

    CH_START(t3);
    VoFIterator&           bndryIterator = m_levelIterator[din];
    BaseIVFAB<VoFStencil>& bndryStencils = m_levelStencils[din];

    bndryIterator.define(bndryIVS, ebgraph);
    bndryStencils.define(bndryIVS, ebgraph, m_nComp);

    const IntVectSet& multiCut = ebisbox.getMultiCells(cellBox);
    for (int dir = 0; dir < SpaceDim; dir++) {
      m_multiCutFaceIter[din][dir].define(multiCut, ebgraph, dir, FaceStop::SurroundingNoBoundary);
    }
    CH_STOP(t3);

    CH_START(t4);
    auto kernel = [&](const VolIndex& vof) -> void {
      this->getFiniteDifferenceStencil(bndryStencils(vof, m_comp), vof, ebisbox, nullptr);
    };

    BoxLoops::loop(bndryIterator, kernel);
    CH_STOP(t4);
  }
}

void
EBGradient::defineMasks(LevelData<FArrayBox>& a_coarMaskCF, LevelData<FArrayBox>& a_coarMaskInvalid) noexcept
{
  CH_TIME("EBGradient::defineMasks");

  CH_assert(m_hasFine);

  // TLDR: This routine defines the masks in a_coarMaskCF and a_coarMaskInvalid. These masks live on the coarse level
  //       and they hold a value of 1 in coarse cells that abut the refinement boundary (a_coarMaskCF) and a value of 1
  //       in cells that are covered by a finer level (a_coarMaskInvalid). These are just constructed by creating some
  //       buffer storage on the (coarsened) fine grid with a value of 1 in the appropriate regions, and then copying
  //       the result to the coarse grid.

  constexpr Real zero   = 0.0;
  constexpr Real one    = 1.0;
  const Interval interv = Interval(m_comp, m_comp);

  // Handle to computational grids.
  const DisjointBoxLayout& dblCoar = m_eblg.getDBL();
  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();

  const ProblemDomain& domainCoar = m_eblg.getDomain();

  // Create some temporary storage. We coarsen the fine grid and create a Level<FArrayBox> object where each
  // Box is grown by the stencil width. We do this because we want to put some data in the ghost cells outside the valid
  // region of the fine level.
  DisjointBoxLayout dblCoFi;
  coarsen(dblCoFi, dblFine, m_refRat);

  const IntVect width = m_stencilWidth * IntVect::Unit;

  LevelData<FArrayBox> coFiMaskCF(dblCoFi, m_nComp, width);
  LevelData<FArrayBox> coFiMaskInvalid(dblCoFi, m_nComp, IntVect::Zero);

  const DataIterator& ditCoFi  = dblCoFi.dataIterator();
  const DataIterator& ditCoar  = dblCoar.dataIterator();
  const int           nboxCoFi = ditCoFi.size();
  const int           nboxCoar = ditCoar.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoFi; mybox++) {
    const DataIndex& din = ditCoFi[mybox];

    FArrayBox& maskCF      = coFiMaskCF[din];
    FArrayBox& maskInvalid = coFiMaskInvalid[din];
    const Box  cellBox     = dblCoFi[din];
    const Box  ghostedBox  = maskCF.box();

    // Set the "coarse-fine" mask. It is set to 1 in cells that are not valid cells. We do this by setting the FArrayBox
    // data to one in the entire patch, and then we iterate through the parts of the patch that overlap with valid grid
    // boxes. That part of the data is set to zero. We end up with a bunch of grid patches which hold a value of 1 in
    // ghost cells that do not overlap with the valid region of the grid.
    maskCF.setVal(one);
    maskCF.setVal(zero, cellBox, m_comp, m_nComp);

    NeighborIterator nit(dblCoFi);
    for (nit.begin(din); nit.ok(); ++nit) {
      const Box overlapBox = dblCoFi[nit()] & ghostedBox;

      if (!overlapBox.isEmpty()) {
        maskCF.setVal(zero, overlapBox, m_comp, m_nComp);
      }
    }

    // Set the invalid cell mask on the coarsened fine grids. We set it to 1 everywhere on the fine grid and 0
    // elsewhere. When we add this to the coarse level we will add 1 into every cell that is covered by a finer level.
    maskInvalid.setVal(one, cellBox, m_comp, m_nComp);
  }

  // Define the input masks. After this, coarMaskCF will have a value of 1 in all cells within the stencil width of the
  // fine level. Likewise, coarMaskInvalid will have a value of 1 in all cells that are covered by a finer level,
  // including the ghost cells that the stencils reach.
  a_coarMaskCF.define(dblCoar, m_nComp, IntVect::Zero); // Does not need ghost cells
  a_coarMaskInvalid.define(dblCoar, m_nComp, width);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoar; mybox++) {
    const DataIndex& din = ditCoar[mybox];

    a_coarMaskCF[din].setVal(zero);
    a_coarMaskInvalid[din].setVal(zero);
  }

  // Need to copy from the buffer masks to this mask.
  Copier copierCF;
  Copier copierInvalid;

  copierCF.ghostDefine(dblCoFi, dblCoar, domainCoar, width);
  copierInvalid.ghostDefine(dblCoFi, dblCoar, domainCoar, IntVect::Zero, width);

  coFiMaskCF.copyTo(interv, a_coarMaskCF, interv, copierCF, LDaddOp<FArrayBox>());
  coFiMaskInvalid.copyTo(interv, a_coarMaskInvalid, interv, copierInvalid, LDaddOp<FArrayBox>());
}

bool
EBGradient::isFiniteDifferenceStencilValid(const IntVect&   a_ivCoar,
                                           const EBISBox&   a_ebisBox,
                                           const FArrayBox& a_invalidRegion) const noexcept
{
  // TLDR: Routine which checks if the level finite difference stencil is "valid" in the sense that it does not reach
  //       into invalid regions. A stencil in a cut-cell may not reach into any coarse-grid cell that lies underneath
  //       the fine grid. A stencil in a regular cell may reach into covered regular cells, whose data is the average
  //       of the fine cells, but not into covered cut-cells, for which there is no consistent way of coarsening.

  constexpr Real zero = 0.0;

  bool validStencil = true;

  const bool isCutCell = a_ebisBox.isIrregular(a_ivCoar);

  // Get all VoFs in the input cell
  Vector<VolIndex> coarVoFs = a_ebisBox.getVoFs(a_ivCoar);

  for (const auto& coarVoF : coarVoFs.stdVector()) {

    // Build the finite difference stencil that the level uses.
    VoFStencil gradSten;
    this->getFiniteDifferenceStencil(gradSten, coarVoF, a_ebisBox, nullptr);

    // Check if the stencil is OK, i.e. that it does not reach into invalid cells.
    for (int i = 0; i < gradSten.size(); i++) {
      const VolIndex& ivof = gradSten.vof(i);
      const IntVect   iv   = ivof.gridIndex();

      const bool isCoveredByFinerCell = a_invalidRegion(iv, m_comp) > zero;
      const bool isIrregularCell      = a_ebisBox.isIrregular(iv);

      if (isCoveredByFinerCell && (isCutCell || isIrregularCell)) {
        validStencil = false;
      }
    }
  }

  return validStencil;
}

void
EBGradient::defineIteratorsEBCF(const LevelData<FArrayBox>& a_coarMaskCF,
                                const LevelData<FArrayBox>& a_coarMaskInvalid) noexcept
{
  CH_TIMERS("EBGradient::defineIteratorsEBCF");
  CH_TIMER("EBGradient::defineIteratorsEBCF::define_ld", t1);
  CH_TIMER("EBGradient::defineIteratorsEBCF::clear_sets", t2);
  CH_TIMER("EBGradient::defineIteratorsEBCF::box_loop", t3);
  CH_TIMER("EBGradient::defineIteratorsEBCF::define_patch", t4);
  CH_TIMER("EBGradient::defineIteratorsEBCF::reduce_ebcf", t5);

  // clang-format off
  // TLDR: This defines which cells need explicit two-level stencils. We move along the refinement boundary on the coarse
  //       level and check if we can use finite-differencing. If not, we flag the cell and the box. We then generate the
  //       buffer grids, which consist of all boxes that contain at least one cell that requires a least squares stencil.
  // clang-format on

  constexpr Real zero = 0.0;

  CH_START(t1);
  const DisjointBoxLayout& dbl     = m_eblg.getDBL();
  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();

  const EBISLayout& ebisl     = m_eblg.getEBISL();
  const EBISLayout& ebislFine = m_eblgFine.getEBISL();

  const DataIterator& dit  = dbl.dataIterator();
  const int           nbox = dit.size();

  // Define iterators and stencils for EBCF
  m_ebcfIterator.define(dbl);
  m_ebcfStencilsCoar.define(dbl);
  m_ebcfStencilsFine.define(dbl);

  LayoutData<IntVectSet> sets(dbl);

  int localHasEBCF = 0;
  CH_STOP(t1);

#pragma omp parallel for schedule(runtime) reduction(+ : localHasEBCF)
  for (int mybox = 0; mybox < nbox; mybox++) {
    CH_START(t2);
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisBox = ebisl[din];
    const EBGraph& ebgraph = ebisBox.getEBGraph();

    const bool isAllRegular = ebisBox.isAllRegular();
    const bool isAllCovered = ebisBox.isAllCovered();
    const bool isIrregular  = !isAllRegular && !isAllCovered;

    const FArrayBox& coarseFineRegion = a_coarMaskCF[din];
    const FArrayBox& invalidRegion    = a_coarMaskInvalid[din];

    // Determine cells where we need to drop order.
    IntVectSet& ebcfIVS = sets[din];
    ebcfIVS.makeEmpty();
    CH_STOP(t2);

    CH_START(t3);
    if (isIrregular) {

      // Iterate through the coarse-fine region and check if the finite difference stencil reaches into a cut-cell.
      // Cells covered by the finer level are skipped: the coarse-fine mask is built from the neighbor lists of the
      // fine grid, which need not include every box within the stencil width of the coarsened grid.
      // Not auto-vectorizable: this is a one-time setup loop with a data-dependent branch, an
      // out-of-line stencil-validity query, and IntVectSet insertion.
      auto kernel = [&](const IntVect& ivCoar) -> void {
        if (coarseFineRegion(ivCoar, m_comp) > zero && invalidRegion(ivCoar, m_comp) == zero) {
          const bool hasStencil = this->isFiniteDifferenceStencilValid(ivCoar, ebisBox, invalidRegion);

          // Ok, found a stencil that won't work.
          if (!hasStencil) {
            ebcfIVS |= ivCoar;

            localHasEBCF = 1;
          }
        }
      };

      // Launch kernel.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, kernel);
    }
    CH_STOP(t3);

    // Define the iterator.
    CH_START(t4);
    m_ebcfIterator[din].define(ebcfIVS, ebgraph);
    m_ebcfStencilsCoar[din].define(ebcfIVS, ebgraph, m_nComp);
    m_ebcfStencilsFine[din].define(ebcfIVS, ebgraph, m_nComp);
    CH_STOP(t4);
  }

  // All ranks bware: An EBCF situation has gotten out of hand.
  CH_START(t5);
  m_hasEBCF = ParallelOps::sum(localHasEBCF) > 0;
  CH_STOP(t5);
}

void
EBGradient::defineStencilsEBCF(const LevelData<FArrayBox>& a_coarMaskInvalid) noexcept
{
  CH_TIMERS("EBGradient::defineStencilsEBCF");
  CH_TIMER("EBGradient::defineStencilsEBCF::build_mask", t2);
  CH_TIMER("EBGradient::defineStencilsEBCF::compute_stencils", t3);

  CH_assert(m_hasFine);
  CH_assert(m_hasEBCF);
  CH_assert(a_coarMaskInvalid.ghostVect() == m_stencilWidth * IntVect::Unit);

  // TLDR: This code iterates through the cells whose level stencils reach into invalid cells, and defines new stencils
  //       for them. If a finite difference stencil that only uses valid cells is as accurate as the level stencil, we
  //       use that. Otherwise we use a two-level least squares stencil. The input mask is used to determine which cells
  //       we can use on the fine/coarse levels.

  const DisjointBoxLayout& dbl     = m_eblg.getDBL();
  const DisjointBoxLayout& dblFine = m_eblgFiCo.getDBL();

  const EBISLayout& ebisl     = m_eblg.getEBISL();
  const EBISLayout& ebislFine = m_eblgFiCo.getEBISL();

  const ProblemDomain& domain = m_eblg.getDomain();

  const DataIterator& dit  = dbl.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box cellBox      = dbl[din];
    const Box grownBox     = grow(cellBox, m_stencilWidth) & domain;
    const Box grownBoxFine = refine(grownBox, m_refRat);

    const EBISBox& ebisBox = ebisl[din];

    const FArrayBox& coarMaskInvalid = a_coarMaskInvalid[din];

    VoFIterator&           ebcfIterator = m_ebcfIterator[din];
    BaseIVFAB<VoFStencil>& coarStencils = m_ebcfStencilsCoar[din];
    BaseIVFAB<VoFStencil>& fineStencils = m_ebcfStencilsFine[din];

    // Make the invalid region mask into a DenseIntVectSet because that's what LeastSquares wants.
    DenseIntVectSet validRegionCoar(grownBox, true);
    DenseIntVectSet validRegionFine(grownBoxFine, false);

    // The fine data is supplied to computeAMRGradient through a refined-coarse holder that carries only m_ghostVector
    // ghost cells, so the two-level stencils may only reference fine cells within that reach of this patch. Restrict
    // the fine valid region accordingly. Without this, for m_refRat > m_ghostVector the stencil reaches fine cells the
    // holder never allocates/fills, producing garbage gradients at EBCF cells abutting a box boundary. For m_refRat ==
    // m_ghostVector (e.g. refRat = 2 with the default two ghost cells) fineDataBox == grownBoxFine, so this changes
    // nothing.
    const Box fineDataBox = grow(refine(cellBox, m_refRat), m_ghostVector) & grownBoxFine;

    // Not auto-vectorizable: this is a one-time setup loop with a data-dependent branch and
    // DenseIntVectSet modification.
    auto regularKernel = [&](const IntVect& iv) -> void {
      if (coarMaskInvalid(iv, m_comp) > 0.0) {
        validRegionCoar -= iv;
        validRegionFine |= refine(Box(iv, iv), m_refRat) & fineDataBox;
      }
    };

    // Covered cells that the finite difference stencils can reach. Stencils in cut-cells may not use any of them, and
    // stencils in regular cells may not use the cut-cells among them.
    IntVectSet coveredCells;
    IntVectSet coveredCutCells;

    auto coveredKernel = [&](const IntVect& iv) -> void {
      if (coarMaskInvalid(iv, m_comp) > 0.0) {
        coveredCells |= iv;

        if (ebisBox.isIrregular(iv)) {
          coveredCutCells |= iv;
        }
      }
    };

    CH_START(t2);
    BoxLoops::loop<D_DECL(1, 1, 1)>(grownBox, regularKernel);
    BoxLoops::loop<D_DECL(1, 1, 1)>(grow(cellBox, m_stencilWidth) & domain, coveredKernel);
    CH_STOP(t2);

    // Compute the stencils. Try to achieve the highest order we can.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      VoFStencil& coarStencil = coarStencils(vof, m_comp);
      VoFStencil& fineStencil = fineStencils(vof, m_comp);

      coarStencil.clear();
      fineStencil.clear();

      // Use finite differences on valid cells if that does not lower the order.
      IntVectSet* invalidCells = ebisBox.isIrregular(vof.gridIndex()) ? &coveredCells : &coveredCutCells;

      // A finite difference stencil uses coarse cells only, so the fine stencil stays empty.
      if (this->getFiniteDifferenceStencil(coarStencil, vof, ebisBox, invalidCells)) {
        return;
      }

      coarStencil.clear();

      int  order        = m_order;
      bool foundStencil = false;

      while (order > 0 && !foundStencil) {
        foundStencil = this->getLeastSquaresStencil(coarStencil,
                                                    fineStencil,
                                                    vof,
                                                    m_dataLocation,
                                                    ebisl,
                                                    ebislFine,
                                                    din,
                                                    validRegionCoar,
                                                    validRegionFine,
                                                    m_dx,
                                                    m_dxFine,
                                                    order,
                                                    m_weighting);
        order--;
      }

      // As a last-ditch effort, get a finite difference stencil after all.
      if (!foundStencil) {
        coarStencil.clear();
        fineStencil.clear();

        for (int dir = 0; dir < SpaceDim; dir++) {
          VoFStencil derivDirStencil;
          EBArith::getFirstDerivStencilWidthOne(derivDirStencil, vof, ebisBox, dir, m_dx[dir], nullptr, dir);
          coarStencil += derivDirStencil;
        }

        MayDay::Warning("CD_EBGradient::defineStencilsEBCF -- could not find stencil!");
      }
    };

    CH_START(t3);
    BoxLoops::loop(ebcfIterator, irregularKernel);
    CH_STOP(t3);
  }
}

void
EBGradient::defineBuffers() noexcept
{
  CH_TIME("EBGradient::defineBuffers");

  m_copier.define(m_eblgFine.getDBL(), m_eblgFiCo.getDBL(), m_ghostVector);

  if (m_hasEBCF) {
    m_phiFiCo.define(m_eblgFiCo.getDBL(), 1, m_ghostVector, EBCellFactory(m_eblgFiCo.getEBISL()));
  }
}

bool
EBGradient::getFiniteDifferenceStencil(VoFStencil&     a_stencil,
                                       const VolIndex& a_vof,
                                       const EBISBox&  a_ebisBox,
                                       IntVectSet*     a_invalidCells) const noexcept
{
  // clang-format off
  // TLDR: This routine computes a finite difference stencil, in each direction a centered difference if possible and a
  //       one-sided difference otherwise. EBArith drops order if it does not find enough cells, and treats the cells in
  //       a_invalidCells as unavailable. If we exclude cells, we compare against the stencil without exclusions to see
  //       if excluding them cost us order.
  // clang-format on

  a_stencil.clear();

  bool keptOrder = true;

  for (int dir = 0; dir < SpaceDim; dir++) {
    auto derivative = [&](VoFStencil& a_derivStencil, IntVectSet* a_excludedCells) -> int {
      if (m_stencilWidth > 1) {
        return EBArith::getFirstDerivStencil(a_derivStencil, a_vof, a_ebisBox, dir, m_dx[dir], a_excludedCells, dir);
      }

      return EBArith::getFirstDerivStencilWidthOne(a_derivStencil,
                                                   a_vof,
                                                   a_ebisBox,
                                                   dir,
                                                   m_dx[dir],
                                                   a_excludedCells,
                                                   dir);
    };

    VoFStencil derivStencil;

    const int order = derivative(derivStencil, a_invalidCells);

    // With exclusions, a direction without a stencil counts as lost order even if the unrestricted stencil has none
    // either, so that the caller does not use a zero derivative. The unrestricted stencil is only needed when cells
    // were actually excluded.
    if (a_invalidCells != nullptr) {
      if (order <= 0) {
        keptOrder = false;
      }
      else if (!(a_invalidCells->isEmpty())) {
        VoFStencil unrestrictedStencil;

        if (order < derivative(unrestrictedStencil, nullptr)) {
          keptOrder = false;
        }
      }
    }

    a_stencil += derivStencil;
  }

  return keptOrder;
}

bool
EBGradient::getLeastSquaresStencil(VoFStencil&            a_stencilCoar,
                                   VoFStencil&            a_stencilFine,
                                   const VolIndex&        a_vofCoar,
                                   const CellLocation&    a_dataLocation,
                                   const EBISLayout&      a_ebislCoar,
                                   const EBISLayout&      a_ebislFine,
                                   const DataIndex&       a_dit,
                                   const DenseIntVectSet& a_validCellsCoar,
                                   const DenseIntVectSet& a_validCellsFine,
                                   const RealVect&        a_dxCoar,
                                   const RealVect&        a_dxFine,
                                   const int&             a_order,
                                   const int&             a_weight) const noexcept
{
  // clang-format off
  // TLDR: This routine computes a two-level least squares stencil. We include cells that are within a range of 1 on the coarse level, but only
  //       those in a monotone path from the input vof. The fine cells are defined as the cells that are available through a coarsening of the
  //       coarse cells. Since the resulting system might sometimes be too big, we trim the system down to a specified size. Once the least squares
  //       system has been "solved", i.e. a minimization of the truncation order for the various expansions has been achieved, we formulate the stencil
  //       using the output of LeastSquares::computeDualLevelStencils. Note that the solution on the input vof is known, so it is pruned from the
  //       system of equations.
  // clang-format on

  bool foundStencil;

  a_stencilCoar.clear();
  a_stencilFine.clear();

  const EBISBox& ebisBoxCoar = a_ebislCoar[a_dit];
  const EBISBox& ebisBoxFine = a_ebislFine[a_dit];

  // Get all coarse cells within the reach of the finite difference stencils, so that the fine cells under the covered
  // cells that those stencils could not use are included.
  const int coarRadius = m_stencilWidth;

  // Get coar vofs in range. The fine VoFs are the VoFs of the refined coarse grids that coarsen to them.
  Vector<VolIndex> coarVoFs = VofUtils::getVofsInRadius(a_vofCoar,
                                                        ebisBoxCoar,
                                                        coarRadius,
                                                        VofUtils::Connectivity::MonotonePath,
                                                        false);
  Vector<VolIndex> fineVoFs;
  for (int i = 0; i < coarVoFs.size(); i++) {
    fineVoFs.append(VofUtils::getFinerVoFs(coarVoFs[i], a_ebislFine, a_dit, m_refRat));
  }

  // Only unique, in case something went wrong.
  //  VofUtils::onlyUnique(coarVoFs);
  VofUtils::onlyUnique(fineVoFs);

  // Only include fine VoFs that lie with a_validCellsFine.
  VofUtils::includeCells(coarVoFs, a_validCellsCoar);
  VofUtils::includeCells(fineVoFs, a_validCellsFine);

#ifndef NDEBUG
  // The refined coarse grids hold meaningful geometry only in the fine level's cells.
  for (int i = 0; i < fineVoFs.size(); i++) {
    CH_assert((*m_fiCoFineCells)[a_dit](fineVoFs[i].gridIndex(), 0));
  }
#endif

  // See if we have enough cells to solve the system of equations. The "-1" is because we interpolate to the cell
  // center/centroid, but we already know phi at this point.
  const int numEquations = static_cast<int>(fineVoFs.size() + coarVoFs.size());
  const int numUnknowns  = LeastSquares::getTaylorExpansionSize(a_order) - 1;

  if (numEquations > numUnknowns) {

    // In many cases we will have WAY too many equations for the specified order. This is particularly true in 3D
    // because the number of coar vofs included in a radius r from the ghost vof can be 3^3 = 27. In addition, if we
    // use a refinement factor of 4 and just half of those cells are covered by finer cells, we end up with a system
    // size of = 13 + 14*4^3 = 97. That's way more than we need for order 2 which requires 10 equations. Since the SVD
    // decomposition scales as O(n^3), we trim the system size to bring the cost down, discarding the cells that are
    // furthest away.
    std::vector<VolIndex>& fineVofsTrimmedSize = fineVoFs.stdVector();
    std::vector<VolIndex>& coarVofsTrimmedSize = coarVoFs.stdVector();

    // Coordinates of the vof that we will interpolate to (excluding lower-left corner because of the subtraction
    // in the comparators).
    const RealVect x0 = Location::position(a_dataLocation, a_vofCoar, ebisBoxCoar, a_dxCoar);

    // Things we need to capture
    const auto& loc         = a_dataLocation;
    const auto& p           = x0;
    const auto& ebisboxFine = ebisBoxFine;
    const auto& ebisboxCoar = ebisBoxCoar;
    const auto& dxFine      = a_dxFine;
    const auto& dxCoar      = a_dxCoar;

    // For sorting fine vofs, based on distance to the ghost vof. Shortest distance goes first.
    auto comparatorFine = [&loc, &p, &ebisboxFine, &dxFine](const VolIndex& v1, const VolIndex& v2) -> bool {
      const RealVect d1 = Location::position(loc, v1, ebisboxFine, dxFine) - p;
      const RealVect d2 = Location::position(loc, v2, ebisboxFine, dxFine) - p;

      const Real l1 = d1.vectorLength();
      const Real l2 = d2.vectorLength();

      return l1 < l2;
    };

    // For sorting coar vofs, based on distance to the ghost vof. Shortest distance goes first.
    auto comparatorCoar = [&loc, &p, &ebisboxCoar, &dxCoar](const VolIndex& v1, const VolIndex& v2) -> bool {
      const RealVect d1 = Location::position(loc, v1, ebisboxCoar, dxCoar) - p;
      const RealVect d2 = Location::position(loc, v2, ebisboxCoar, dxCoar) - p;

      const Real l1 = d1.vectorLength();
      const Real l2 = d2.vectorLength();

      return l1 < l2;
    };

    // Sort and trim the system size.
    std::sort(fineVofsTrimmedSize.begin(), fineVofsTrimmedSize.end(), comparatorFine);
    std::sort(coarVofsTrimmedSize.begin(), coarVofsTrimmedSize.end(), comparatorCoar);

    const int curFineSize = static_cast<int>(fineVofsTrimmedSize.size());
    const int curCoarSize = static_cast<int>(coarVofsTrimmedSize.size());

    fineVofsTrimmedSize.resize(std::min(2 * numUnknowns, curFineSize));
    coarVofsTrimmedSize.resize(std::min(2 * numUnknowns, curCoarSize));

    // Build the displacement vectors
    Vector<RealVect> fineDisplacements;
    Vector<RealVect> coarDisplacements;

    for (const auto& coarVoF : coarVoFs.stdVector()) {
      coarDisplacements.push_back(
        LeastSquares::displacement(a_dataLocation, a_dataLocation, a_vofCoar, coarVoF, ebisBoxCoar, a_dxCoar));
    }

    for (const auto& fineVoF : fineVoFs.stdVector()) {
      fineDisplacements.push_back(LeastSquares::displacement(a_dataLocation,
                                                             a_dataLocation,
                                                             a_vofCoar,
                                                             fineVoF,
                                                             ebisBoxCoar,
                                                             ebisBoxFine,
                                                             a_dxCoar,
                                                             a_dxFine));
    }

    // Now solve the least squares system for the gradient at the input VoF. After this we have found an expression
    // which minimizes the truncation error in the neighborhood of the VoF. The result is is a two-level stencil
    // consisting of cells on both the fine and the coarse levels. These are the unknown terms that we want stencils
    // for.
    IntVectSet derivTerms;
    IntVectSet knownTerms;

    for (int dir = 0; dir < SpaceDim; dir++) {
      derivTerms |= BASISV(dir);
    }
    knownTerms |= IntVect::Zero;

    // Returns a std::map<IntVect, std::pair<VoFStencil, VoFStencil>>. Solved in double precision (Real): the
    // dual-level system mixes coarse (dx) and fine (dx/refRat) displacements, so the order-2 columns span a wide
    // magnitude range (~refRat^2), and a single-precision pseudo-inverse can return poor stencil weights at the
    // awkward EBCF cut-cells. Matches the dual-level interpolator in EBLeastSquaresMultigridInterpolator.
    const auto stencils = LeastSquares::computeDualLevelStencils<Real>(derivTerms,
                                                                       knownTerms,
                                                                       fineVoFs,
                                                                       coarVoFs,
                                                                       fineDisplacements,
                                                                       coarDisplacements,
                                                                       a_weight,
                                                                       a_order);

    // LeastSquares returns a map over all derivatives (unknowns) in the Taylor series. These are stored
    // as IntVects so that IntVect(1,1) = d^2/(dxdy) and so on. We are after IntVect(1,0) = d/dx, IntVect(0,1) = d/dy.
    // We fetch those and place them in a_stencilFine and a_stencilCoar. We encode the direction in the stencil variable
    // (in a_stencilFine) and a_stencilCoar.
    // The stencils are empty if the system was rank deficient, in which case the caller drops order.
    foundStencil = true;

    for (int dir = 0; dir < SpaceDim; dir++) {
      const IntVect deriv = BASISV(dir);

      const VoFStencil& fineDerivStencil = stencils.at(deriv).first;
      const VoFStencil& coarDerivStencil = stencils.at(deriv).second;

      if (fineDerivStencil.size() + coarDerivStencil.size() == 0) {
        foundStencil = false;
      }

      for (int i = 0; i < fineDerivStencil.size(); i++) {
        const VolIndex& vof    = fineDerivStencil.vof(i);
        const Real&     weight = fineDerivStencil.weight(i);

        a_stencilFine.add(vof, weight, dir);
      }

      for (int i = 0; i < coarDerivStencil.size(); i++) {
        const VolIndex& vof    = coarDerivStencil.vof(i);
        const Real&     weight = coarDerivStencil.weight(i);

        a_stencilCoar.add(vof, weight, dir);
      }
    }

    // We have modified the right-hand side of the least squares system by pruning a_vofCoar from the system of
    // equations (it's value is known). So, our least squares solution is actually something like
    //
    //    [df/dx]     [A11 A12 ... ] [f(x0) - f(x)]
    //    [df/dy]  =  [A21 A22 ... ] [f(x1) - f(x)]
    //    [df/dz]     [A31 A32 ... ] [f(x2) - f(x)]
    //
    // where f(x) = phi(a_vofCoar). LeastSquares::computeGradSten does not case about the modified right-hand side and
    // the stencils it returns only account for f(x0), f(x1) etc. We need to add in the contribution from a_vofCoar,
    // which is fortunately just the sum of the weights for each derivative.
    for (int dir = 0; dir < SpaceDim; dir++) {
      Real coarVofWeight = 0.0;

      for (int i = 0; i < a_stencilFine.size(); i++) {
        const int  curVar    = a_stencilFine.variable(i);
        const Real curWeight = a_stencilFine.weight(i);

        if (curVar == dir) {
          coarVofWeight += curWeight;
        }
      }

      for (int i = 0; i < a_stencilCoar.size(); i++) {
        const int  curVar    = a_stencilCoar.variable(i);
        const Real curWeight = a_stencilCoar.weight(i);

        if (curVar == dir) {
          coarVofWeight += curWeight;
        }
      }

      a_stencilCoar.add(a_vofCoar, -1.0 * coarVofWeight, dir);
    }

    if (!foundStencil) {
      a_stencilCoar.clear();
      a_stencilFine.clear();
    }
  }
  else {
    foundStencil = false;
  }

  return foundStencil;
}

void
EBGradient::makeAggStencils() noexcept
{
  CH_TIMERS("EBGradient::makeAggStencils");
  CH_TIMER("EBGradient::makeAggStencils::define_buffers", t1);
  CH_TIMER("EBGradient::makeAggStencils::dbl_define", t2);
  CH_TIMER("EBGradient::makeAggStencils::populate_stencil", t3);
  CH_TIMER("EBGradient::makeAggStencils::define_aggstencil", t4);

  CH_START(t1);
  // Make some proxies for the input/output data holders
  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();

  LevelData<EBCellFAB> proxy(dbl, 1, m_ghostVector, EBCellFactory(ebisl));

  const DataIterator& dit  = dbl.dataIterator();
  const int           nbox = dit.size();
  CH_STOP(t1);

  CH_START(t2);
  for (auto& m_aggLevelStencil : m_aggLevelStencils) {
    m_aggLevelStencil.define(dbl);
  }
  CH_STOP(t2);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const BaseIVFAB<VoFStencil>& rawStencils = m_levelStencils[din];

    for (int dir = 0; dir < SpaceDim; dir++) {

      // Populate stencils
      CH_START(t3);
      Vector<RefCountedPtr<BaseIndex>>   dstBaseIndex;
      Vector<RefCountedPtr<BaseStencil>> dstBaseStencil;

      auto kernel = [&](const VolIndex& vof) -> void {
        const VoFStencil& gradStencil = rawStencils(vof, m_comp);

        // Extract the stencil in the dir-direction only.
        VoFStencil derivDirStencil;
        for (int i = 0; i < gradStencil.size(); i++) {
          if (gradStencil.variable(i) == dir) {
            derivDirStencil.add(gradStencil.vof(i), gradStencil.weight(i));
          }
        }

        dstBaseIndex.push_back(RefCountedPtr<BaseIndex>(new VolIndex(vof)));
        dstBaseStencil.push_back(RefCountedPtr<BaseStencil>(new VoFStencil(derivDirStencil)));
      };

      BoxLoops::loop(m_levelIterator[din], kernel);
      CH_STOP(t3);

      CH_START(t4);
      m_aggLevelStencils[dir][din] = RefCountedPtr<AggStencil<EBCellFAB, EBCellFAB>>(
        new AggStencil<EBCellFAB, EBCellFAB>(dstBaseIndex, dstBaseStencil, proxy[din], proxy[din]));
      CH_STOP(t4);
    }
  }
}

#include <CD_NamespaceFooter.H>
