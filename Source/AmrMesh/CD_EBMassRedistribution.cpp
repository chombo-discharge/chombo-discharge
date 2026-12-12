/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBMassRedistribution.cpp
 * @brief  Implementation of CD_EBMassRedistribution.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>
#include <EBCellFactory.H>
#include <NeighborIterator.H>
#include <EBFastFR.cpp>

// Our includes
#include <CD_EBMassRedistribution.H>
#include <CD_VofUtils.H>
#include <CD_BoxLoops.H>
#include <CD_EBAddOp.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

EBMassRedistribution::EBMassRedistribution() noexcept : m_isDefined(false)
{
  CH_TIME("EBMassRedistribution::EBMassRedistribution(weak)");
}

EBMassRedistribution::EBMassRedistribution(const EBLevelGrid&                             a_eblgCoar,
                                           const EBLevelGrid&                             a_eblgCoarsened,
                                           const EBLevelGrid&                             a_eblg,
                                           const EBLevelGrid&                             a_eblgRefined,
                                           const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fineCellsRefined,
                                           const EBLevelGrid&                             a_eblgFine,
                                           const int                                      a_refToCoar,
                                           const int                                      a_refToFine,
                                           const int                                      a_redistRadius,
                                           const RealVect&                                a_dx,
                                           const RealVect&                                a_probLo) noexcept
{
  CH_TIME("EBMassRedistribution::EBMassRedistribution(full)");

  this->define(a_eblgCoar,
               a_eblgCoarsened,
               a_eblg,
               a_eblgRefined,
               a_fineCellsRefined,
               a_eblgFine,
               a_refToCoar,
               a_refToFine,
               a_redistRadius,
               a_dx,
               a_probLo);
}

EBMassRedistribution::~EBMassRedistribution() noexcept
{
  CH_TIME("EBMassRedistribution::~EBMassRedistribution");
}

void
EBMassRedistribution::define(const EBLevelGrid&                             a_eblgCoar,
                             const EBLevelGrid&                             a_eblgCoarsened,
                             const EBLevelGrid&                             a_eblg,
                             const EBLevelGrid&                             a_eblgRefined,
                             const RefCountedPtr<LevelData<BaseFab<bool>>>& a_fineCellsRefined,
                             const EBLevelGrid&                             a_eblgFine,
                             const int                                      a_refToCoar,
                             const int                                      a_refToFine,
                             const int                                      a_redistRadius,
                             const RealVect&                                a_dx,
                             const RealVect&                                a_probLo) noexcept
{
  CH_TIME("EBMassRedistribution::define");

  CH_assert(a_eblg.isDefined());
  CH_assert(a_redistRadius >= 1);

  m_redistRadius = a_redistRadius;
  m_dx           = a_dx;
  m_probLo       = a_probLo;

  // Only a radius of 1 has been verified and validated.
  if (m_redistRadius > 1) {
    pout() << "EBMassRedistribution::define -- warning: redistribution radius " << m_redistRadius
           << " > 1 is not verified or validated, and is known to lose mass across a refinement ratio of 4" << endl;
  }

  // The redistribution buffers on this level are grown by the radius and need the geometry there.
  if (m_redistRadius > a_eblg.getGhost()) {
    MayDay::Abort("EBMassRedistribution::define -- the redistribution radius exceeds the number of EB ghost cells");
  }
  m_refToCoar = -1;
  m_refToFine = -1;
  m_hasCoar   = false;
  m_hasFine   = false;

  if (a_eblgCoar.isDefined()) {
    CH_assert(a_refToCoar >= 2);
    CH_assert(a_refToCoar % 2 == 0);
    CH_assert(a_eblgCoarsened.isDefined());

    m_eblgCoar      = a_eblgCoar;
    m_eblgCoarsened = a_eblgCoarsened;

    m_refToCoar = a_refToCoar;
    m_hasCoar   = true;
  }

  m_eblg = a_eblg;

  if (a_eblgFine.isDefined()) {
    CH_assert(a_refToFine >= 2);
    CH_assert(a_refToFine % 2 == 0);
    CH_assert(a_eblgFine.isDefined());

    m_eblgFine  = a_eblgFine;
    m_refToFine = a_refToFine;
    m_hasFine   = true;

    // The redistribution reaches the fine cells of coarse cells up to m_redistRadius outside the box.
    CH_assert(a_eblgRefined.isDefined());
    CH_assert(a_eblgRefined.getGhost() >= m_refToFine * m_redistRadius);

    m_eblgRefined      = a_eblgRefined;
    m_fineCellsRefined = a_fineCellsRefined;
  }

  this->defineStencils();
  this->defineBuffers();

  m_isDefined = true;
}

void
EBMassRedistribution::defineStencils() noexcept
{
  CH_TIMERS("EBMassRedistribution::defineStencils");

  // clang-format off
  // TLDR: This is a bit involved since we need to define stencils on the valid cut-cells on this level. If there's an EBCF interface we
  //       need to know about it because we don't want to:
  //       1) Redistribute from this level into ghost cells on the other side of the coarse-fine interface. That mass should go on the coarse level.
  //       2) Redistribute from this level into regions covered by the finer grid. That mass should go on the fine level instead.
  // clang-format on

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_eblg.getEBISL();

  const ProblemDomain& domain     = m_eblg.getDomain();
  const ProblemDomain  domainCoar = m_hasCoar ? m_eblgCoar.getDomain() : ProblemDomain();
  const ProblemDomain  domainFine = m_hasFine ? m_eblgFine.getDomain() : ProblemDomain();

  const Real dx     = 1.0;
  const Real dxCoar = dx * m_refToCoar;
  const Real dxFine = dx / m_refToFine;

  const Real vol     = std::pow(dx, SpaceDim);
  const Real volCoar = std::pow(dxCoar, SpaceDim);
  const Real volFine = std::pow(dxFine, SpaceDim);

  const int nbox = dit.size();

  // These are maps of the valid cells on this level, and cells that lie on the interface. The interfaceCells data is
  // used to figure out which cells we will redistribute to when we redistribute from a cut-cell and across the
  // coarse-fine interface into a coarse-grid cell. The validCells is used for 1) restricting which cells we
  // redistribute from, and 2) which fine-grid cells redistribute to.
  LevelData<BaseFab<bool>> interfaceCellsLD;
  LevelData<BaseFab<bool>> validCellsLD;

  this->defineValidCells(validCellsLD);
  this->defineInterfaceCells(interfaceCellsLD);

  m_vofit.define(dbl);
  m_redistStencilsCoar.define(dbl);
  m_redistStencilsLevel.define(dbl);
  m_redistStencilsFine.define(dbl);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box            box            = dbl[din];
    const EBISBox&       ebisBox        = ebisl[din];
    const EBGraph&       ebgraph        = ebisBox.getEBGraph();
    const IntVectSet     irregIVS       = ebisBox.getIrregIVS(box);
    const BaseFab<bool>& validCells     = validCellsLD[din];
    const BaseFab<bool>& interfaceCells = interfaceCellsLD[din];

    EBISBox ebisBoxCoar;
    EBISBox ebisBoxFine;

    if (m_hasCoar) {
      ebisBoxCoar = m_eblgCoarsened.getEBISL()[din];
    }
    if (m_hasFine) {
      ebisBoxFine = m_eblgRefined.getEBISL()[din];
    }

    IntVectSet redistCells;
    for (IVSIterator ivsIt(irregIVS); ivsIt.ok(); ++ivsIt) {
      const IntVect& iv = ivsIt();
      if (validCells(iv)) {
        redistCells |= iv;
      }
    }

    VoFIterator&           vofit         = m_vofit[din];
    BaseIVFAB<VoFStencil>& stencilsCoar  = m_redistStencilsCoar[din];
    BaseIVFAB<VoFStencil>& stencilsLevel = m_redistStencilsLevel[din];
    BaseIVFAB<VoFStencil>& stencilsFine  = m_redistStencilsFine[din];

    vofit.define(redistCells, ebgraph);
    stencilsCoar.define(redistCells, ebgraph, 1);
    stencilsLevel.define(redistCells, ebgraph, 1);
    stencilsFine.define(redistCells, ebgraph, 1);

    for (vofit.reset(); vofit.ok(); ++vofit) {
      const VolIndex& vof = vofit();

      // Get the VoFs in the neighborhood of this VoF. When we redistribute, also permit self-redistribution back into
      // this cell.
      const bool             includeSelf  = true;
      const Vector<VolIndex> neighborVoFs = VofUtils::getVofsInRadius(vof,
                                                                      ebisBox,
                                                                      m_redistRadius,
                                                                      VofUtils::Connectivity::SimplyConnected,
                                                                      includeSelf);

      Vector<VolIndex> fineVoFs;
      Vector<VolIndex> levelVoFs;
      Vector<VolIndex> coarVoFs;

      Real totalVolume = 0.0;

      // A cell's volume relative to the source cell's carries the ratio of their radii in an axisymmetric build.
      const auto radialWeight = [&](const IntVect& a_cell, const RealVect& a_cellDx) -> Real {
        return Measure::axisymmetric
                 ? Measure::radius(a_cell, a_cellDx, m_probLo) / Measure::radius(vof.gridIndex(), m_dx, m_probLo)
                 : 1.0;
      };

      // Go through the cells in the redistribution neighborhood of the current cut-cell. If the cell lies on
      // the coarse-side of the interface, we fetch the corresponding coarse cell. If the cell lie underneath
      // the finer level, we refine the cell.
      for (int i = 0; i < neighborVoFs.size(); i++) {
        const VolIndex& curVoF = neighborVoFs[i];
        const IntVect&  curIV  = curVoF.gridIndex();

        if (!(validCells(curIV))) {
          CH_assert(m_hasFine);

          const Vector<VolIndex> refinedVoFs = VofUtils::getFinerVoFs(curVoF,
                                                                      m_eblgRefined.getEBISL(),
                                                                      din,
                                                                      m_refToFine);

#ifndef NDEBUG
          // The refined grids hold meaningful geometry only in the fine level's cells.
          for (int k = 0; k < refinedVoFs.size(); k++) {
            CH_assert((*m_fineCellsRefined)[din](refinedVoFs[k].gridIndex(), 0));
          }
#endif

          fineVoFs.append(refinedVoFs);

          for (int i = 0; i < refinedVoFs.size(); i++) {
            totalVolume += volFine * radialWeight(refinedVoFs[i].gridIndex(), m_dx / m_refToFine) *
                           ebisBoxFine.volFrac(refinedVoFs[i]);
          }

          continue;
        }

        if (interfaceCells(curIV)) {
          CH_assert(m_hasCoar);

          const VolIndex& coarsenedVoF = ebisl.coarsen(curVoF, m_refToCoar, din);

          coarVoFs.push_back(coarsenedVoF);

          totalVolume += volCoar * radialWeight(coarsenedVoF.gridIndex(), m_dx * m_refToCoar) *
                         ebisBoxCoar.volFrac(coarsenedVoF);

          continue;
        }

        levelVoFs.push_back(curVoF);

        totalVolume += vol * radialWeight(curIV, m_dx) * ebisBox.volFrac(curVoF);
      }

      VoFStencil& coarStencil  = stencilsCoar(vof, 0);
      VoFStencil& levelStencil = stencilsLevel(vof, 0);
      VoFStencil& fineStencil  = stencilsFine(vof, 0);

      const Real inverseVolume = 1.0 / totalVolume;

      for (int i = 0; i < coarVoFs.size(); i++) {
        const VolIndex& coarVoF = coarVoFs[i];

        if (domainCoar.contains(coarVoF.gridIndex())) {
          coarStencil.add(coarVoF, inverseVolume);
        }
      }

      for (int i = 0; i < levelVoFs.size(); i++) {
        const VolIndex& levelVoF = levelVoFs[i];

        if (domain.contains(levelVoF.gridIndex())) {
          levelStencil.add(levelVoF, inverseVolume);
        }
      }

      for (int i = 0; i < fineVoFs.size(); i++) {
        const VolIndex& fineVoF = fineVoFs[i];

        if (domainFine.contains(fineVoF.gridIndex())) {
          fineStencil.add(fineVoF, inverseVolume);
        }
      }
    }
  }
}

void
EBMassRedistribution::defineValidCells(LevelData<BaseFab<bool>>& a_validCells) const noexcept
{
  CH_TIME("EBMassRedistribution::defineValidCells");

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  a_validCells.define(dbl, 1, m_redistRadius * IntVect::Unit);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_validCells[din].setVal(true);
  }

  // If there's a finer level we need to figure out which cells on the fine level overlap with this level. Then we set
  // those cells to 'false'. If there's no finer level then all cells on this level are valid cells.
  if (m_hasFine) {
    DisjointBoxLayout dblCoFi;
    coarsen(dblCoFi, m_eblgFine.getDBL(), m_refToFine);

    const DataIterator& ditCoFi  = dblCoFi.dataIterator();
    const int           nboxCoFi = ditCoFi.size();

    // Create some data = 0 on the coarse grid and = 1 on the fine grid.
    LevelData<FArrayBox> data(dbl, 1, m_redistRadius * IntVect::Unit);
    LevelData<FArrayBox> dataCoFi(dblCoFi, 1, m_redistRadius * IntVect::Unit);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      data[din].setVal(0.0);
    }

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCoFi; mybox++) {
      const DataIndex& din = ditCoFi[mybox];

      dataCoFi[din].setVal(1.0);
    }

    // The copier fills the ghost cells too, since a ghost cell can be covered by the finer level.
    Copier copier(dblCoFi, dbl, m_eblg.getDomain(), m_redistRadius * IntVect::Unit);
    dataCoFi.copyTo(Interval(0, 0), data, Interval(0, 0), copier);

    // Go through the coarse grid and set cells to false wherever we find data > 0.0
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      BaseFab<bool>&   validCells = a_validCells[din];
      const FArrayBox& mask       = data[din];

      // Not auto-vectorizable: one-time (regrid) setup loop with a data-dependent conditional write
      // to a bool mask.
      auto kernel = [&](const IntVect& iv) -> void {
        if (mask(iv) > 0.0) {
          validCells(iv) = false;
        }
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(mask.box(), kernel);
    }
  }
}

void
EBMassRedistribution::defineInterfaceCells(LevelData<BaseFab<bool>>& a_interfaceCells) const noexcept
{
  CH_TIME("EBMassRedistribution::defineInterfaceCells");

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  a_interfaceCells.define(dbl, 1, m_redistRadius * IntVect::Unit);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_interfaceCells[din].setVal(false);
  }

  // If there's a coarse grid then some of the cells we would redistribute to overlap with the valid region
  // on the coarse grid.
  if (m_hasCoar) {
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box grownBox = grow(dbl[din], m_redistRadius);

      DenseIntVectSet divs(grownBox, true);

      NeighborIterator nit(dbl);
      for (nit.begin(din); nit.ok(); ++nit) {
        divs -= dbl[nit()];
      }
      divs -= dbl[din];

      // Flag the cells on the other side of the interface.
      BaseFab<bool>& interfaceCells = a_interfaceCells[din];
      for (DenseIntVectSetIterator ivsIt(divs); ivsIt.ok(); ++ivsIt) {
        interfaceCells(ivsIt()) = true;
      }
    }
  }
}

void
EBMassRedistribution::defineBuffers() noexcept
{
  CH_TIME("EBMassRedistribution::defineBuffers");

  const DisjointBoxLayout& dbl    = m_eblg.getDBL();
  const ProblemDomain&     domain = m_eblg.getDomain();

  // Buffers of a previous definition are released, also when this level no longer has a coarser or finer level.
  m_coarBuffer.clear();
  m_fineBuffer.clear();

  // ghostDefine implies that we copy from valid+ghost to valid. Which is what we want since we
  // also redistribute over patch boundaries (duh). The ghost cells of the copiers match those of the buffers.

  if (m_hasCoar) {
    const DisjointBoxLayout& dblCoar      = m_eblgCoar.getDBL();
    const DisjointBoxLayout& dblCoarsened = m_eblgCoarsened.getDBL();
    const ProblemDomain&     domainCoar   = m_eblgCoar.getDomain();

    m_coarCopier.ghostDefine(dblCoarsened, dblCoar, domainCoar, m_redistRadius * IntVect::Unit);
    m_coarBuffer.define(dblCoarsened, 1, m_redistRadius * IntVect::Unit, EBCellFactory(m_eblgCoarsened.getEBISL()));
  }

  m_levelCopier.ghostDefine(dbl, dbl, domain, m_redistRadius * IntVect::Unit);
  m_levelBuffer.define(dbl, 1, m_redistRadius * IntVect::Unit, EBCellFactory(m_eblg.getEBISL()));

  if (m_hasFine) {
    const DisjointBoxLayout& dblFine    = m_eblgFine.getDBL();
    const DisjointBoxLayout& dblRefined = m_eblgRefined.getDBL();
    const ProblemDomain&     domainFine = m_eblgFine.getDomain();

    m_fineCopier.ghostDefine(dblRefined, dblFine, domainFine, m_refToFine * m_redistRadius * IntVect::Unit);
    m_fineBuffer.define(dblRefined,
                        1,
                        m_refToFine * m_redistRadius * IntVect::Unit,
                        EBCellFactory(m_eblgRefined.getEBISL()));
  }
}

void
EBMassRedistribution::redistributeCoar(LevelData<EBCellFAB>&             a_phiCoar,
                                       const LevelData<BaseIVFAB<Real>>& a_deltaM,
                                       const Real&                       a_scaleCoar,
                                       const Interval&                   a_variables) const noexcept
{
  CH_TIMERS("EBMassRedistribution::redistributeCoar");
  CH_TIMER("EBMassRedistribution::redistributeCoar::irreg_cells", t1);

  CH_assert(m_isDefined);
  CH_assert(m_hasCoar);
  CH_assert(a_phiCoar.isDefined());
  CH_assert(a_deltaM.isDefined());
  CH_assert(a_deltaM.disjointBoxLayout() == m_eblg.getDBL());
  CH_assert(a_phiCoar.disjointBoxLayout() == m_eblgCoar.getDBL());
  CH_assert(a_phiCoar.nComp() > a_variables.end());
  CH_assert(a_deltaM.nComp() > a_variables.end());

  const DisjointBoxLayout& dblCoar = m_eblgCoarsened.getDBL();
  const DataIterator&      ditCoar = dblCoar.dataIterator();
  const int                nbox    = ditCoar.size();

  LevelData<EBCellFAB>& coarBuffer = m_coarBuffer;

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = ditCoar[mybox];

      const BaseIVFAB<Real>&       deltaM   = a_deltaM[din];
      const BaseIVFAB<VoFStencil>& stencils = m_redistStencilsCoar[din];

      EBCellFAB& buffer = coarBuffer[din];
      buffer.setVal(0.0);

      // Apply stencil into buffer.
      CH_START(t1);
      VoFIterator& vofit = m_vofit[din];
      for (vofit.reset(); vofit.ok(); ++vofit) {
        const VolIndex&   vof      = vofit();
        const VoFStencil& stencil  = stencils(vof, 0);
        const Real&       massDiff = deltaM(vof, ivar);

        for (int i = 0; i < stencil.size(); i++) {
          buffer(stencil.vof(i), 0) += a_scaleCoar * stencil.weight(i) * massDiff;
        }
      }
      CH_STOP(t1);
    }

    // Increment a_phi by the result.
    const Interval srcInterv = Interval(0, 0);
    const Interval dstInterv = Interval(ivar, ivar);

    coarBuffer.copyTo(srcInterv, a_phiCoar, dstInterv, m_coarCopier, EBAddOp());
  }
}
void
EBMassRedistribution::redistributeLevel(LevelData<EBCellFAB>&             a_phi,
                                        const LevelData<BaseIVFAB<Real>>& a_deltaM,
                                        const Real&                       a_scale,
                                        const Interval&                   a_variables) const noexcept
{
  CH_TIMERS("EBMassRedistribution::redistributeLevel");
  CH_TIMER("EBMassRedistribution::redistributeLevel::irreg_cells", t1);

  CH_assert(m_isDefined);
  CH_assert(a_phi.isDefined());
  CH_assert(a_deltaM.isDefined());
  CH_assert(a_deltaM.disjointBoxLayout() == m_eblg.getDBL());
  CH_assert(a_phi.disjointBoxLayout() == m_eblg.getDBL());
  CH_assert(a_phi.nComp() > a_variables.end());
  CH_assert(a_deltaM.nComp() > a_variables.end());

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  LevelData<EBCellFAB>& levelBuffer = m_levelBuffer;

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const BaseIVFAB<Real>&       deltaM   = a_deltaM[din];
      const BaseIVFAB<VoFStencil>& stencils = m_redistStencilsLevel[din];

      EBCellFAB& buffer = levelBuffer[din];
      buffer.setVal(0.0);

      // Apply stencil into buffer.
      CH_START(t1);
      VoFIterator& vofit = m_vofit[din];
      for (vofit.reset(); vofit.ok(); ++vofit) {
        const VolIndex&   vof      = vofit();
        const VoFStencil& stencil  = stencils(vof, 0);
        const Real&       massDiff = deltaM(vof, ivar);

        for (int i = 0; i < stencil.size(); i++) {
          buffer(stencil.vof(i), 0) += a_scale * stencil.weight(i) * massDiff;
        }
      }
      CH_STOP(t1);
    }

    // Increment a_phi by the result.
    const Interval srcInterv = Interval(0, 0);
    const Interval dstInterv = Interval(ivar, ivar);

    levelBuffer.copyTo(srcInterv, a_phi, dstInterv, m_levelCopier, EBAddOp());
  }
}

void
EBMassRedistribution::redistributeFine(LevelData<EBCellFAB>&             a_phiFine,
                                       const LevelData<BaseIVFAB<Real>>& a_deltaM,
                                       const Real&                       a_scaleFine,
                                       const Interval&                   a_variables) const noexcept
{
  CH_TIMERS("EBMassRedistribution::redistributeFine");
  CH_TIMER("EBMassRedistribution::redistributeFine::irreg_cells", t1);

  CH_assert(m_isDefined);
  CH_assert(m_hasFine);
  CH_assert(a_phiFine.isDefined());
  CH_assert(a_deltaM.isDefined());
  CH_assert(a_deltaM.disjointBoxLayout() == m_eblg.getDBL());
  CH_assert(a_phiFine.disjointBoxLayout() == m_eblgFine.getDBL());
  CH_assert(a_phiFine.nComp() > a_variables.end());
  CH_assert(a_deltaM.nComp() > a_variables.end());

  const DisjointBoxLayout& dblFine = m_eblgRefined.getDBL();
  const DataIterator&      ditFine = dblFine.dataIterator();
  const int                nbox    = ditFine.size();

  LevelData<EBCellFAB>& fineBuffer = m_fineBuffer;

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = ditFine[mybox];

      const BaseIVFAB<Real>&       deltaM   = a_deltaM[din];
      const BaseIVFAB<VoFStencil>& stencils = m_redistStencilsFine[din];

      EBCellFAB& buffer = fineBuffer[din];
      buffer.setVal(0.0);

      // Apply stencil into buffer.
      CH_START(t1);
      VoFIterator& vofit = m_vofit[din];
      for (vofit.reset(); vofit.ok(); ++vofit) {
        const VolIndex&   vof      = vofit();
        const VoFStencil& stencil  = stencils(vof, 0);
        const Real&       massDiff = deltaM(vof, ivar);

        for (int i = 0; i < stencil.size(); i++) {
          buffer(stencil.vof(i), 0) += a_scaleFine * stencil.weight(i) * massDiff;
        }
      }
      CH_STOP(t1);
    }

    // Increment a_phi by the result.
    const Interval srcInterv = Interval(0, 0);
    const Interval dstInterv = Interval(ivar, ivar);

    fineBuffer.copyTo(srcInterv, a_phiFine, dstInterv, m_fineCopier, EBAddOp());
  }
}

#include <CD_NamespaceFooter.H>
