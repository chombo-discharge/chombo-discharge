/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBGhostCellInterpolator.cpp
 * @brief  Implementation of CD_EBGhostCellInterpolator.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>
#include <IntVectSet.H>
#include <EBCellFactory.H>
#include <EBAlias.H>
#include <NeighborIterator.H>

// Our includes
#include <CD_EBGhostCellInterpolator.H>
#include <CD_BoxLoops.H>
#include <CD_NamespaceHeader.H>

EBGhostCellInterpolator::EBGhostCellInterpolator() noexcept : m_isDefined(false)
{
  CH_TIME("EBGhostCellInterpolator::EBGhostCellInterpolator(weak)");
}

EBGhostCellInterpolator::EBGhostCellInterpolator(const EBLevelGrid& a_eblgFine,
                                                 const EBLevelGrid& a_eblgCoFi,
                                                 const EBLevelGrid& a_eblgCoar,
                                                 const IntVect&     a_ghostVector,
                                                 const int          a_refRat,
                                                 const int          a_ghostCF) noexcept
{
  CH_TIME("EBGhostCellInterpolator::EBGhostCellInterpolator(strong)");

  this->define(a_eblgFine, a_eblgCoFi, a_eblgCoar, a_ghostVector, a_refRat, a_ghostCF);
}

EBGhostCellInterpolator::~EBGhostCellInterpolator() noexcept
{
  CH_TIME("EBGhostCellInterpolator::~EBGhostCellInterpolator");
}

void
EBGhostCellInterpolator::define(const EBLevelGrid& a_eblgFine,
                                const EBLevelGrid& a_eblgCoFi,
                                const EBLevelGrid& a_eblgCoar,
                                const IntVect&     a_ghostVector,
                                const int          a_refRat,
                                const int          a_ghostCF) noexcept
{
  CH_TIME("EBGhostCellInterpolator::define()");

  CH_assert(a_ghostCF >= 0);
  CH_assert(a_refRat >= 2);

  m_eblgFine    = a_eblgFine;
  m_eblgCoFi    = a_eblgCoFi;
  m_eblgCoar    = a_eblgCoar;
  m_ghostVector = a_ghostVector;
  m_refRat      = a_refRat;
  m_ghostCF     = a_ghostCF;

  this->defineGhostRegions();
  this->defineBuffers();

  m_isDefined = true;
}

void
EBGhostCellInterpolator::defineGhostRegions() noexcept
{
  CH_TIME("EBGhostCellInterpolator::defineGhostRegions");

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DisjointBoxLayout& dblCoar = m_eblgCoFi.getDBL();

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const ProblemDomain& domainFine = m_eblgFine.getDomain();

  const DataIterator dit = dblFine.dataIterator();

  m_regularGhostRegions.define(dblFine);
  m_fineIrregCells.define(dblFine);
  m_coarIrregCells.define(dblCoar);
  m_coarIrregSlopes.define(dblCoar);
  m_coarIrregNeighbors.define(dblCoar);
  m_coarsenedFineGhosts.define(dblCoar);

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box fineCellBox = dblFine[din];

    const EBISBox& fineEBISBox = ebislFine[din];
    const EBISBox& coarEBISBox = ebislCoar[din];

    const EBGraph& fineGraph = fineEBISBox.getEBGraph();
    const EBGraph& coarGraph = coarEBISBox.getEBGraph();

    IntVectSet fineIrregIVS;
    IntVectSet coarIrregIVS;

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {

        // Compute the layer of ghost cells on the lo/hi side for this patch. Note that
        // we need to grow the ghosted box in directions orthogonal to 'dir' because we
        // also do the corner ghost cells.
        IntVectSet cfivs = IntVectSet(adjCellBox(fineCellBox, dir, sit(), m_ghostCF));
        for (int otherDir = 0; otherDir < SpaceDim; otherDir++) {
          if (otherDir != dir) {
            cfivs.grow(otherDir, m_ghostCF);
          }
        }
        cfivs &= domainFine;

        NeighborIterator nit(dblFine);
        for (nit.begin(din); nit.ok(); ++nit) {
          cfivs -= dblFine[nit()];
        }
        cfivs.recalcMinBox();

        const Box fineGhostBox = cfivs.minBox();
        const Box coarGhostBox = coarsen(fineGhostBox, m_refRat);

        const IntVectSet coarIVS = coarEBISBox.getIrregIVS(coarGhostBox);
        const IntVectSet fineIVS = refine(coarIVS, m_refRat) & cfivs;

        coarIrregIVS |= coarIVS;
        fineIrregIVS |= fineIVS;

        m_regularGhostRegions[din].emplace(std::make_pair(dir, sit()), fineGhostBox);
      }
    }

    m_fineIrregCells[din].define(fineIrregIVS, fineGraph);
    m_coarIrregCells[din].define(coarIrregIVS, coarGraph);
    m_coarIrregSlopes[din].define(coarIrregIVS, coarGraph, SpaceDim);
    m_coarIrregNeighbors[din].define(coarIrregIVS, coarGraph, 2 * SpaceDim);
    m_coarsenedFineGhosts[din].define(fineIrregIVS, fineGraph, 1);

    // The neighbors of the coarse cut cells across their low and high faces, used for the slopes. A cell has a
    // neighbor in a direction if it has exactly one face on that side and does not lie on the domain boundary.
    const Box coarDomainBox = m_eblgCoFi.getDomain().domainBox();

    for (VoFIterator vofit(m_coarIrregCells[din]); vofit.ok(); ++vofit) {
      const VolIndex& coarVoF = vofit();
      const IntVect   iv      = coarVoF.gridIndex();

      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          const int  comp     = (sit() == Side::Lo) ? 2 * dir : 2 * dir + 1;
          const bool onDomain = (sit() == Side::Lo) ? (iv[dir] == coarDomainBox.smallEnd(dir))
                                                    : (iv[dir] == coarDomainBox.bigEnd(dir));

          VoFStencil& neighbor = m_coarIrregNeighbors[din](coarVoF, comp);

          neighbor.clear();

          if ((coarEBISBox.numFaces(coarVoF, dir, sit()) == 1) && !onDomain) {
            const Vector<FaceIndex> faces = coarEBISBox.getFaces(coarVoF, dir, sit());

            neighbor.add(faces[0].getVoF(sit()), 1.0);
          }
        }
      }
    }

    // Go through the cut-cell ghost cells and coarsen them.
    for (VoFIterator vofit(m_fineIrregCells[din]); vofit.ok(); ++vofit) {
      const VolIndex& fineVoF = vofit();
      const VolIndex& coarVoF = ebislFine.coarsen(fineVoF, m_refRat, din);

      m_coarsenedFineGhosts[din](fineVoF, 0) = coarVoF;
    }
  }
}

void
EBGhostCellInterpolator::defineBuffers() noexcept
{
  CH_TIME("EBGhostCellInterpolator::defineBuffers");

  m_copier.define(m_eblgCoar.getDBL(), m_eblgCoFi.getDBL(), m_ghostCF * IntVect::Unit);

  // SpaceDim components covers every caller on the hot path; interpolate() falls back to a local buffer for
  // the rare wider call.
  m_coarsenedFineData.define(m_eblgCoFi.getDBL(),
                             SpaceDim,
                             m_ghostCF * IntVect::Unit,
                             EBCellFactory(m_eblgCoFi.getEBISL()));
}

void
EBGhostCellInterpolator::interpolate(LevelData<EBCellFAB>&       a_phiFine,
                                     const LevelData<EBCellFAB>& a_phiCoar,
                                     const Interval              a_variables,
                                     const Type                  a_interpType) const noexcept
{
  CH_TIMERS("EBGhostCellInterpolator::interpolate(LD<EBCellFAB>");
  CH_TIMER("EBGhostCellInterpolator::interpolate(LD<EBCellFAB>::buffer_define", t1);
  CH_TIMER("EBGhostCellInterpolator::interpolate(LD<EBCellFAB>::copy_exchange", t2);
  CH_TIMER("EBGhostCellInterpolator::interpolate(LD<EBCellFAB>::interp_cells", t3);

  CH_assert(m_isDefined);
  CH_assert(a_phiFine.nComp() > a_variables.end());
  CH_assert(a_phiCoar.nComp() > a_variables.end());
  CH_assert(a_phiFine.nComp() == a_phiCoar.nComp());

  const int numVars = a_variables.size();

  // The member buffer holds SpaceDim components, which covers every caller on the hot path. A call that asks
  // for more -- physics plot variables, whose count comes from the user's model -- takes a local buffer, so
  // the resident footprint stays bounded while every call still fetches its variables in one round trip.
  const bool wideCall = numVars > m_coarsenedFineData.nComp();

  LevelData<EBCellFAB> wideBuffer;

  CH_START(t1);
  if (wideCall) {
    wideBuffer.define(m_eblgCoFi.getDBL(), numVars, m_ghostCF * IntVect::Unit, EBCellFactory(m_eblgCoFi.getEBISL()));
  }
  CH_STOP(t1);

  LevelData<EBCellFAB>& phiCoFi = wideCall ? wideBuffer : m_coarsenedFineData;

  // Fetch all the coarse-grid variables in one round trip rather than one per variable.
  CH_START(t2);
  a_phiCoar.copyTo(a_variables, phiCoFi, Interval(0, numVars - 1), m_copier);
  CH_STOP(t2);

  // Fill invalid regions.
  const DataIterator dit = m_eblgFine.getDBL().dataIterator();

  const int nbox = dit.size();

  CH_START(t3);
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       phiFine = a_phiFine[din];
    const EBCellFAB& phiCoar = phiCoFi[din];

    FArrayBox&       phiFineReg = phiFine.getFArrayBox();
    const FArrayBox& phiCoarReg = phiCoar.getFArrayBox();

    // Storage for grid slopes, shared by the variables.
    FArrayBox slopes(phiCoarReg.box(), 1);

    for (int icomp = a_variables.begin(); icomp <= a_variables.end(); icomp++) {
      const int coarComp = icomp - a_variables.begin();

      this->interpolateRegular(phiFineReg, phiCoarReg, din, icomp, coarComp, a_interpType, slopes);
      this->interpolateIrregular(phiFine, phiCoar, din, icomp, coarComp, a_interpType);
    }
  }
  CH_STOP(t3);
}

void
EBGhostCellInterpolator::interpolateRegular(FArrayBox&       a_phiFine,
                                            const FArrayBox& a_phiCoar,
                                            const DataIndex& a_dit,
                                            const int        a_fineVar,
                                            const int        a_coarVar,
                                            const Type       a_interpType,
                                            FArrayBox&       a_slopes) const noexcept
{
  CH_TIMERS("EBGhostCellInterpolator::interpolateRegular");
  CH_TIMER("EBGhostCellInterpolator::interpolateRegular::set_fine_to_coar", t1);
  CH_TIMER("EBGhostCellInterpolator::interpolateRegular::compute_slopes", t2);
  CH_TIMER("EBGhostCellInterpolator::interpolateRegular::apply_slopes", t3);

  CH_assert(a_phiFine.nComp() > a_fineVar);
  CH_assert(a_phiCoar.nComp() > a_coarVar);

  const ProblemDomain& domainCoar = m_eblgCoFi.getDomain();

  CH_assert(a_slopes.box() == a_phiCoar.box());

  FArrayBox& slopes = a_slopes;

  // Interpolate on all coarse-fine interface sides.
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      const Box interpBox = m_regularGhostRegions[a_dit].at(std::make_pair(dir, sit()));

      // Kernel for setting phiFine = phiCoar in the ghost cells.
      // Not auto-vectorizable: the coarse data is gathered through coarsen(fineIV, m_refRat), which is
      // a non-contiguous (broadcast) read and involves floor-division branches.
      auto regSetFineToCoar = [&](const IntVect fineIV) -> void {
        const IntVect coarIV = coarsen(fineIV, m_refRat);

        a_phiFine(fineIV, a_fineVar) = a_phiCoar(coarIV, a_coarVar);
      };

      // Set phiFine = phiCoar
      CH_START(t1);
      BoxLoops::loop<D_DECL(1, 1, 1)>(interpBox, regSetFineToCoar);
      CH_STOP(t1);

      // Add contributions from slopes.
      const bool doSlopes = a_interpType != EBGhostCellInterpolator::Type::PWC;

      if (doSlopes) {
        for (int slopeDir = 0; slopeDir < SpaceDim; slopeDir++) {
          const IntVect s = BASISV(slopeDir);

          // Select the slope limiter once (a function pointer, rather than wrapping the whole kernel
          // in a per-cell std::function). All limiters share the signature Real(const Real&, const Real&).
          Real (*limiter)(const Real&, const Real&) = nullptr;
          switch (a_interpType) {
          case EBGhostCellInterpolator::Type::MinMod: {
            limiter = &EBGhostCellInterpolator::minmod;

            break;
          }
          case EBGhostCellInterpolator::Type::MonotonizedCentral: {
            limiter = &EBGhostCellInterpolator::monotonizedCentral;

            break;
          }
          case EBGhostCellInterpolator::Type::Superbee: {
            limiter = &EBGhostCellInterpolator::superbee;

            break;
          }
          default: {
            MayDay::Error("EBGhostCellInterpolator::interpolate(EBCellFAB) - logic bust");
          }
          }

          // Compute the (limited) slope in this direction on the coarse grid. Using a direct lambda
          // (with the limiter as a function pointer) avoids the per-cell std::function indirection.
          // Not auto-vectorizable: per-cell domain-boundary checks (domainCoar.contains) and the
          // slope limiter introduce data-dependent control flow.
          auto regularSlopeKernel = [&](const IntVect& iv) -> void {
            const Real dwl = a_phiCoar(iv, a_coarVar) - a_phiCoar(iv - s, a_coarVar);
            const Real dwr = a_phiCoar(iv + s, a_coarVar) - a_phiCoar(iv, a_coarVar);

            const bool hasLo = domainCoar.contains(iv - s);
            const bool hasHi = domainCoar.contains(iv + s);

            if (hasLo && hasHi) {
              slopes(iv, 0) = limiter(dwl, dwr);
            }
            else if (hasLo && !hasHi) {
              slopes(iv, 0) = dwl;
            }
            else if (!hasLo && hasHi) {
              slopes(iv, 0) = dwr;
            }
            else {
              slopes(iv, 0) = 0.0;
            }
          };

          // Kernel for adding in slope limiter.
          // Not auto-vectorizable: the coarse slope is gathered through coarsen(fineIV, m_refRat),
          // which is a non-contiguous (broadcast) read and involves floor-division branches.
          auto addRegularSlopeContribution = [&](const IntVect& fineIV) -> void {
            const IntVect  coarIV = coarsen(fineIV, m_refRat);
            const RealVect delta = (RealVect(fineIV) - m_refRat * RealVect(coarIV) + 0.5 * (1.0 - m_refRat)) / m_refRat;

            a_phiFine(fineIV, a_fineVar) += slopes(coarIV, 0) * delta[slopeDir];
          };

          // Compute slopes and add contributions into phiFine.
          const Box coarsenedInterpBox = coarsen(interpBox, m_refRat);

          CH_START(t2);
          BoxLoops::loop<D_DECL(1, 1, 1)>(coarsenedInterpBox, regularSlopeKernel);
          CH_STOP(t2);

          CH_START(t3);
          BoxLoops::loop<D_DECL(1, 1, 1)>(interpBox, addRegularSlopeContribution);
          CH_STOP(t3);
        }
      }
    }
  }
}

void
EBGhostCellInterpolator::interpolateIrregular(EBCellFAB&       a_phiFine,
                                              const EBCellFAB& a_phiCoar,
                                              const DataIndex& a_dit,
                                              const int        a_fineVar,
                                              const int        a_coarVar,
                                              const Type       a_interpType) const noexcept
{
  CH_TIMERS("EBGhostCellInterpolator::interpolateIrregular(EBCellFAB)");
  CH_TIMER("EBGhostCellInterpolator::interpolateIrregular(EBCellFAB)::compute_slopes", t1);
  CH_TIMER("EBGhostCellInterpolator::interpolateIrregular(EBCellFAB)::apply_slopes", t2);

  CH_assert(a_phiFine.nComp() > a_fineVar);
  CH_assert(a_phiCoar.nComp() > a_coarVar);

  VoFIterator&     vofitCoar = m_coarIrregCells[a_dit];
  VoFIterator&     vofitFine = m_fineIrregCells[a_dit];
  BaseIVFAB<Real>& slopes    = m_coarIrregSlopes[a_dit];

  const BaseIVFAB<VoFStencil>& neighbors = m_coarIrregNeighbors[a_dit];

  const BaseIVFAB<VolIndex>& coarsenedFineVoFs = m_coarsenedFineGhosts[a_dit];

  // Compute slopes in each direction.
  for (int dir = 0; dir < SpaceDim; dir++) {
    auto computeIrregSlopes = [&](const VolIndex& coarVoF) -> void {
      // Neighbors across the low and high faces, found in define().
      const VoFStencil& neighborLeft = neighbors(coarVoF, 2 * dir);
      const VoFStencil& neighborRigh = neighbors(coarVoF, 2 * dir + 1);

      const bool hasFacesLeft = neighborLeft.size() > 0;
      const bool hasFacesRigh = neighborRigh.size() > 0;

      Real dwl = 0.0;
      Real dwr = 0.0;

      Real phiLeft = 0.0;
      Real phiRigh = 0.0;

      // Compute left and right slope
      if (hasFacesLeft) {
        phiLeft = a_phiCoar(neighborLeft.vof(0), a_coarVar);
        dwl     = a_phiCoar(coarVoF, a_coarVar) - phiLeft;
      }
      if (hasFacesRigh) {
        phiRigh = a_phiCoar(neighborRigh.vof(0), a_coarVar);
        dwr     = phiRigh - a_phiCoar(coarVoF, a_coarVar);
      }

      if (!hasFacesLeft && hasFacesRigh) {
        dwl = dwr;
      }
      else if (hasFacesLeft && !hasFacesRigh) {
        dwr = dwl;
      }

      // Limit the slopes.
      switch (a_interpType) {
      case EBGhostCellInterpolator::Type::PWC: {
        slopes(coarVoF, dir) = 0.0;

        break;
      }
      case EBGhostCellInterpolator::Type::MinMod: {
        slopes(coarVoF, dir) = ChomboDischarge::EBGhostCellInterpolator::minmod(dwl, dwr);

        break;
      }
      case EBGhostCellInterpolator::Type::MonotonizedCentral: {
        slopes(coarVoF, dir) = ChomboDischarge::EBGhostCellInterpolator::monotonizedCentral(dwl, dwr);

        break;
      }
      case EBGhostCellInterpolator::Type::Superbee: {
        slopes(coarVoF, dir) = superbee(dwl, dwr);

        break;
      }
      }
    };

    CH_START(t1);
    BoxLoops::loop(vofitCoar, computeIrregSlopes);
    CH_STOP(t1);
  }

  // Apply interpolation.
  auto applySlopes = [&](const VolIndex& fineVoF) -> void {
    const VolIndex& coarVoF = coarsenedFineVoFs(fineVoF, 0);

    const IntVect fineIV = fineVoF.gridIndex();
    const IntVect coarIV = coarVoF.gridIndex();

    const RealVect delta = (RealVect(fineIV) - m_refRat * RealVect(coarIV) + 0.5 * (1.0 - m_refRat)) / m_refRat;

    a_phiFine(fineVoF, a_fineVar) = a_phiCoar(coarVoF, a_coarVar);
    for (int dir = 0; dir < SpaceDim; dir++) {
      a_phiFine(fineVoF, a_fineVar) += slopes(coarVoF, dir) * delta[dir];
    }
  };
  CH_START(t2);
  BoxLoops::loop(vofitFine, applySlopes);
  CH_STOP(t2);
}

Real
EBGhostCellInterpolator::minmod(const Real& dwl, const Real& dwr) noexcept
{
  Real slope = 0.0;

  if (dwl * dwr > 0.0) {
    slope = std::abs(dwl) < std::abs(dwr) ? dwl : dwr;
  }

  return slope;
}

Real
EBGhostCellInterpolator::superbee(const Real& dwl, const Real& dwr) noexcept
{
  Real slope = 0.0;

  if (dwl * dwr > 0.0) {
    const Real s1 = ChomboDischarge::EBGhostCellInterpolator::minmod(dwl, 2 * dwr);
    const Real s2 = ChomboDischarge::EBGhostCellInterpolator::minmod(dwr, 2 * dwl);

    if (s1 * s2 > 0.0) {
      slope = std::abs(s1) > std::abs(s2) ? s1 : s2;
    }
  }

  return slope;
}

Real
EBGhostCellInterpolator::monotonizedCentral(const Real& dwl, const Real& dwr) noexcept
{
  Real slope = 0.0;

  if (dwl * dwr > 0.0) {
    const Real dwc = dwl + dwr;
    const Real sgn = Real((dwc > 0.0) - (dwc < 0.0));

    slope = sgn * std::min(0.5 * std::abs(dwc), 2.0 * std::min(std::abs(dwl), std::abs(dwr)));
  }

  return slope;
}

#include <CD_NamespaceFooter.H>
