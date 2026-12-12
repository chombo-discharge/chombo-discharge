/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBCoarseToFineInterp.cpp
 * @brief  Implementation of EBCoarseToFineInterp.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <iterator>
#include <limits>

// Chombo includes
#include <CH_Timer.H>
#include <EBCellFactory.H>
#include <BaseIVFactory.H>

// Our includes
#include <CD_EBCoarseToFineInterp.H>
#include <CD_VofUtils.H>
#include <CD_BoxLoops.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

EBCoarseToFineInterp::EBCoarseToFineInterp() noexcept : m_isDefined(false)
{
  CH_TIME("EBCoarseToFineInterp::EBCoarseToFineInterp(weak)");
}

EBCoarseToFineInterp::EBCoarseToFineInterp(const EBLevelGrid&                                            a_eblgFine,
                                           const EBLevelGrid&                                            a_eblgCoFi,
                                           const EBLevelGrid&                                            a_eblgCoar,
                                           const RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>& a_finerVoFs,
                                           const int&                                                    a_refRat,
                                           const RealVect&                                               a_dxCoar,
                                           const RealVect& a_probLo) noexcept
{
  CH_TIME("EBCoarseToFineInterp::EBCoarseToFineInterp(full)");

  this->define(a_eblgFine, a_eblgCoFi, a_eblgCoar, a_finerVoFs, a_refRat, a_dxCoar, a_probLo);
}

EBCoarseToFineInterp::~EBCoarseToFineInterp() noexcept = default;

void
EBCoarseToFineInterp::define(const EBLevelGrid&                                            a_eblgFine,
                             const EBLevelGrid&                                            a_eblgCoFi,
                             const EBLevelGrid&                                            a_eblgCoar,
                             const RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>& a_finerVoFs,
                             const int&                                                    a_refRat,
                             const RealVect&                                               a_dxCoar,
                             const RealVect&                                               a_probLo) noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::define");
  CH_TIMER("EBCoarseToFineInterp::define::define_ebpwlfineinterp", t0);
  CH_TIMER("EBCoarseToFineInterp::define::define_buffers", t1);

  CH_assert(a_refRat > 1);

  m_refRat    = a_refRat;
  m_dxCoar    = a_dxCoar;
  m_probLo    = a_probLo;
  m_eblgFine  = a_eblgFine;
  m_eblgCoar  = a_eblgCoar;
  m_eblgCoFi  = a_eblgCoFi;
  m_finerVoFs = a_finerVoFs;
  m_cellCopiers.clear();

  CH_assert(!(m_finerVoFs.isNull()));

  CH_START(t1);

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DisjointBoxLayout& dblCoFi = m_eblgCoFi.getDBL();

  // Define the irreg data holder.
  LayoutData<IntVectSet> irregFine(dblFine);
  LayoutData<IntVectSet> irregCoar(dblCoFi);

  m_fineVoFs.define(dblFine);
  m_coarVoFs.define(dblFine);

  const DataIterator& dit  = dblFine.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box& fineBox = m_eblgFine.getDBL()[din];
    const Box& coarBox = m_eblgCoFi.getDBL()[din];

    const EBISBox& fineEBISBox = m_eblgFine.getEBISL()[din];
    const EBISBox& coarEBISBox = m_eblgCoFi.getEBISL()[din];

    irregFine[din] = fineEBISBox.getIrregIVS(fineBox);
    irregCoar[din] = coarEBISBox.getIrregIVS(coarBox);

    m_fineVoFs[din].define(irregFine[din], fineEBISBox.getEBGraph());
    m_coarVoFs[din].define(coarEBISBox.getIrregIVS(coarBox), coarEBISBox.getEBGraph());
  }

  m_irregCoFi.define(m_eblgCoFi.getDBL(), 1, IntVect::Zero, BaseIVFactory<Real>(m_eblgCoFi.getEBISL(), irregCoar));
  m_areaWeights.define(m_eblgFine.getDBL(), 1, IntVect::Zero, BaseIVFactory<Real>(m_eblgFine.getEBISL(), irregFine));
  m_volumeWeights.define(m_eblgFine.getDBL(), 1, IntVect::Zero, BaseIVFactory<Real>(m_eblgFine.getEBISL(), irregFine));
  CH_STOP(t1);

  this->defineWeights();

  m_isDefined = true;
}

void
EBCoarseToFineInterp::defineWeights() noexcept
{
  CH_TIME("EBCoarseToFineInterp::defineWeights");

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DataIterator&      ditFine = dblFine.dataIterator();

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const Real areaFactor   = std::pow(m_refRat, SpaceDim - 1);
  const Real volumeFactor = std::pow(m_refRat, SpaceDim);

  const int nbox = ditFine.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = ditFine[mybox];

    const EBISBox& ebisBoxFine = ebislFine[din];
    const EBISBox& ebisBoxCoar = ebislCoar[din];

    BaseIVFAB<Real>& volumeWeights = m_volumeWeights[din];
    BaseIVFAB<Real>& areaWeights   = m_areaWeights[din];

    volumeWeights.setVal(0.0);
    areaWeights.setVal(0.0);

    auto kernel = [&](const VolIndex& fineVoF) -> void {
      // TLDR: We want refRat^(D-1) * coarArea/fineArea. We take the finer VoFs of the coarse VoF (which also gives
      // regular cells) but that won't matter because they don't have a boundary area. We do it similarly for the volume
      // fractions.

      const VolIndex         coarVoF  = ebislFine.coarsen(fineVoF, m_refRat, din);
      const Vector<VolIndex> fineVoFs = VofUtils::getStoredFinerVoFs(coarVoF,
                                                                     ebisBoxCoar,
                                                                     (*m_finerVoFs)[din],
                                                                     m_refRat);

      Real fineVolume = 0.0;
      Real fineArea   = 0.0;

      const Real coarVolume = ebisBoxCoar.volFrac(coarVoF);
      const Real coarArea   = ebisBoxCoar.bndryArea(coarVoF);

      // the finer cells' measures relative to the coarse cell's, weighted by their radii in an axisymmetric build
      for (int i = 0; i < fineVoFs.size(); i++) {
        const Real weight = Measure::radiusRatio(fineVoFs[i].gridIndex(),
                                                 coarVoF.gridIndex(),
                                                 m_refRat,
                                                 m_dxCoar,
                                                 m_probLo);

        fineArea += weight * ebisBoxFine.bndryArea(fineVoFs[i]);
        fineVolume += weight * ebisBoxFine.volFrac(fineVoFs[i]);
      }

      if (fineArea > 0.0) {
        areaWeights(fineVoF, 0) = areaFactor * coarArea / fineArea;
      }

      if (fineVolume > 0.0) {
        volumeWeights(fineVoF, 0) = volumeFactor * coarVolume / fineVolume;
      }
    };

    BoxLoops::loop(m_fineVoFs[din], kernel);
  }
}

void
EBCoarseToFineInterp::interpolate(LevelData<EBCellFAB>&             a_fineData,
                                  const LevelData<EBCellFAB>&       a_coarData,
                                  const Interval&                   a_variables,
                                  const EBCoarseToFineInterp::Type& a_interpType) const noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::interpolate(LD<EBCellFAB>)");
  CH_TIMER("EBCoarseToFineInterp::interpolate(LD<EBCellFAB>)::interpolate", t1);

  CH_assert(m_isDefined);
  CH_assert(a_fineData.nComp() > a_variables.end());
  CH_assert(a_coarData.nComp() > a_variables.end());

  const DisjointBoxLayout& dblCoFi = m_eblgCoFi.getDBL();
  const DataIterator&      ditCoFi = dblCoFi.dataIterator();

  LevelData<EBCellFAB> m_coFiData(m_eblgCoFi.getDBL(), 1, IntVect::Unit, EBCellFactory(m_eblgCoFi.getEBISL()));

  // Define the copier that we need if we don't already have it.
  auto cellCopierIt = std::find_if(m_cellCopiers.begin(),
                                   m_cellCopiers.end(),
                                   [&](const std::pair<IntVect, Copier>& a_entry) {
                                     return a_entry.first == a_coarData.ghostVect();
                                   });

  if (cellCopierIt == m_cellCopiers.end()) {
    m_cellCopiers.emplace_back(a_coarData.ghostVect(), Copier());

    cellCopierIt = std::prev(m_cellCopiers.end());

    cellCopierIt->second.define(a_coarData.disjointBoxLayout(), m_eblgCoFi.getDBL(), m_coFiData.ghostVect());
  }

  Copier& cellCopier = cellCopierIt->second;

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {
    const Interval srcInterv = Interval(ivar, ivar);
    const Interval dstInterv = Interval(0, 0);

    a_coarData.copyTo(srcInterv, m_coFiData, dstInterv, cellCopier);

    CH_START(t1);
    const int nbox = ditCoFi.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = ditCoFi[mybox];

      switch (a_interpType) {
      case EBCoarseToFineInterp::Type::PWC: {
        this->interpolatePWC(a_fineData[din], m_coFiData[din], din, ivar, 0);

        break;
      }
      case EBCoarseToFineInterp::Type::ConservativePWC: {
        this->interpolateConservativePWC(a_fineData[din], m_coFiData[din], din, ivar, 0);

        break;
      }
      case EBCoarseToFineInterp::Type::ConservativeMinMod: {
        this->interpolateConservativeSlope(a_fineData[din], m_coFiData[din], din, ivar, 0, SlopeLimiter::MinMod);

        break;
      }
      case EBCoarseToFineInterp::Type::ConservativeMonotonizedCentral: {
        this->interpolateConservativeSlope(a_fineData[din],
                                           m_coFiData[din],
                                           din,
                                           ivar,
                                           0,
                                           SlopeLimiter::MonotonizedCentral);

        break;
      }
      default: {
        MayDay::Error("EBCoarseToFineInterp::interpolate - logic bust. Interpolation type not supported");

        break;
      }
      }
    }
    CH_STOP(t1);
  }
}

void
EBCoarseToFineInterp::interpolate(LevelData<BaseIVFAB<Real>>&       a_fineData,
                                  const LevelData<BaseIVFAB<Real>>& a_coarData,
                                  const Interval&                   a_variables,
                                  const EBCoarseToFineInterp::Type& a_interpType) const noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::interpolate(LD<BaseIVFAB<Real>>)");
  CH_TIMER("EBCoarseToFineInterp::define_buffer", t1);
  CH_TIMER("EBCoarseToFineInterp::copyTo", t2);

  CH_assert(m_isDefined);
  CH_assert(a_fineData.nComp() > a_variables.end());
  CH_assert(a_coarData.nComp() > a_variables.end());

  const DisjointBoxLayout& dblCoFi = m_eblgCoFi.getDBL();
  const DataIterator&      ditCoFi = dblCoFi.dataIterator();

  if (!(m_ebCopier.isDefined())) {
    m_ebCopier.define(a_coarData.disjointBoxLayout(), dblCoFi);
  }

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {
    CH_START(t1);
    a_coarData.copyTo(Interval(ivar, ivar), m_irregCoFi, Interval(0, 0), m_ebCopier);
    CH_STOP(t1);

    const int nbox = ditCoFi.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = ditCoFi[mybox];

      switch (a_interpType) {
      case EBCoarseToFineInterp::Type::PWC: {
        this->interpolatePWC(a_fineData[din], m_irregCoFi[din], din, ivar, 0);

        break;
      }
      case EBCoarseToFineInterp::Type::ConservativePWC: {
        this->interpolateConservativePWC(a_fineData[din], m_irregCoFi[din], din, ivar, 0);

        break;
      }
      default: {
        MayDay::Error(
          "EBCoarseToFineInterp::interpolate(LD<BaseIVFAB<Real>) - logic bust. Interpolation type not supported");

        break;
      }
      }
    }
  }
}

void
EBCoarseToFineInterp::interpolatePWC(EBCellFAB&       a_fineData,
                                     const EBCellFAB& a_coarData,
                                     const DataIndex& a_dit,
                                     const int&       a_fineVar,
                                     const int&       a_coarVar) const noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::interpolatePWC(EBCellFAB)");
  CH_TIMER("EBCoarseToFineInterp::regular_regrid", t1);
  CH_TIMER("EBCoarseToFineInterp::irregular_regrid", t2);

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DisjointBoxLayout& dblCoar = m_eblgCoFi.getDBL();

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const Box coarBox = dblCoar[a_dit];
  const Box refiBox = Box(IntVect::Zero, (m_refRat - 1) * IntVect::Unit);

  const EBISBox&                     ebisBoxCoar = ebislCoar[a_dit];
  const BaseIVFAB<Vector<VolIndex>>& finerVoFs   = (*m_finerVoFs)[a_dit];

  FArrayBox&       fineDataReg = a_fineData.getFArrayBox();
  const FArrayBox& coarDataReg = a_coarData.getFArrayBox();

  // Regular kernel. Set the fine data equal to the coarse data.
  // Not auto-vectorizable: this is a piecewise-constant coarse->fine broadcast that scatters each
  // coarse value to a strided block of fine cells (the inner refinement-box loop), so the writes are
  // non-contiguous.
  auto regularKernel = [&](const IntVect& coarIV) -> void {
    const Real& coarVal = coarDataReg(coarIV, a_coarVar);

#if CH_SPACEDIM == 3
    for (int k = refiBox.smallEnd(2); k <= refiBox.bigEnd(2); k++) {
#endif
      for (int j = refiBox.smallEnd(1); j <= refiBox.bigEnd(1); j++) {
        for (int i = refiBox.smallEnd(0); i <= refiBox.bigEnd(0); i++) {
          const IntVect fineIV = m_refRat * coarIV + IntVect(D_DECL(i, j, k));

          fineDataReg(fineIV, a_fineVar) = coarVal;
        }
      }
#if CH_SPACEDIM == 3
    }
#endif
  };

  // Cut-cell kernel. This runs over all cut cells (not just multiply-cut ones): the iterator is over
  // coarse VoFs, and a single-valued coarse cell may refine to a multi-valued fine cell that the
  // regular single-valued kernel above cannot set, so singly-cut coarse cells cannot be skipped.
  auto irregularKernel = [&](const VolIndex& coarVoF) -> void {
    const Vector<VolIndex> fineVoFs = VofUtils::getStoredFinerVoFs(coarVoF, ebisBoxCoar, finerVoFs, m_refRat);

    for (int i = 0; i < fineVoFs.size(); i++) {
      a_fineData(fineVoFs[i], a_fineVar) = a_coarData(coarVoF, a_coarVar);
    }
  };

  CH_START(t1);
  BoxLoops::loop<D_DECL(1, 1, 1)>(coarBox, regularKernel);
  CH_STOP(t1);

  CH_START(t2);
  BoxLoops::loop(m_coarVoFs[a_dit], irregularKernel);
  CH_STOP(t2);
}

void
EBCoarseToFineInterp::interpolateConservativePWC(EBCellFAB&       a_fineData,
                                                 const EBCellFAB& a_coarData,
                                                 const DataIndex& a_dit,
                                                 const int&       a_fineVar,
                                                 const int&       a_coarVar) const noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::interpolateConservativePWC(EBCellFAB)");
  CH_TIMER("EBCoarseToFineInterp::regular_regrid", t1);
  CH_TIMER("EBCoarseToFineInterp::irregular_regrid", t2);

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DisjointBoxLayout& dblCoar = m_eblgCoFi.getDBL();

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const Box fineBox = dblFine[a_dit];

  const BaseIVFAB<Real>& volumeFactor = m_volumeWeights[a_dit];

  FArrayBox&       fineDataReg = a_fineData.getFArrayBox();
  const FArrayBox& coarDataReg = a_coarData.getFArrayBox();

  // Regular kernel. Set the fine data equal to the coarse data.
  // Not auto-vectorizable: the coarse data is gathered through coarsen(fineIV, m_refRat), which is a
  // non-contiguous (broadcast) read and involves floor-division branches.
  auto regularKernel = [&](const IntVect& fineIV) -> void {
    const IntVect coarIV = coarsen(fineIV, m_refRat);

    fineDataReg(fineIV, a_fineVar) = coarDataReg(coarIV, a_coarVar);
  };

  // Cut-cell kernel. This must run over all cut cells (not just multiply-cut ones): it applies a
  // conservative volume-fraction weighting that differs from the plain copy in the regular kernel
  // above, so the regular kernel does not produce the correct value on singly-cut cells.
  auto irregularKernel = [&](const VolIndex& fineVoF) -> void {
    const VolIndex& coarVoF = ebislFine.coarsen(fineVoF, m_refRat, a_dit);

    a_fineData(fineVoF, a_fineVar) = volumeFactor(fineVoF, 0) * a_coarData(coarVoF, a_coarVar);
  };

  CH_START(t1);
  BoxLoops::loop<D_DECL(1, 1, 1)>(fineBox, regularKernel);
  CH_STOP(t1);

  CH_START(t2);
  BoxLoops::loop(m_fineVoFs[a_dit], irregularKernel);
  CH_STOP(t2);

#ifndef NDEBUG
  this->checkConservation(a_fineData, a_coarData, a_dit, a_fineVar, a_coarVar);
#endif
}

void
EBCoarseToFineInterp::interpolateConservativeSlope(EBCellFAB&          a_fineData,
                                                   const EBCellFAB&    a_coarData,
                                                   const DataIndex&    a_dit,
                                                   const int&          a_fineVar,
                                                   const int&          a_coarVar,
                                                   const SlopeLimiter& a_limiter) const noexcept
{
  CH_TIMERS("EBCoarseToFineInterp::interpolateConservativeSlope(EBCellFAB)");
  CH_TIMER("EBCoarseToFineInterp::slopes_interior", t1);
  CH_TIMER("EBCoarseToFineInterp::extrap_regular", t2);
  CH_TIMER("EBCoarseToFineInterp::constant_term_reg", t3);
  CH_TIMER("EBCoarseToFineInterp::irreg_interp", t4);

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();
  const DisjointBoxLayout& dblCoar = m_eblgCoFi.getDBL();

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const ProblemDomain& domainCoar = m_eblgCoar.getDomain();

  const EBISBox& ebisBoxCoar = ebislCoar[a_dit];

  const Box coarBox = dblCoar[a_dit];
  const Box fineBox = dblFine[a_dit];

  const BaseIVFAB<Real>& volumeFactor = m_volumeWeights[a_dit];

  FArrayBox&       fineDataReg = a_fineData.getFArrayBox();
  const FArrayBox& coarDataReg = a_coarData.getFArrayBox();

  // Set to zero because we increment below.
  a_fineData.setVal(0.0);

  // Compute the slopes.
  EBCellFAB  slopes(ebisBoxCoar, coarBox, 1);
  FArrayBox& slopesReg = slopes.getFArrayBox();
  slopes.setVal(0.0);

  // Various slope definitions.
  auto minmod = [](const Real& dwl, const Real& dwr) -> Real {
    Real slope = 0.0;

    if (dwl * dwr > 0.0) {
      slope = std::abs(dwl) < std::abs(dwr) ? dwl : dwr;
    }
    return slope;
  };

  auto mc = [](const Real& dwl, const Real& dwr) -> Real {
    Real slope = 0.0;

    if (dwl * dwr > 0.0) {
      const Real dwc = dwl + dwr;
      const Real sgn = Real((dwc > 0.0) - (dwc < 0.0));

      slope = sgn * std::min(0.5 * std::abs(dwc), 2.0 * std::min(std::abs(dwl), std::abs(dwr)));
    }

    return slope;
  };

  auto superbee = [](const Real& dwl, const Real& dwr) -> Real {
    // Nested (captureless) minmod so that superbee itself remains captureless and converts to a
    // function pointer.
    const auto minmod = [](const Real& a, const Real& b) -> Real {
      Real s = 0.0;
      if (a * b > 0.0) {
        s = std::abs(a) < std::abs(b) ? a : b;
      }
      return s;
    };

    Real slope = 0.0;

    if (dwl * dwr > 0.0) {
      const Real s1 = minmod(dwl, 2 * dwr);
      const Real s2 = minmod(dwr, 2 * dwl);

      if (s1 * s2 > 0.0) {
        slope = std::abs(s1) > std::abs(s2) ? s1 : s2;
      }
    }

    return slope;
  };

  // Select the slope limiter once (a function pointer, rather than wrapping the whole kernel in a
  // per-cell std::function). The limiters above are captureless lambdas, which convert to a function
  // pointer with signature Real(const Real&, const Real&).
  Real (*limiter)(const Real&, const Real&) = nullptr;
  switch (a_limiter) {
  case SlopeLimiter::MinMod: {
    limiter = minmod;

    break;
  }
  case SlopeLimiter::MonotonizedCentral: {
    limiter = mc;

    break;
  }
  case SlopeLimiter::Superbee: {
    limiter = superbee;

    break;
  }
  default: {
    MayDay::Error("EBCoarseToFineInterp::interpolateConservativeSlope - logic bust 1");

    break;
  }
  }

  // Compute slopes in every direction. Slopes in boundary cells are zero (because what would they be?). And in
  // cut-cells we set slopes to zero (because I don't know how to combine hard conservation with slope extrapolation!).
  for (int dir = 0; dir < SpaceDim; dir++) {
    const IntVect shift = BASISV(dir);

    const Box interiorCells = grow(grow(coarBox, 1) & domainCoar, -1);

    // Define the regular grid kernel. Using a direct lambda (with the limiter as a function pointer)
    // avoids the per-cell std::function indirection.
    // Not auto-vectorizable: the slope limiter introduces data-dependent control flow.
    auto interiorKernel = [&](const IntVect& iv) -> void {
      const Real dwl = coarDataReg(iv, a_coarVar) - coarDataReg(iv - shift, a_coarVar);
      const Real dwr = coarDataReg(iv + shift, a_coarVar) - coarDataReg(iv, a_coarVar);

      slopesReg(iv, 0) = limiter(dwl, dwr);
    };

    // Reset slopes in cut-cells because we can't extrapolate inside of them.
    auto resetSlopeIrreg = [&](const VolIndex& coarVoF) -> void {
      slopes(coarVoF, 0) = 0.0;
    };

    // Apply slopes in the fine-grid interior cells.
    // Not auto-vectorizable: the coarse slope is gathered through coarsen(fineIV, m_refRat), which is
    // a non-contiguous (broadcast) read and involves floor-division branches.
    auto slopeExtrapRegular = [&](const IntVect& fineIV) -> void {
      const IntVect coarIV = coarsen(fineIV, m_refRat);
      const Real&   slope  = slopesReg(coarIV, 0);
      RealVect      delta  = (RealVect(fineIV) - m_refRat * RealVect(coarIV) + 0.5 * (1.0 - m_refRat)) / m_refRat;

      // In an axisymmetric build the outer finer cells hold more volume, so the slope is taken about the r-weighted
      // mean of the finer cells' centres, which the volumes of the slope's term then sum to zero over.
      if (Measure::axisymmetric && dir == 0) {
        Real mean = 0.0;

        for (int i = 0; i < m_refRat; i++) {
          const IntVect child  = IntVect(D_DECL(m_refRat * coarIV[0] + i, coarIV[1], 0));
          const Real    offset = (static_cast<Real>(i) + 0.5 * (1.0 - m_refRat)) / m_refRat;

          mean += Measure::radiusRatio(child, coarIV, m_refRat, m_dxCoar, m_probLo) * offset;
        }

        delta[0] -= mean / m_refRat;
      }

      fineDataReg(fineIV, a_fineVar) += slope * delta[dir];
    };

    // Compute slopes in interior cells. Crap on boundary and cut-cells.
    // Not auto-vectorizable: the slope-limiter (minmod/superbee/...) introduces data-dependent
    // control flow in the inner loop.
    CH_START(t1);
    BoxLoops::loop<D_DECL(1, 1, 1)>(interiorCells, interiorKernel);
    BoxLoops::loop(m_coarVoFs[a_dit], resetSlopeIrreg);
    CH_STOP(t1);

    CH_START(t2);
    BoxLoops::loop<D_DECL(1, 1, 1)>(fineBox, slopeExtrapRegular);
    CH_STOP(t2);
  }

  // Add in the constant term.
  // Not auto-vectorizable: the coarse data is gathered through coarsen(fineIV, m_refRat), which is a
  // non-contiguous (broadcast) read and involves floor-division branches.
  auto regularConstantTerm = [&](const IntVect& fineIV) {
    const IntVect coarIV = coarsen(fineIV, m_refRat);

    fineDataReg(fineIV, a_fineVar) += coarDataReg(coarIV, a_coarVar);
  };

  // Reset irregular cells, using hard conservation. This must run over all cut cells (not just
  // multiply-cut ones): it overwrites them with the conservative volume-fraction-weighted value,
  // which differs from the slope-interpolated value the regular kernels accumulated above.
  auto irregularInterp = [&](const VolIndex& fineVoF) {
    const VolIndex coarVoF = ebislFine.coarsen(fineVoF, m_refRat, a_dit);

    a_fineData(fineVoF, a_fineVar) = volumeFactor(fineVoF, 0) * a_coarData(coarVoF, a_coarVar);
  };

  CH_START(t3);
  BoxLoops::loop<D_DECL(1, 1, 1)>(fineBox, regularConstantTerm);
  CH_STOP(t3);

  CH_START(t4);
  BoxLoops::loop(m_fineVoFs[a_dit], irregularInterp);
  CH_STOP(t4);

#ifndef NDEBUG
  this->checkConservation(a_fineData, a_coarData, a_dit, a_fineVar, a_coarVar);
#endif
}

void
EBCoarseToFineInterp::interpolatePWC(BaseIVFAB<Real>&       a_fineData,
                                     const BaseIVFAB<Real>& a_coarData,
                                     const DataIndex&       a_dit,
                                     const int&             a_fineVar,
                                     const int&             a_coarVar) const noexcept
{
  CH_TIME("EBCoarseToFineInterp::interpolatePWC(BaseIVFAB<Real>)");

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const EBISBox& fineEBISBox = ebislFine[a_dit];
  const EBISBox& coarEBISBox = ebislCoar[a_dit];

  auto kernel = [&](const VolIndex& fineVoF) -> void {
    const VolIndex coarVoF = ebislFine.coarsen(fineVoF, m_refRat, a_dit);

    CH_assert(coarEBISBox.isIrregular(coarVoF.gridIndex()));
    CH_assert(fineEBISBox.isIrregular(fineVoF.gridIndex()));

    a_fineData(fineVoF, a_fineVar) = a_coarData(coarVoF, a_coarVar);
  };

  BoxLoops::loop(m_fineVoFs[a_dit], kernel);
}

void
EBCoarseToFineInterp::interpolateConservativePWC(BaseIVFAB<Real>&       a_fineData,
                                                 const BaseIVFAB<Real>& a_coarData,
                                                 const DataIndex&       a_dit,
                                                 const int&             a_fineVar,
                                                 const int&             a_coarVar) const noexcept
{
  CH_TIME("EBCoarseToFineInterp::interpolateConservativePWC(BaseIVFAB<Real>)");

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const EBISLayout& ebislFine = m_eblgFine.getEBISL();
  const EBISLayout& ebislCoar = m_eblgCoFi.getEBISL();

  const EBISBox& fineEBISBox = ebislFine[a_dit];
  const EBISBox& coarEBISBox = ebislCoar[a_dit];

  const BaseIVFAB<Real>& weights = m_areaWeights[a_dit];

  auto kernel = [&](const VolIndex& fineVoF) -> void {
    const VolIndex coarVoF = ebislFine.coarsen(fineVoF, m_refRat, a_dit);

    CH_assert(coarEBISBox.isIrregular(coarVoF.gridIndex()));
    CH_assert(fineEBISBox.isIrregular(fineVoF.gridIndex()));

    a_fineData(fineVoF, a_fineVar) = a_coarData(coarVoF, a_coarVar) * weights(fineVoF, 0);
  };

  BoxLoops::loop(m_fineVoFs[a_dit], kernel);

#ifndef NDEBUG
  this->checkConservation(a_fineData, a_coarData, a_dit, a_fineVar, a_coarVar);
#endif
}

void
EBCoarseToFineInterp::checkConservation(const EBCellFAB& a_fineData,
                                        const EBCellFAB& a_coarData,
                                        const DataIndex& a_dit,
                                        const int        a_fineVar,
                                        const int        a_coarVar) const noexcept
{
  CH_TIME("EBCoarseToFineInterp::checkConservation(EBCellFAB)");

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const Box fineBox = m_eblgFine.getDBL()[a_dit];
  const Box coarBox = m_eblgCoFi.getDBL()[a_dit];

  const EBISBox& ebisBoxFine = m_eblgFine.getEBISL()[a_dit];
  const EBISBox& ebisBoxCoar = m_eblgCoFi.getEBISL()[a_dit];

  const FArrayBox& fineDataReg = a_fineData.getFArrayBox();
  const FArrayBox& coarDataReg = a_coarData.getFArrayBox();

  Real sumCoar = 0.0;
  Real sumFine = 0.0;

  // Not a vectorization target: checkConservation is only called under #ifndef NDEBUG (debug builds),
  // where the SIMD pragma is disabled anyway. These are isRegular-guarded reductions.
  auto regCoar = [&](const IntVect& iv) -> void {
    if (ebisBoxCoar.isRegular(iv)) {
      sumCoar += coarDataReg(iv, a_coarVar);
    }
  };
  auto regFine = [&](const IntVect& iv) -> void {
    if (ebisBoxFine.isRegular(iv)) {
      sumFine += Measure::radiusRatio(iv, coarsen(iv, m_refRat), m_refRat, m_dxCoar, m_probLo) *
                 fineDataReg(iv, a_fineVar);
    }
  };
  auto irregCoar = [&](const VolIndex& coarVoF) -> void {
    sumCoar += ebisBoxCoar.volFrac(coarVoF) * a_coarData(coarVoF, a_coarVar);
  };
  auto irregFine = [&](const VolIndex& fineVoF) -> void {
    sumFine += Measure::radiusRatio(fineVoF.gridIndex(),
                                    coarsen(fineVoF.gridIndex(), m_refRat),
                                    m_refRat,
                                    m_dxCoar,
                                    m_probLo) *
               ebisBoxFine.volFrac(fineVoF) * a_fineData(fineVoF, a_fineVar);
  };

  BoxLoops::loop<D_DECL(1, 1, 1)>(coarBox, regCoar);
  BoxLoops::loop<D_DECL(1, 1, 1)>(fineBox, regFine);
  BoxLoops::loop(m_coarVoFs[a_dit], irregCoar);
  BoxLoops::loop(m_fineVoFs[a_dit], irregFine);

  sumCoar *= std::pow(m_refRat, SpaceDim);

  const Real delta = std::abs(sumCoar - sumFine);
  const Real eps   = std::numeric_limits<Real>::epsilon();

  // Issue an error message if we did not conserve. Try to guard against false negatives by some more
  // thorough evaluations of round-off errors.
  if (delta > eps && std::max(std::abs(sumCoar), std::abs(sumFine)) > eps &&
      delta / std::abs(std::max(sumCoar, sumFine)) > 1.E-10) {

    const std::string baseErr = "EBCoarseToFineInterp::checkConservation(EBCellFAB) - did not conserve = ";
    std::cout << baseErr << sumFine << "\t" << sumCoar << endl;
  }
}

void
EBCoarseToFineInterp::checkConservation(const BaseIVFAB<Real>& a_fineData,
                                        const BaseIVFAB<Real>& a_coarData,
                                        const DataIndex&       a_dit,
                                        const int              a_fineVar,
                                        const int              a_coarVar) const noexcept
{
  CH_TIME("EBCoarseToFineInterp::checkConservation(EBCellFAB)");

  CH_assert(a_fineData.nComp() > a_fineVar);
  CH_assert(a_coarData.nComp() > a_coarVar);

  const EBISBox& ebisBoxFine = m_eblgFine.getEBISL()[a_dit];
  const EBISBox& ebisBoxCoar = m_eblgCoFi.getEBISL()[a_dit];

  Real sumCoar = 0.0;
  Real sumFine = 0.0;

  auto irregCoar = [&](const VolIndex& coarVoF) -> void {
    sumCoar += ebisBoxCoar.bndryArea(coarVoF) * a_coarData(coarVoF, a_coarVar);
  };
  auto irregFine = [&](const VolIndex& fineVoF) -> void {
    sumFine += Measure::radiusRatio(fineVoF.gridIndex(),
                                    coarsen(fineVoF.gridIndex(), m_refRat),
                                    m_refRat,
                                    m_dxCoar,
                                    m_probLo) *
               ebisBoxFine.bndryArea(fineVoF) * a_fineData(fineVoF, a_fineVar);
  };

  BoxLoops::loop(m_coarVoFs[a_dit], irregCoar);
  BoxLoops::loop(m_fineVoFs[a_dit], irregFine);

  sumCoar *= std::pow(m_refRat, SpaceDim - 1);

  const Real delta = std::abs(sumCoar - sumFine);
  const Real eps   = std::numeric_limits<Real>::epsilon();

  // Issue an error message if we did not conserve. Try to guard against false negatives by some more
  // thorough evaluations of round-off errors.
  if (delta > eps && std::max(std::abs(sumCoar), std::abs(sumFine)) > eps &&
      delta / std::abs(std::max(sumCoar, sumFine)) > 1.E-10) {

    const std::string baseErr = "EBCoarseToFineInterp::checkConservation(BaseIVFAB) - did not conserve = ";
    std::cout << baseErr << sumFine << "\t" << sumCoar << endl;
  }
}

#include <CD_NamespaceFooter.H>
