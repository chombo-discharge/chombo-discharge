/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MFHelmholtzOp.cpp
 * @brief  Implementation of CD_MFHelmholtzOp.H
 * @author Robert Marskar
 */

// Std includes
#include <chrono>
#include <cmath>
#include <vector>

// Chombo includes
#include <ParmParse.H>
#include <CH_Timer.H>
#include <EBLevelDataOps.H>

// Our includes
#include <CD_Timer.H>
#include <CD_MFHelmholtzOp.H>
#include <CD_MultifluidAlias.H>
#include <CD_DataOps.H>
#include <CD_ParallelOps.H>
#include <CD_BoxLoops.H>
#include <CD_NamespaceHeader.H>

constexpr int MFHelmholtzOp::m_comp;
constexpr int MFHelmholtzOp::m_nComp;

MFHelmholtzOp::MFHelmholtzOp(const Location::Cell                             a_dataLocation,
                             const MFLevelGrid&                               a_mflgFine,
                             const MFLevelGrid&                               a_mflg,
                             const MFLevelGrid&                               a_mflgCoFi,
                             const MFLevelGrid&                               a_mflgCoar,
                             const MFLevelGrid&                               a_mflgCoarMG,
                             const MFMultigridInterpolator&                   a_interpolator,
                             const MFReflux&                                  a_fluxReg,
                             const MFCoarAve&                                 a_coarAve,
                             const Vector<RefCountedPtr<EBMGRestrict>>&       a_restrictOps,
                             const Vector<RefCountedPtr<EBMGProlong>>&        a_prolongOps,
                             const Vector<RefCountedPtr<EBMGRestrict>>&       a_restrictOpsMG,
                             const Vector<RefCountedPtr<EBMGProlong>>&        a_prolongOpsMG,
                             const RefCountedPtr<LevelData<BaseFab<bool>>>&   a_validCells,
                             const RefCountedPtr<MFHelmholtzDomainBCFactory>& a_domainBcFactory,
                             const RefCountedPtr<MFHelmholtzEBBCFactory>&     a_ebBcFactory,
                             const RefCountedPtr<MFHelmholtzJumpBCFactory>&   a_jumpBcFactory,
                             const RealVect&                                  a_probLo,
                             const Real&                                      a_dx,
                             const int&                                       a_refToFine,
                             const int&                                       a_refToCoar,
                             const bool&                                      a_hasFine,
                             const bool&                                      a_hasCoar,
                             const bool&                                      a_hasMGObjects,
                             const bool&                                      a_isMGOperator,
                             const Real&                                      a_alpha,
                             const Real&                                      a_beta,
                             const RefCountedPtr<LevelData<MFCellFAB>>&       a_Acoef,
                             const RefCountedPtr<LevelData<MFFluxFAB>>&       a_Bcoef,
                             const RefCountedPtr<LevelData<MFBaseIVFAB>>&     a_BcoefIrreg,
                             const IntVect&                                   a_ghostPhi,
                             const IntVect&                                   a_ghostRhs,
                             const int&                                       a_jumpOrder,
                             const int&                                       a_jumpWeight,
                             const int&                                       a_preCondSmooth,
                             const Smoother&                                  a_relaxType,
                             const Real&                                      a_relaxFactor,
                             const int&                                       a_chebyOrder,
                             const Real&                                      a_chebyEigRatio,
                             const int&                                       a_rasInnerSweeps,
                             const bool                                       a_refluxFree)
{
  CH_TIME("MFHelmholtzOp::MFHelmholtzOp(...)");

  CH_assert(!a_Acoef.isNull());
  CH_assert(!a_Bcoef.isNull());
  CH_assert(!a_BcoefIrreg.isNull());

  m_dataLocation     = a_dataLocation;
  m_mflg             = a_mflg;
  m_validCells       = a_validCells;
  m_numPhases        = m_mflg.numPhases();
  m_multifluid       = m_numPhases > 1;
  m_hasMGObjects     = a_hasMGObjects;
  m_refToCoar        = a_refToCoar;
  m_smoother         = a_relaxType;
  m_hasCoar          = a_hasCoar;
  m_hasFine          = a_hasFine;
  m_Acoef            = a_Acoef;
  m_Bcoef            = a_Bcoef;
  m_BcoefIrreg       = a_BcoefIrreg;
  m_ghostPhi         = a_ghostPhi;
  m_ghostRhs         = a_ghostRhs;
  m_numSmoothPreCond = a_preCondSmooth;

  if (a_hasCoar) {
    m_mflgCoFi = a_mflgCoFi;
    m_mflgCoar = a_mflgCoar;
  }

  if (m_hasFine) {
    m_coarAve = a_coarAve;
  }

  m_interpolator = a_interpolator;
  m_exchangeCopier.exchangeDefine(m_mflg.getGrids(), a_ghostPhi);

  if (m_hasMGObjects) {
    m_mflgCoarMG = a_mflgCoarMG;
  }

  EBArith::getMultiColors(m_colors);

  // Instantiate jump bc object.
  const int ghostCF = a_hasCoar ? a_interpolator.getGhostCF() : 1;

  m_jumpBC = a_jumpBcFactory->create(m_dataLocation,
                                     m_mflg,
                                     a_BcoefIrreg,
                                     m_validCells,
                                     a_dx,
                                     a_jumpOrder,
                                     a_jumpWeight,
                                     a_jumpOrder,
                                     ghostCF,
                                     a_ghostPhi);

  // Make the operators on eachphase.
  for (int iphase = 0; iphase < m_numPhases; iphase++) {
    const EBLevelGrid& eblg = a_mflg.getEBLevelGrid(iphase);
    EBLevelGrid        dummy;
    EBLevelGrid        eblgFine   = a_hasFine ? a_mflgFine.getEBLevelGrid(iphase) : dummy;
    EBLevelGrid        eblgCoFi   = a_hasCoar ? a_mflgCoFi.getEBLevelGrid(iphase) : dummy;
    EBLevelGrid        eblgCoar   = a_hasCoar ? a_mflgCoar.getEBLevelGrid(iphase) : dummy;
    EBLevelGrid        eblgCoarMG = a_hasMGObjects ? a_mflgCoarMG.getEBLevelGrid(iphase) : dummy;

    RefCountedPtr<EBMultigridInterpolator> interpolator = RefCountedPtr<EBMultigridInterpolator>(nullptr);
    RefCountedPtr<EBReflux>                fluxRegister = RefCountedPtr<EBReflux>(nullptr);
    RefCountedPtr<EBCoarAve>               coarsener    = RefCountedPtr<EBCoarAve>(nullptr);
    RefCountedPtr<EBMGRestrict>            restrictOp   = RefCountedPtr<EBMGRestrict>(nullptr);
    RefCountedPtr<EBMGProlong>             prolongOp    = RefCountedPtr<EBMGProlong>(nullptr);
    RefCountedPtr<EBMGRestrict>            restrictOpMG = RefCountedPtr<EBMGRestrict>(nullptr);
    RefCountedPtr<EBMGProlong>             prolongOpMG  = RefCountedPtr<EBMGProlong>(nullptr);

    if (a_hasCoar) {
      restrictOp = a_restrictOps[iphase];
      prolongOp  = a_prolongOps[iphase];
    }

    if (a_hasMGObjects) {
      restrictOpMG = a_restrictOpsMG[iphase];
      prolongOpMG  = a_prolongOpsMG[iphase];
    }

    if (!a_isMGOperator) {
      if (a_hasFine) {
        fluxRegister = a_fluxReg.getFluxRegPointer(iphase);
      }

      coarsener = a_coarAve.getAveOp(iphase);

      if (a_hasCoar) {
        interpolator = a_interpolator.getInterpolator(iphase);
      }
    }

    auto domainBC = a_domainBcFactory->create(iphase);
    auto ebBC     = a_ebBcFactory->create(iphase, m_jumpBC);

    // Alias the multifluid-coefficients onto a single phase.
    RefCountedPtr<LevelData<EBCellFAB>>       Acoef = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());
    RefCountedPtr<LevelData<EBFluxFAB>>       Bcoef = RefCountedPtr<LevelData<EBFluxFAB>>(new LevelData<EBFluxFAB>());
    RefCountedPtr<LevelData<BaseIVFAB<Real>>> BcoefIrreg = RefCountedPtr<LevelData<BaseIVFAB<Real>>>(
      new LevelData<BaseIVFAB<Real>>());

    MultifluidAlias::aliasMF(*Acoef, iphase, *a_Acoef);
    MultifluidAlias::aliasMF(*Bcoef, iphase, *a_Bcoef);
    MultifluidAlias::aliasMF(*BcoefIrreg, iphase, *a_BcoefIrreg);

    EBHelmholtzOp::Smoother ebHelmRelax;

    switch (a_relaxType) {
    case MFHelmholtzOp::Smoother::PointJacobi: {
      ebHelmRelax = EBHelmholtzOp::Smoother::PointJacobi;

      break;
    }
    case MFHelmholtzOp::Smoother::GauSaiRedBlack: {
      ebHelmRelax = EBHelmholtzOp::Smoother::GauSaiRedBlack;

      break;
    }
    case MFHelmholtzOp::Smoother::GauSaiMultiColor: {
      ebHelmRelax = EBHelmholtzOp::Smoother::GauSaiMultiColor;

      break;
    }
    case MFHelmholtzOp::Smoother::Chebyshev: {
      ebHelmRelax = EBHelmholtzOp::Smoother::Chebyshev;

      break;
    }
    case MFHelmholtzOp::Smoother::RestrictedAdditiveSchwarz: {
      ebHelmRelax = EBHelmholtzOp::Smoother::RestrictedAdditiveSchwarz;

      break;
    }
    default: {
      MayDay::Error("MFHelmholtzOp::MFHelmholtzOp - unsupported relaxation method requested");

      break;
    }
    }

    RefCountedPtr<EBHelmholtzOp> oper = RefCountedPtr<EBHelmholtzOp>(new EBHelmholtzOp(m_dataLocation,
                                                                                       eblgFine,
                                                                                       eblg,
                                                                                       eblgCoFi,
                                                                                       eblgCoar,
                                                                                       eblgCoarMG,
                                                                                       m_validCells,
                                                                                       interpolator,
                                                                                       fluxRegister,
                                                                                       coarsener,
                                                                                       restrictOp,
                                                                                       prolongOp,
                                                                                       restrictOpMG,
                                                                                       prolongOpMG,
                                                                                       domainBC,
                                                                                       ebBC,
                                                                                       a_probLo,
                                                                                       a_dx,
                                                                                       a_refToFine,
                                                                                       a_refToCoar,
                                                                                       a_hasFine,
                                                                                       a_hasCoar,
                                                                                       a_hasMGObjects,
                                                                                       a_alpha,
                                                                                       a_beta,
                                                                                       Acoef,
                                                                                       Bcoef,
                                                                                       BcoefIrreg,
                                                                                       a_ghostPhi,
                                                                                       a_ghostRhs,
                                                                                       ebHelmRelax,
                                                                                       a_relaxFactor,
                                                                                       a_chebyOrder,
                                                                                       a_chebyEigRatio,
                                                                                       a_rasInnerSweeps,
                                                                                       a_refluxFree));

    m_helmOps.insert({iphase, oper});
  }
}

MFHelmholtzOp::~MFHelmholtzOp()
{
  CH_TIME("MFHelmholtzOp()::~MFHelmholtzOp()");

  m_helmOps.clear();
}

void
MFHelmholtzOp::setAcoAndBco(const RefCountedPtr<LevelData<MFCellFAB>>&   a_Acoef,
                            const RefCountedPtr<LevelData<MFFluxFAB>>&   a_Bcoef,
                            const RefCountedPtr<LevelData<MFBaseIVFAB>>& a_BcoefIrreg)
{
  CH_TIME("MFHelmholtzOp::setAcoAndBco");

  // The single-phase operators already hold aliases of the coefficients if these are the coefficients they were given
  // before.
  const bool sameCoefficients = (a_Acoef.getRefToThePointer() == m_Acoef.getRefToThePointer()) &&
                                (a_Bcoef.getRefToThePointer() == m_Bcoef.getRefToThePointer()) &&
                                (a_BcoefIrreg.getRefToThePointer() == m_BcoefIrreg.getRefToThePointer());

  // The multiphase kernels read the coefficients through these.
  m_Acoef      = a_Acoef;
  m_Bcoef      = a_Bcoef;
  m_BcoefIrreg = a_BcoefIrreg;

  // Make the operators on eachphase.
  for (int iphase = 0; iphase < m_numPhases; iphase++) {
    const RefCountedPtr<EBHelmholtzOp>& helmOp = m_helmOps.at(iphase);

    if (sameCoefficients) {
      helmOp->setAcoAndBco(helmOp->getAcoef(), helmOp->getBcoef(), helmOp->getBcoefIrreg());
    }
    else {

      // Alias the multifluid-coefficients onto a single phase.
      RefCountedPtr<LevelData<EBCellFAB>>       Acoef = RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>());
      RefCountedPtr<LevelData<EBFluxFAB>>       Bcoef = RefCountedPtr<LevelData<EBFluxFAB>>(new LevelData<EBFluxFAB>());
      RefCountedPtr<LevelData<BaseIVFAB<Real>>> BcoefIrreg = RefCountedPtr<LevelData<BaseIVFAB<Real>>>(
        new LevelData<BaseIVFAB<Real>>());

      MultifluidAlias::aliasMF(*Acoef, iphase, *a_Acoef);
      MultifluidAlias::aliasMF(*Bcoef, iphase, *a_Bcoef);
      MultifluidAlias::aliasMF(*BcoefIrreg, iphase, *a_BcoefIrreg);

      helmOp->setAcoAndBco(Acoef, Bcoef, BcoefIrreg);
    }
  }

  // Jump BC object also needs to update coefficients.
  m_jumpBC->setBco(a_BcoefIrreg);
}

const RefCountedPtr<LevelData<MFCellFAB>>&
MFHelmholtzOp::getAcoef()
{
  return m_Acoef;
}

const RefCountedPtr<LevelData<MFFluxFAB>>&
MFHelmholtzOp::getBcoef()
{
  return m_Bcoef;
}

const RefCountedPtr<LevelData<MFBaseIVFAB>>&
MFHelmholtzOp::getBcoefIrreg()
{
  return m_BcoefIrreg;
}

void
MFHelmholtzOp::setJump(RefCountedPtr<LevelData<BaseIVFAB<Real>>>& a_jump)
{
  CH_TIME("MFHelmholtzOp::setJump");

  m_jump = a_jump;
}

int
MFHelmholtzOp::refToCoarser()
{
  CH_TIME("MFHelmholtzOp::refToCoarser");

  return m_refToCoar;
}

void
MFHelmholtzOp::setAlphaAndBeta(const Real& a_alpha, const Real& a_beta)
{
  CH_TIME("MFHelmholtzOp::setAlphaAndBeta");

  for (auto& op : m_helmOps) {
    op.second->setAlphaAndBeta(a_alpha, a_beta);
  }
}

void
MFHelmholtzOp::divideByIdentityCoef(LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::divideByIdentityCoef");

  LevelData<EBCellFAB> rhs;

  for (auto& op : m_helmOps) {
    MultifluidAlias::aliasMF(rhs, op.first, a_rhs);

    op.second->divideByIdentityCoef(rhs);
  }
}

void
MFHelmholtzOp::applyOpNoBoundary(LevelData<MFCellFAB>& a_ans, const LevelData<MFCellFAB>& a_phi)
{
  CH_TIME("MFHelmholtzOp::applyOpNoBoundary");

  LevelData<EBCellFAB> ans;
  LevelData<EBCellFAB> phi;

  for (auto& op : m_helmOps) {
    MultifluidAlias::aliasMF(ans, op.first, a_ans);
    MultifluidAlias::aliasMF(phi, op.first, a_phi);

    op.second->applyOpNoBoundary(ans, phi);
  }
}

void
MFHelmholtzOp::fillGrad(const LevelData<MFCellFAB>& a_phi)
{
  CH_TIME("MFHelmholtzOp::fillGrad(LD<MFCellFAB>)");

  LevelData<EBCellFAB> phi;

  for (auto& op : m_helmOps) {
    MultifluidAlias::aliasMF(phi, op.first, a_phi);

    op.second->fillGrad(phi);
  }
}

void
MFHelmholtzOp::getFlux(MFFluxFAB& /*a_flux*/,
                       const LevelData<MFCellFAB>& /*a_data*/,
                       const Box& /*a_grid*/,
                       const DataIndex& /*a_dit*/,
                       Real /*a_scale*/)
{
  MayDay::Warning("MFHelmholtzOp::getFlux - not implemented (yet)");
}

void
MFHelmholtzOp::incr(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs, Real a_scale)
{
  CH_TIME("MFHelmholtzOp::incr");

  DataOps::incr(a_lhs, a_rhs, a_scale);
}

void
MFHelmholtzOp::scale(LevelData<MFCellFAB>& a_lhs, const Real& a_scale)
{
  CH_TIME("MFHelmholtzOp::scale");

  DataOps::scale(a_lhs, a_scale);
}

void
MFHelmholtzOp::setToZero(LevelData<MFCellFAB>& a_lhs)
{
  CH_TIME("MFHelmholtzOp::setToZero)");

  DataOps::setValue(a_lhs, 0.0);
}

void
MFHelmholtzOp::assign(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::assign");

  a_rhs.copyTo(a_lhs);
}

void
MFHelmholtzOp::assignCopier(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs, const Copier& a_copier)
{
  CH_TIME("MFHelmholtzOp::assignCopier");

  a_rhs.copyTo(a_lhs, a_copier);
}

void
MFHelmholtzOp::assignLocal(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::assignLocal");

  a_rhs.localCopyTo(a_lhs);
}

void
MFHelmholtzOp::buildCopier(Copier& a_copier, const LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::buildCopier");

  a_copier.define(a_rhs.disjointBoxLayout(), a_lhs.disjointBoxLayout(), a_lhs.ghostVect());
}

Real
MFHelmholtzOp::norm(const LevelData<MFCellFAB>& a_lhs, int a_order)
{
  CH_TIME("MFHelmholtzOp::norm");

  Real norm = 0.0;
  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> lhs;

    MultifluidAlias::aliasMF(lhs, op.first, a_lhs);

    const Real curNorm = op.second->norm(lhs, a_order);

    norm = std::max(norm, curNorm);
  }

  return norm;
}

Real
MFHelmholtzOp::dotProduct(const LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::dotProduct)");

  Real sumKappaXY = 0.0;
  Real sumVolume  = 0.0;

  const DisjointBoxLayout& dbl  = a_lhs.disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : sumKappaXY, sumVolume)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const Box        cellBox = dbl[din];
    const MFCellFAB& lhs     = a_lhs[din];

    for (int i = 0; i < lhs.numPhases(); i++) {
      const EBCellFAB& X = a_lhs[din].getPhase(i);
      const EBCellFAB& Y = a_rhs[din].getPhase(i);

      const FArrayBox& regX = X.getFArrayBox();
      const FArrayBox& regY = Y.getFArrayBox();

      const EBISBox& ebisbox = X.getEBISBox();

      // Not auto-vectorizable: the per-cell isRegular() guard is one blocker, but even a guard-free
      // rewrite would not vectorize -- this is an FP sum-reduction, and GCC will not reassociate the
      // running sum without -fassociative-math/-ffast-math, which this project deliberately does not set.
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisbox.isRegular(iv)) {
          sumKappaXY += regX(iv, 0) * regY(iv, 0);
          sumVolume += 1.0;
        }
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const Real kappa = ebisbox.volFrac(vof);

        sumKappaXY += kappa * X(vof, 0) * Y(vof, 0);
        sumVolume += kappa;
      };

      const bool isCovered = ebisbox.isAllCovered();
      if (!isCovered) {
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
        BoxLoops::loop(m_helmOps.at(i)->getVofIterIrreg()[din], irregularKernel);
      }
    }
  }

  sumKappaXY = ParallelOps::sum(sumKappaXY);
  sumVolume  = ParallelOps::sum(sumVolume);

  Real dotProd = 0.0;

  if (sumVolume > 0.0) {
    dotProd = sumKappaXY / sumVolume;
  }

  return dotProd;
}

void
MFHelmholtzOp::dotProductMaskedLocal(Real&                           a_sumKappaXY,
                                     Real&                           a_sumVolume,
                                     const LevelData<MFCellFAB>&     a_lhs,
                                     const LevelData<MFCellFAB>&     a_rhs,
                                     const LevelData<BaseFab<bool>>& a_mask,
                                     const bool                      a_needVolume) const noexcept
{
  CH_TIME("MFHelmholtzOp::dotProductMaskedLocal");

  // TLDR: Rank-local (un-reduced) partials for the masked AMR inner product, summed over both phases. The caller
  //       (AMRMultigridKrylovOp) batches the per-level partials into a single MPI reduction; the volume is
  //       geometry-only and is reduced/cached once, so a_needVolume can be false on subsequent calls.

  Real sumKappaXY = 0.0;
  Real sumVolume  = 0.0;

  const DisjointBoxLayout& dbl  = a_lhs.disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : sumKappaXY, sumVolume)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const Box        cellBox = dbl[din];
    const MFCellFAB& lhs     = a_lhs[din];

    const BaseFab<bool>& mask = a_mask[din];

    // The cell mask is shared across phases. Masked cells (covered by a finer level) are kept in the volume
    // normalisation but excluded from the numerator -- matching Chombo's MultilevelLinearOp convention.
    for (int i = 0; i < lhs.numPhases(); i++) {
      const EBCellFAB& X = a_lhs[din].getPhase(i);
      const EBCellFAB& Y = a_rhs[din].getPhase(i);

      const FArrayBox& regX = X.getFArrayBox();
      const FArrayBox& regY = Y.getFArrayBox();

      const EBISBox& ebisbox = X.getEBISBox();

      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisbox.isRegular(iv)) {
          if (a_needVolume) {
            sumVolume += 1.0;
          }
          if (mask(iv, 0)) {
            sumKappaXY += regX(iv, 0) * regY(iv, 0);
          }
        }
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect& iv    = vof.gridIndex();
        const Real     kappa = ebisbox.volFrac(vof);

        if (a_needVolume) {
          sumVolume += kappa;
        }
        if (mask(iv, 0)) {
          sumKappaXY += kappa * X(vof, 0) * Y(vof, 0);
        }
      };

      const bool isCovered = ebisbox.isAllCovered();
      if (!isCovered) {
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
        BoxLoops::loop(m_helmOps.at(i)->getVofIterIrreg()[din], irregularKernel);
      }
    }
  }

  a_sumKappaXY = sumKappaXY;
  a_sumVolume  = sumVolume;
}

void
MFHelmholtzOp::create(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::create");

  Vector<EBISLayout> layouts;
  Vector<int>        comps;
  for (int iphase = 0; iphase < m_numPhases; iphase++) {
    layouts.push_back(m_mflg.getEBLevelGrid(iphase).getEBISL());
    comps.push_back(m_nComp);
  }

  MFCellFactory cellFact(layouts, comps);
  a_lhs.define(m_mflg.getGrids(), m_nComp, a_rhs.ghostVect(), cellFact);
}

void
MFHelmholtzOp::createCoarser(LevelData<MFCellFAB>& a_coarse, const LevelData<MFCellFAB>& a_fine, bool /*a_ghosted*/)
{
  CH_TIME("MFHelmholtzOp::createCoarser");

  Vector<EBISLayout> layouts;
  Vector<int>        comps;
  for (int iphase = 0; iphase < m_numPhases; iphase++) {
    layouts.push_back(m_mflgCoarMG.getEBLevelGrid(iphase).getEBISL());
    comps.push_back(m_nComp);
  }

  MFCellFactory cellFact(layouts, comps);
  a_coarse.define(m_mflgCoarMG.getGrids(), m_nComp, a_fine.ghostVect(), cellFact);
}

void
MFHelmholtzOp::createCoarsened(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs, const int& /*a_refRat*/)
{
  CH_TIME("MFHelmholtzOp::createCoarsened");

  Vector<EBISLayout> layouts;
  Vector<int>        comps;
  for (int iphase = 0; iphase < m_numPhases; iphase++) {
    layouts.push_back(m_mflgCoFi.getEBLevelGrid(iphase).getEBISL());
    comps.push_back(m_nComp);
  }

  MFCellFactory cellFact(layouts, comps);
  a_lhs.define(m_mflgCoFi.getGrids(), m_nComp, a_rhs.ghostVect(), cellFact);
}

void
MFHelmholtzOp::preCond(LevelData<MFCellFAB>& a_corr, const LevelData<MFCellFAB>& a_residual)
{
  CH_TIME("MFHelmholtzOp::preCond");

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> corr;
    LevelData<EBCellFAB> resi;

    MultifluidAlias::aliasMF(corr, op.first, a_corr);
    MultifluidAlias::aliasMF(resi, op.first, a_residual);

    op.second->assignLocal(corr, resi);
    op.second->scaleLocal(corr, op.second->getRelaxationCoeff());
  }

  if (m_numSmoothPreCond > 0) {
    this->relax(a_corr, a_residual, m_numSmoothPreCond);
  }
}

void
MFHelmholtzOp::applyOp(LevelData<MFCellFAB>& a_Lphi, const LevelData<MFCellFAB>& a_phi, bool a_homogeneousPhysBC)
{
  CH_TIME("MFHelmholtzOp::applyOp");

  constexpr bool homogeneousCFBC = true;

  this->applyOp(a_Lphi, a_phi, nullptr, a_homogeneousPhysBC, homogeneousCFBC);
}

void
MFHelmholtzOp::applyOp(LevelData<MFCellFAB>&             a_Lphi,
                       const LevelData<MFCellFAB>&       a_phi,
                       const LevelData<MFCellFAB>* const a_phiCoar,
                       const bool                        a_homogeneousPhysBC,
                       const bool                        a_homogeneousCFBC)
{
  CH_TIME("MFHelmholtzOp::applyOp");

  // We need updated ghost cells since both the operator stencil and the "jump" stencil
  // reach into ghost regions.
  this->exchangeGhost(a_phi);
  this->interpolateCF(a_phi, a_phiCoar, a_homogeneousCFBC);
  this->updateJumpBC(a_phi, a_homogeneousPhysBC);

  // Now apply the operator on each patch.
  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box cellBox = dbl[din];

    for (auto& op : m_helmOps) {
      const int iphase = op.first;

      // Doing the nasty, but applyOp will only monkey with ghost cells in a_phi.
      auto& Lph = a_Lphi[din].getPhase(iphase);
      auto& phi = (EBCellFAB&)a_phi[din].getPhase(iphase);

      const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
      const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
      const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

      op.second->applyOp(Lph, phi, Acoef, Bcoef, BcoefIrreg, cellBox, din, a_homogeneousPhysBC);
    }
  }
}

void
MFHelmholtzOp::interpolateCF(const LevelData<MFCellFAB>& a_phi,
                             const LevelData<MFCellFAB>* a_phiCoar,
                             const bool                  a_homogeneousCF)
{
  CH_TIME("MFHelmholtzOp::interpolateCF");

  // clang-format off
  // TLDR: This is a wrapper for interpolating ghost cells on each phase. The user can put a_homogeneousCF = false if he wants inhomogeneous interpolation. This routine
  //       was written so that we avoid calling Multifluid::aliasMF, since that tends to be expensive to call during every smoothing step.
  // clang-format on

  if (m_hasCoar) {
    if (a_homogeneousCF) {
      // The homogeneous version will be called on every relaxation so we use a format which avoid having to alias data
      // (which can be expensive).
      const DataIterator& dit  = a_phi.dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        for (auto& op : m_helmOps) {
          const int iphase = op.first;

          RefCountedPtr<EBMultigridInterpolator>& phaseInterpolator = m_interpolator.getInterpolator(iphase);

          auto& phi = (EBCellFAB&)a_phi[din].getPhase(iphase);

          phaseInterpolator->coarseFineInterpH(phi, Interval(m_comp, m_comp), din);
        }
      }
    }
    else { // Inhomogeneous coarse-fine is not called as often, so performance is not critical here.
      for (auto& op : m_helmOps) {
        LevelData<EBCellFAB> phi;
        LevelData<EBCellFAB> phiCoar;

        // I will call this an error because there's nothing to interpolate from.
        if (a_phiCoar == nullptr) {
          MayDay::Error(
            "MFHelmholtzOp::interpolateCF -- calling inhomogeneousCFInterp with nullptr coarse is an error.");
        }

        MultifluidAlias::aliasMF(phi, op.first, (LevelData<MFCellFAB>&)a_phi);
        MultifluidAlias::aliasMF(phiCoar, op.first, *a_phiCoar);

        op.second->inhomogeneousCFInterp(phi, phiCoar);
      }
    }
  }
}

void
MFHelmholtzOp::residual(LevelData<MFCellFAB>&       a_residual,
                        const LevelData<MFCellFAB>& a_phi,
                        const LevelData<MFCellFAB>& a_rhs,
                        const bool                  a_homogeneousPhysBC)
{
  CH_TIME("MFHelmholtzOp::residual(LD<MFCellFAB>, LD<MFCellFAB>, LD<MFCellFAB>, bool)");

  // Compute a_residual = rhs - L(phi)
  this->applyOp(a_residual, a_phi, a_homogeneousPhysBC);
  this->scale(a_residual, -1.0);
  this->incr(a_residual, a_rhs, 1.0);
}

void
MFHelmholtzOp::axby(LevelData<MFCellFAB>&       a_lhs,
                    const LevelData<MFCellFAB>& a_x,
                    const LevelData<MFCellFAB>& a_y,
                    const Real                  a,
                    const Real                  b)
{
  CH_TIME("MFHelmholtzOp::axby");

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> lhs;
    LevelData<EBCellFAB> x;
    LevelData<EBCellFAB> y;

    MultifluidAlias::aliasMF(lhs, op.first, a_lhs);
    MultifluidAlias::aliasMF(x, op.first, a_x);
    MultifluidAlias::aliasMF(y, op.first, a_y);

    op.second->axby(lhs, x, y, a, b);
  }
}

void
MFHelmholtzOp::updateJumpBC(const LevelData<MFCellFAB>& a_phi, const bool a_homogeneousPhysBC)
{
  CH_TIME("MFHelmholtzOp::updateJumpBC");

  m_jumpBC->matchBC(*m_jump, a_phi, a_homogeneousPhysBC);
}

void
MFHelmholtzOp::exchangeGhost(const LevelData<MFCellFAB>& a_phi) const
{
  CH_TIME("MFHelmholtzOp::exchangeGhost");

  if (!(a_phi.disjointBoxLayout() == m_mflg.getGrids())) {
    MayDay::Abort("MFHelmholtzOp::exchangeGhost -- a_phi.disjointBoxLayout() != m_mflg.getGrids");
  }

  auto& phi = (LevelData<MFCellFAB>&)a_phi;

  phi.exchange(m_exchangeCopier);
}

void
MFHelmholtzOp::relax(LevelData<MFCellFAB>& a_correction, const LevelData<MFCellFAB>& a_residual, int a_iterations)
{
  CH_TIME("MFHelmholtzOp::relax");

  // This function performs relaxation. The user can switch between various kernels.

  switch (m_smoother) {
  case Smoother::PointJacobi: {
    this->relaxPointJacobi(a_correction, a_residual, a_iterations);

    break;
  }
  case Smoother::GauSaiRedBlack: {
    this->relaxGSRedBlack(a_correction, a_residual, a_iterations);

    break;
  }
  case Smoother::GauSaiMultiColor: {
    this->relaxGSMultiColor(a_correction, a_residual, a_iterations);

    break;
  }
  case Smoother::Chebyshev: {
    this->relaxChebyshev(a_correction, a_residual, a_iterations);

    break;
  }
  case Smoother::RestrictedAdditiveSchwarz: {
    this->relaxRestrictedAdditiveSchwarz(a_correction, a_residual, a_iterations);

    break;
  }
  default: {
    MayDay::Error("MFHelmholtzOp::relax - bogus relaxation method requested");

    break;
  }
  };
}

void
MFHelmholtzOp::relaxPointJacobi(LevelData<MFCellFAB>&       a_correction,
                                const LevelData<MFCellFAB>& a_residual,
                                const int                   a_iterations)
{
  CH_TIME("MFHelmholtzOp::relaxPointJacobi");

  // clang-format off
  // TLDR: This function performs point Jacobi relaxation in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)|. Here, diag(L) is captured
  //       in m_relCoef. For performance integration, EBHelmholtzOp has a public function for the kernel.
  // clang-format on

  LevelData<MFCellFAB>& Lcorr = this->getZeroedScratch(a_correction);

  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

  constexpr bool homogeneousCFBC   = true;
  constexpr bool homogeneousPhysBC = true;

  for (int i = 0; i < a_iterations; i++) {

    // Fill/interpolate ghost cells and match the BC.
    this->exchangeGhost(a_correction);
    this->interpolateCF(a_correction, nullptr, homogeneousCFBC);
    this->updateJumpBC(a_correction, homogeneousPhysBC);

    // Do relaxation on each patch.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box cellBox = dbl[din];

      for (auto& op : m_helmOps) {
        const int iphase = op.first;

        EBCellFAB&       Lph = Lcorr[din].getPhase(iphase);
        EBCellFAB&       phi = a_correction[din].getPhase(iphase);
        const EBCellFAB& res = a_residual[din].getPhase(iphase);

        const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
        const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
        const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

        op.second->pointJacobiKernel(Lph, phi, res, Acoef, Bcoef, BcoefIrreg, cellBox, din);
      }
    }
  }
}

void
MFHelmholtzOp::relaxGSRedBlack(LevelData<MFCellFAB>&       a_correction,
                               const LevelData<MFCellFAB>& a_residual,
                               const int                   a_iterations)
{
  CH_TIME("MFHelmholtzOp::relaxGSRedBlack");

  // clang-format off
  // TLDR: This function performs red-black Gauss-Seidel relaxation. As always, this occurs in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| but
  //       for a red-black update pattern:
  //
  //       For performance integration, this calls the EBHelmholtzOp red-black kernel directly.
  // clang-format on

  LevelData<MFCellFAB>& Lcorr = this->getZeroedScratch(a_correction);

  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

  constexpr bool homogeneousCFBC   = true;
  constexpr bool homogeneousPhysBC = true;

  for (int i = 0; i < a_iterations; i++) {
    for (int redBlack = 0; redBlack <= 1; redBlack++) {

      // Fill/interpolate ghost cells and match the BC.
      this->exchangeGhost(a_correction);
      this->interpolateCF(a_correction, nullptr, homogeneousCFBC);
      this->updateJumpBC(a_correction, homogeneousPhysBC);

      // Do relaxation on each patch.
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din     = dit[mybox];
        const Box        cellBox = dbl[din];

        for (auto& op : m_helmOps) {
          const int iphase = op.first;

          EBCellFAB&       Lph = Lcorr[din].getPhase(iphase);
          EBCellFAB&       phi = a_correction[din].getPhase(iphase);
          const EBCellFAB& res = a_residual[din].getPhase(iphase);

          const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
          const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
          const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

          op.second->gauSaiRedBlackKernel(Lph, phi, res, Acoef, Bcoef, BcoefIrreg, cellBox, din, redBlack);
        }
      }
    }
  }
}

void
MFHelmholtzOp::relaxRestrictedAdditiveSchwarz(LevelData<MFCellFAB>&       a_correction,
                                              const LevelData<MFCellFAB>& a_residual,
                                              const int                   a_iterations)
{
  CH_TIME("MFHelmholtzOp::relaxRestrictedAdditiveSchwarz");

  // TLDR: Restricted additive Schwarz (block) smoother. Ghost cells/jump BCs are filled ONCE per outer iteration,
  //       then each patch performs a number of frozen-ghost red-black sweeps (inexact local Dirichlet solve). Across
  //       patches the iteration is additive (block Jacobi). The inner-sweep count is taken from the first phase
  //       operator.

  LevelData<MFCellFAB>& Lcorr = this->getZeroedScratch(a_correction);

  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

  constexpr bool homogeneousCFBC   = true;
  constexpr bool homogeneousPhysBC = true;

  int innerSweeps = 2;
  if (!m_helmOps.empty()) {
    innerSweeps = m_helmOps.begin()->second->getRasInnerSweeps();
  }

  for (int i = 0; i < a_iterations; i++) {

    // Fill/interpolate ghost cells and match the BC once per outer iteration -- frozen during the inner block sweeps.
    this->exchangeGhost(a_correction);
    this->interpolateCF(a_correction, nullptr, homogeneousCFBC);
    this->updateJumpBC(a_correction, homogeneousPhysBC);

    // Inexact local solve on each patch.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const Box        cellBox = dbl[din];

      for (int sweep = 0; sweep < innerSweeps; sweep++) {
        for (int redBlack = 0; redBlack <= 1; redBlack++) {
          for (auto& op : m_helmOps) {
            const int iphase = op.first;

            EBCellFAB&       Lph = Lcorr[din].getPhase(iphase);
            EBCellFAB&       phi = a_correction[din].getPhase(iphase);
            const EBCellFAB& res = a_residual[din].getPhase(iphase);

            const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
            const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
            const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

            op.second->gauSaiRedBlackKernel(Lph, phi, res, Acoef, Bcoef, BcoefIrreg, cellBox, din, redBlack);
          }
        }
      }
    }
  }
}

void
MFHelmholtzOp::relaxGSMultiColor(LevelData<MFCellFAB>&       a_correction,
                                 const LevelData<MFCellFAB>& a_residual,
                                 const int                   a_iterations)
{
  CH_TIME("MFHelmholtzOp::relaxGSMultiColor");

  // clang-format off
  // TLDR: This function performs multi-colored Gauss-Seidel relaxation. As always, this occurs in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| but
  //       using more colors than just red-black. The update pattern here cycles through quadrants/octants in 2D/3D. This is just like red-black except that
  //       we have four/eight colors in 2D/3D.
  //
  //       For performance integration, this calls the EBHelmholtzOp multi-color kernel directly.
  // clang-format on

  LevelData<MFCellFAB>& Lcorr = this->getZeroedScratch(a_correction);

  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

  constexpr bool homogeneousCFBC   = true;
  constexpr bool homogeneousPhysBC = true;

  for (int i = 0; i < a_iterations; i++) {

    for (int icolor = 0; icolor < m_colors.size(); icolor++) {

      // Fill/interpolate ghost cells and match the BC.
      this->exchangeGhost(a_correction);
      this->interpolateCF(a_correction, nullptr, homogeneousCFBC);
      this->updateJumpBC(a_correction, homogeneousPhysBC);

      // Do relaxation on each patch
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box cellBox = dbl[din];

        for (auto& op : m_helmOps) {
          const int iphase = op.first;

          EBCellFAB&       Lph = Lcorr[din].getPhase(iphase);
          EBCellFAB&       phi = a_correction[din].getPhase(iphase);
          const EBCellFAB& res = a_residual[din].getPhase(iphase);

          const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
          const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
          const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

          op.second->gauSaiMultiColorKernel(Lph, phi, res, Acoef, Bcoef, BcoefIrreg, cellBox, din, m_colors[icolor]);
        }
      }
    }
  }
}

void
MFHelmholtzOp::relaxChebyshev(LevelData<MFCellFAB>&       a_correction,
                              const LevelData<MFCellFAB>& a_residual,
                              const int                   a_iterations)
{
  CH_TIME("MFHelmholtzOp::relaxChebyshev");

  // TLDR: Chebyshev-Richardson smoother; calls EBHelmholtzOp::chebyshevKernel per phase.
  //       The Chebyshev step sizes are taken from the first phase's per-op settings.

  // Fetch Chebyshev parameters from the first phase operator.
  int  chebyOrder    = 3;
  Real chebyEigRatio = 4.0;
  Real lambdaMax     = 2.0;

  if (!m_helmOps.empty()) {
    chebyOrder    = m_helmOps.begin()->second->getChebyOrder();
    chebyEigRatio = m_helmOps.begin()->second->getChebyEigRatio();
    lambdaMax     = m_helmOps.begin()->second->getSpectralRadius();
  }

  const Real lambdaMin = lambdaMax / chebyEigRatio;
  const Real theta     = 0.5 * (lambdaMax + lambdaMin);
  const Real delta     = 0.5 * (lambdaMax - lambdaMin);

  std::vector<Real> omega(chebyOrder);

  for (int i = 0; i < chebyOrder; i++) {
    const Real sigma = theta - delta * std::cos((2 * i + 1) * M_PI / (2 * chebyOrder));
    omega[i]         = 1.0 / sigma;
  }

  LevelData<MFCellFAB>& Lcorr = this->getZeroedScratch(a_correction);

  const DisjointBoxLayout& dbl = m_mflg.getGrids();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

  constexpr bool homogeneousCFBC   = true;
  constexpr bool homogeneousPhysBC = true;

  for (int iter = 0; iter < a_iterations; iter++) {
    for (int i = 0; i < chebyOrder; i++) {

      this->exchangeGhost(a_correction);
      this->interpolateCF(a_correction, nullptr, homogeneousCFBC);
      this->updateJumpBC(a_correction, homogeneousPhysBC);

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box cellBox = dbl[din];

        for (auto& op : m_helmOps) {
          const int iphase = op.first;

          EBCellFAB&       Lph = Lcorr[din].getPhase(iphase);
          EBCellFAB&       phi = a_correction[din].getPhase(iphase);
          const EBCellFAB& res = a_residual[din].getPhase(iphase);

          const EBCellFAB&       Acoef      = (*m_Acoef)[din].getPhase(iphase);
          const EBFluxFAB&       Bcoef      = (*m_Bcoef)[din].getPhase(iphase);
          const BaseIVFAB<Real>& BcoefIrreg = *(*m_BcoefIrreg)[din].getPhasePtr(iphase);

          op.second->chebyshevKernel(Lph, phi, res, Acoef, Bcoef, BcoefIrreg, cellBox, din, omega[i]);
        }
      }
    }
  }
}

void
MFHelmholtzOp::restrictResidual(LevelData<MFCellFAB>&       a_resCoar,
                                LevelData<MFCellFAB>&       a_phi,
                                const LevelData<MFCellFAB>& a_rhs)
{
  CH_TIME("MFHelmholtzOp::restrictResidual");

  constexpr bool homogeneousPhysBC = true;

  // EBHelmholtzOp::restrictResidual will call applyOp so we need to update the boundary condition
  // on multiphase cells first.
  this->exchangeGhost(a_phi);
  this->updateJumpBC(a_phi, homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> resCoar;
    LevelData<EBCellFAB> phi;
    LevelData<EBCellFAB> rhs;

    MultifluidAlias::aliasMF(resCoar, op.first, a_resCoar);
    MultifluidAlias::aliasMF(phi, op.first, a_phi);
    MultifluidAlias::aliasMF(rhs, op.first, a_rhs);

    op.second->turnOffExchange();
    op.second->restrictResidual(resCoar, phi, rhs);
    op.second->turnOnExchange();
  }
}

void
MFHelmholtzOp::prolongIncrement(LevelData<MFCellFAB>& a_phi, const LevelData<MFCellFAB>& a_correctCoarse)
{
  CH_TIME("MFHelmholtzOp::prolongIncrement");

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> phi;
    LevelData<EBCellFAB> correctCoarse;

    MultifluidAlias::aliasMF(phi, op.first, a_phi);
    MultifluidAlias::aliasMF(correctCoarse, op.first, a_correctCoarse);

    op.second->prolongIncrement(phi, correctCoarse);
  }
}

void
MFHelmholtzOp::AMRUpdateResidual(LevelData<MFCellFAB>&       a_residual,
                                 const LevelData<MFCellFAB>& a_correction,
                                 const LevelData<MFCellFAB>& a_coarseCorrection)
{
  CH_TIME("MFHelmholtzOp::AMRUpdateResidual");

  constexpr bool homogeneousCFBC   = false;
  constexpr bool homogeneousPhysBC = true;

  // Need to update BC first!
  this->exchangeGhost(a_correction);
  this->interpolateCF((LevelData<MFCellFAB>&)a_correction, &a_coarseCorrection, homogeneousCFBC);
  this->updateJumpBC(a_correction, homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> residual;
    LevelData<EBCellFAB> correction;
    LevelData<EBCellFAB> coarseCorrection;

    MultifluidAlias::aliasMF(residual, op.first, a_residual);
    MultifluidAlias::aliasMF(correction, op.first, a_correction);
    MultifluidAlias::aliasMF(coarseCorrection, op.first, a_coarseCorrection);

    // Don't need to update ghost cells or exchange again.
    op.second->turnOffCFInterp();
    op.second->turnOffCoarsening();
    op.second->turnOffExchange();

    op.second->AMRUpdateResidual(residual, correction, coarseCorrection);

    op.second->turnOnCFInterp();
    op.second->turnOnCoarsening();
    op.second->turnOnExchange();
  }
}

void
MFHelmholtzOp::AMRRestrict(LevelData<MFCellFAB>&       a_residualCoarse,
                           const LevelData<MFCellFAB>& a_residual,
                           const LevelData<MFCellFAB>& a_correction,
                           const LevelData<MFCellFAB>& a_coarseCorrection,
                           bool                        a_skip_res)
{
  CH_TIME("MFHelmholtzOp::AMRRestrict");

  constexpr bool homogeneousCFBC   = false;
  constexpr bool homogeneousPhysBC = true;

  this->exchangeGhost(a_correction);
  this->interpolateCF((LevelData<MFCellFAB>&)a_correction, &a_coarseCorrection, homogeneousCFBC);
  this->updateJumpBC(a_correction, homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> residualCoarse;
    LevelData<EBCellFAB> residual;
    LevelData<EBCellFAB> correction;
    LevelData<EBCellFAB> coarseCorrection;

    MultifluidAlias::aliasMF(residualCoarse, op.first, a_residualCoarse);
    MultifluidAlias::aliasMF(residual, op.first, a_residual);
    MultifluidAlias::aliasMF(correction, op.first, a_correction);
    MultifluidAlias::aliasMF(coarseCorrection, op.first, a_coarseCorrection);

    // Don't need to update ghost cells or exchange again.
    op.second->turnOffCFInterp();
    op.second->turnOffCoarsening();
    op.second->turnOffExchange();

    op.second->AMRRestrict(residualCoarse, residual, correction, coarseCorrection, a_skip_res);

    op.second->turnOnCFInterp();
    op.second->turnOnCoarsening();
    op.second->turnOnExchange();
  }
}

void
MFHelmholtzOp::AMRProlong(LevelData<MFCellFAB>& a_correction, const LevelData<MFCellFAB>& a_coarseCorrection)
{
  CH_TIME("MFHelmholtzOp::AMRProlong");

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> correction;
    LevelData<EBCellFAB> coarseCorrection;

    MultifluidAlias::aliasMF(correction, op.first, a_correction);
    MultifluidAlias::aliasMF(coarseCorrection, op.first, a_coarseCorrection);

    op.second->AMRProlong(correction, coarseCorrection);
  }
}

void
MFHelmholtzOp::AMRResidual(LevelData<MFCellFAB>&             a_residual,
                           const LevelData<MFCellFAB>&       a_phiFine,
                           const LevelData<MFCellFAB>&       a_phi,
                           const LevelData<MFCellFAB>&       a_phiCoar,
                           const LevelData<MFCellFAB>&       a_rhs,
                           bool                              a_homogeneousPhysBC,
                           AMRLevelOp<LevelData<MFCellFAB>>* a_finerOp)
{
  CH_TIME("MFHelmholtzOp::AMRResidual");

  // Make residual = a_rhs - L(phi)
  this->AMROperator(a_residual, a_phiFine, a_phi, a_phiCoar, a_homogeneousPhysBC, a_finerOp);

  this->scale(a_residual, -1.0);
  this->incr(a_residual, a_rhs, 1.0);
}

void
MFHelmholtzOp::AMRResidualNF(LevelData<MFCellFAB>&       a_residual,
                             const LevelData<MFCellFAB>& a_phi,
                             const LevelData<MFCellFAB>& a_phiCoar,
                             const LevelData<MFCellFAB>& a_rhs,
                             bool                        a_homogeneousPhysBC)
{
  CH_TIME("MFHelmholtzOp::AMRResidualNF");

  // Make residual = a_rhs - L(phi)
  this->AMROperatorNF(a_residual, a_phi, a_phiCoar, a_homogeneousPhysBC);

  this->scale(a_residual, -1.0);
  this->incr(a_residual, a_rhs, 1.0);
}

void
MFHelmholtzOp::AMRResidualNC(LevelData<MFCellFAB>&             a_residual,
                             const LevelData<MFCellFAB>&       a_phiFine,
                             const LevelData<MFCellFAB>&       a_phi,
                             const LevelData<MFCellFAB>&       a_rhs,
                             bool                              a_homogeneousPhysBC,
                             AMRLevelOp<LevelData<MFCellFAB>>* a_finerOp)
{
  CH_TIME("MFHelmholtzOp::AMRResidualNC");

  this->AMROperatorNC(a_residual, a_phiFine, a_phi, a_homogeneousPhysBC, a_finerOp);

  this->scale(a_residual, -1.0);
  this->incr(a_residual, a_rhs, 1.0);
}

void
MFHelmholtzOp::AMROperatorNF(LevelData<MFCellFAB>&       a_Lphi,
                             const LevelData<MFCellFAB>& a_phi,
                             const LevelData<MFCellFAB>& a_phiCoar,
                             bool                        a_homogeneousPhysBC)
{
  CH_TIME("MFHelmholtzOp::AMROperatorNF");

  // Note; There is no coarse-fine interpolation here because that will have been
  // done by AMROperator (which is called before this routine).
  this->exchangeGhost(a_phi);
  this->updateJumpBC(a_phi, a_homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> Lphi;
    LevelData<EBCellFAB> phi;
    LevelData<EBCellFAB> phiCoar;

    MultifluidAlias::aliasMF(Lphi, op.first, a_Lphi);
    MultifluidAlias::aliasMF(phi, op.first, a_phi);
    MultifluidAlias::aliasMF(phiCoar, op.first, a_phiCoar);

    op.second->turnOffCFInterp();
    op.second->turnOffCoarsening();
    op.second->turnOffExchange();

    op.second->AMROperatorNF(Lphi, phi, phiCoar, a_homogeneousPhysBC);

    op.second->turnOnCFInterp();
    op.second->turnOnCoarsening();
    op.second->turnOnExchange();
  }
}

void
MFHelmholtzOp::AMROperatorNC(LevelData<MFCellFAB>&             a_Lphi,
                             const LevelData<MFCellFAB>&       a_phiFine,
                             const LevelData<MFCellFAB>&       a_phi,
                             bool                              a_homogeneousPhysBC,
                             AMRLevelOp<LevelData<MFCellFAB>>* a_finerOp)
{
  CH_TIME("MFHelmholtzOp::AMROperatorNC");

  if (m_hasFine) {
    auto* finerOp = (MFHelmholtzOp*)a_finerOp;

    for (auto& op : finerOp->m_helmOps) {
      LevelData<EBCellFAB> phi;
      LevelData<EBCellFAB> phiFine;

      MultifluidAlias::aliasMF(phi, op.first, a_phi);
      MultifluidAlias::aliasMF(phiFine, op.first, a_phiFine);

      op.second->coarsenCell(phi, phiFine);
    }
  }

  this->exchangeGhost(a_phi);
  this->updateJumpBC(a_phi, a_homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> Lphi;
    LevelData<EBCellFAB> phiFine;
    LevelData<EBCellFAB> phi;

    MultifluidAlias::aliasMF(Lphi, op.first, a_Lphi);
    MultifluidAlias::aliasMF(phiFine, op.first, a_phiFine);
    MultifluidAlias::aliasMF(phi, op.first, a_phi);

    auto* finerOp = (MFHelmholtzOp*)(a_finerOp);

    // Don't need to update ghost cells again, coarsen, or exchange data.
    op.second->turnOffCFInterp();
    op.second->turnOffCoarsening();
    op.second->turnOffExchange();

    op.second->AMROperatorNC(Lphi, phiFine, phi, a_homogeneousPhysBC, (finerOp->m_helmOps).at(op.first));

    op.second->turnOnCFInterp();
    op.second->turnOnCoarsening();
    op.second->turnOnExchange();
  }
}

void
MFHelmholtzOp::AMROperator(LevelData<MFCellFAB>&             a_Lphi,
                           const LevelData<MFCellFAB>&       a_phiFine,
                           const LevelData<MFCellFAB>&       a_phi,
                           const LevelData<MFCellFAB>&       a_phiCoar,
                           const bool                        a_homogeneousPhysBC,
                           AMRLevelOp<LevelData<MFCellFAB>>* a_finerOp)
{
  CH_TIME("MFHelmholtzOp::AMROperator");

  if (m_hasFine) {
    auto* finerOp = (MFHelmholtzOp*)a_finerOp;

    for (auto& op : finerOp->m_helmOps) {
      LevelData<EBCellFAB> phi;
      LevelData<EBCellFAB> phiFine;

      MultifluidAlias::aliasMF(phi, op.first, a_phi);
      MultifluidAlias::aliasMF(phiFine, op.first, a_phiFine);

      op.second->coarsenCell(phi, phiFine);
    }
  }

  this->exchangeGhost(a_phi);
  this->updateJumpBC(a_phi, a_homogeneousPhysBC);

  for (auto& op : m_helmOps) {
    LevelData<EBCellFAB> Lphi;
    LevelData<EBCellFAB> phiFine;
    LevelData<EBCellFAB> phi;
    LevelData<EBCellFAB> phiCoar;

    MultifluidAlias::aliasMF(Lphi, op.first, a_Lphi);
    MultifluidAlias::aliasMF(phiFine, op.first, a_phiFine);
    MultifluidAlias::aliasMF(phi, op.first, a_phi);
    MultifluidAlias::aliasMF(phiCoar, op.first, a_phiCoar);

    auto* finerOp = (MFHelmholtzOp*)(a_finerOp);

    // Don't need to update ghost cells again, coarsen, or exchange data. Our ability to turn off coarse-fine
    // interpolation comes from the fact that EBHelmholtzOp will interpolate the ghost cells on the finer level during
    // the reflux stage. When we enter this routine we already have updated our ghost cells!
    op.second->turnOffCFInterp();
    op.second->turnOffCoarsening();
    op.second->turnOffExchange();

    op.second->AMROperator(Lphi, phiFine, phi, phiCoar, a_homogeneousPhysBC, (finerOp->m_helmOps).at(op.first));

    op.second->turnOnCFInterp();
    op.second->turnOnCoarsening();
    op.second->turnOnExchange();
  }
}

LevelData<MFCellFAB>&
MFHelmholtzOp::getZeroedScratch(const LevelData<MFCellFAB>& a_like)
{
  CH_TIME("MFHelmholtzOp::getZeroedScratch");

  // Temporaries that have the ghost cells of phi and of the right-hand side each get their own buffer, so that the
  // buffers are not redefined back and forth.
  LevelData<MFCellFAB>& scratch = (a_like.ghostVect() == m_ghostPhi) ? m_scratchPhi : m_scratchRhs;

  if (!scratch.isDefined() || scratch.ghostVect() != a_like.ghostVect() || scratch.nComp() != a_like.nComp()) {
    this->create(scratch, a_like);
  }

  this->setToZero(scratch);

  return scratch;
}

#include <CD_NamespaceFooter.H>
