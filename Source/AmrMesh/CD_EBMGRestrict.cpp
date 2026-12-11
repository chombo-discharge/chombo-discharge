/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBMGRestrict.cpp
 * @brief  Implementation of CD_EBMGRestrict.H
 * @author Robert Marskar
 */

// Chombo includes
#include <EBCellFactory.H>
#include <CH_Timer.H>

// Our includes
#include <CD_BoxLoops.H>
#include <CD_DataOps.H>
#include <CD_EBMGRestrict.H>
#include <CD_VofUtils.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

EBMGRestrict::EBMGRestrict() noexcept : m_isDefined(false)
{
  CH_TIME("EBMGRestrict::EBMGRestrict(default)");
}

EBMGRestrict::EBMGRestrict(const EBLevelGrid&                             a_eblgFine,
                           const EBLevelGrid&                             a_eblgCoFi,
                           const EBLevelGrid&                             a_eblgCoar,
                           const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
                           const int&                                     a_refRat,
                           const RealVect&                                a_dxCoar,
                           const RealVect&                                a_probLo) noexcept
  : m_isDefined(false)
{
  CH_TIME("EBMGRestrict::EBMGRestrict(full)");

  this->define(a_eblgFine, a_eblgCoFi, a_eblgCoar, a_finerVoFs, a_refRat, a_dxCoar, a_probLo);
}

EBMGRestrict::~EBMGRestrict() noexcept
{
  CH_TIME("EBMGRestrict::~EBMGRestrict");
}

void
EBMGRestrict::define(const EBLevelGrid&                             a_eblgFine,
                     const EBLevelGrid&                             a_eblgCoFi,
                     const EBLevelGrid&                             a_eblgCoar,
                     const LayoutData<BaseIVFAB<Vector<VolIndex>>>& a_finerVoFs,
                     const int&                                     a_refRat,
                     const RealVect&                                a_dxCoar,
                     const RealVect&                                a_probLo) noexcept
{
  CH_TIME("EBMGRestrict::define");

  CH_assert(a_refRat >= 2);
  CH_assert(a_refRat % 2 == 0);

  m_refRat   = a_refRat;
  m_dxCoar   = a_dxCoar;
  m_probLo   = a_probLo;
  m_eblgFine = a_eblgFine;
  m_eblgCoar = a_eblgCoar;

  if (!(a_eblgFine.getDBL().coarsenable(m_refRat))) {
    MayDay::Abort("EBMGRestrict::define -- the input grid is not coarsenable. We need to adopt a new strategy!");
  }

  // The coarsened fine layout.
  m_eblgCoFi = a_eblgCoFi;

  CH_assert(m_eblgCoFi.getDomain() == coarsen(m_eblgFine.getDomain(), m_refRat));
  CH_assert(m_eblgCoFi.getDBL().compatible(m_eblgFine.getDBL()));

  // Define buffer data.
  const DisjointBoxLayout& dblCoFi   = m_eblgCoFi.getDBL();
  const EBISLayout&        ebislCoFi = m_eblgCoFi.getEBISL();

  // Weighting factor for stencils.
  const Real fineWeight = 1. / std::pow(m_refRat, SpaceDim);

  // Figure out the EB restriction stencils.
  m_vofitCoar.define(dblCoFi);
  m_restrictStencils.define(dblCoFi);

  // Note: MUST have the same number of ghost cells as the buffer being defined in the restriction function.
  m_copier.define(dblCoFi, m_eblgCoar.getDBL(), IntVect::Zero);

  // Buffer on the coarsened fine grids, one variable at a time.
  m_coFiData.define(dblCoFi, 1, IntVect::Zero, EBCellFactory(ebislCoFi));

  const DataIterator& dit  = dblCoFi.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&       cellBox = dblCoFi[din];
    const EBISBox&   ebisBox = ebislCoFi[din];
    const EBGraph&   ebgraph = ebisBox.getEBGraph();
    const IntVectSet irreg   = ebisBox.getIrregIVS(cellBox);

    BaseIVFAB<VoFStencil>& restrictStencils = m_restrictStencils[din];
    VoFIterator&           vofit            = m_vofitCoar[din];

    vofit.define(irreg, ebgraph);
    restrictStencils.define(irreg, ebgraph, 1);

    for (vofit.reset(); vofit.ok(); ++vofit) {
      const VolIndex&        coarVoF     = vofit();
      const Vector<VolIndex> fineVoFs    = VofUtils::getStoredFinerVoFs(coarVoF, ebisBox, a_finerVoFs[din], m_refRat);
      const int              numFineVoFs = static_cast<int>(fineVoFs.size());

      VoFStencil& restrictSten = restrictStencils(coarVoF, 0);

      restrictSten.clear();
      for (int i = 0; i < numFineVoFs; i++) {
        const Real weight = Measure::radiusRatio(fineVoFs[i].gridIndex(),
                                                 coarVoF.gridIndex(),
                                                 m_refRat,
                                                 m_dxCoar,
                                                 m_probLo);

        restrictSten.add(fineVoFs[i], weight * fineWeight);
      }
    }
  }

  m_isDefined = true;
}

void
EBMGRestrict::restrictResidual(LevelData<EBCellFAB>&       a_coarData,
                               const LevelData<EBCellFAB>& a_fineData,
                               const Interval              a_variables) const noexcept
{
  CH_TIMERS("EBMGRestrict::restrictResidual");
  CH_TIMER("EBMGRestrict::restrictResidual::regular_cells", t2);
  CH_TIMER("EBMGRestrict::restrictResidual::irregular_cells", t3);

  CH_assert(m_isDefined);
  CH_assert(a_coarData.nComp() > a_variables.end());
  CH_assert(a_fineData.nComp() > a_variables.end());

  // Needed for single-valued data kernels.
  const Box  refineBox     = Box(IntVect::Zero, (m_refRat - 1) * IntVect::Unit);
  const Real regFineWeight = 1.0 / std::pow(m_refRat, SpaceDim);

  const DisjointBoxLayout& dblCoFi = m_eblgCoFi.getDBL();

  LevelData<EBCellFAB>& coFiData = m_coFiData;

  const DataIterator& dit  = dblCoFi.dataIterator();
  const int           nbox = dit.size();

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din      = dit[mybox];
      EBCellFAB&       coarData = coFiData[din];
      const EBCellFAB& fineData = a_fineData[din];

      FArrayBox&       coarDataReg = coarData.getFArrayBox();
      const FArrayBox& fineDataReg = fineData.getFArrayBox();

      const BaseIVFAB<VoFStencil>& restrictStencils = m_restrictStencils[din];

      // Regular kernel.
      // Not auto-vectorizable: this is a fine->coarse gather-reduction over the refRat^D fine cells
      // (a strided gather plus the inner refinement-box loop).
      auto regularKernel = [&](const IntVect& ivCoar) -> void {
#if CH_SPACEDIM == 3
        for (int k = refineBox.smallEnd(2); k <= refineBox.bigEnd(2); k++) {
#endif
          for (int j = refineBox.smallEnd(1); j <= refineBox.bigEnd(1); j++) {
            for (int i = refineBox.smallEnd(0); i <= refineBox.bigEnd(0); i++) {
              const IntVect ivFine = m_refRat * ivCoar + IntVect(D_DECL(i, j, k));

              // the finer cells' radii over the coarse cell's, one in Cartesian coordinates
              const Real weight = Measure::radiusRatio(ivFine, ivCoar, m_refRat, m_dxCoar, m_probLo);

              coarDataReg(ivCoar, 0) += weight * regFineWeight * fineDataReg(ivFine, ivar);
            }
          }
#if CH_SPACEDIM == 3
        }
#endif
      };

      // Irregular kernel
      auto irregularKernel = [&](const VolIndex& coarVoF) -> void {
        const VoFStencil& restrictSten = restrictStencils(coarVoF, 0);

        coarData(coarVoF, 0) = 0.0;
        for (int i = 0; i < restrictSten.size(); i++) {
          const VolIndex& fineVoF    = restrictSten.vof(i);
          const Real&     fineWeight = restrictSten.weight(i);

          coarData(coarVoF, 0) += fineWeight * fineData(fineVoF, ivar);
        }
      };

      // Run kernels
      coarData.setVal(0.0);

      const Box    coarBox  = dblCoFi[din];
      VoFIterator& coarVoFs = m_vofitCoar[din];

      CH_START(t2);
      BoxLoops::loop<D_DECL(1, 1, 1)>(coarBox, regularKernel);
      CH_STOP(t2);

      CH_START(t3);
      BoxLoops::loop(coarVoFs, irregularKernel);
      CH_STOP(t3);
    }

    const Interval srcComps = Interval(0, 0);
    const Interval dstComps = Interval(ivar, ivar);

    coFiData.copyTo(srcComps, a_coarData, dstComps, m_copier);
  }
}

#include <CD_NamespaceFooter.H>
