/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBMGProlong.cpp
 * @brief  Implementation of CD_EBMGProlong.H
 * @author Robert Marskar
 */

// Chombo includes
#include <EBCellFactory.H>
#include <CH_Timer.H>

// Our includes
#include <CD_BoxLoops.H>
#include <CD_DataOps.H>
#include <CD_EBMGProlong.H>
#include <CD_NamespaceHeader.H>

EBMGProlong::EBMGProlong() noexcept : m_isDefined(false)
{
  CH_TIME("EBMGProlong::EBMGProlong(default)");
}

EBMGProlong::EBMGProlong(const EBLevelGrid& a_eblgFine,
                         const EBLevelGrid& a_eblgCoFi,
                         const EBLevelGrid& a_eblgCoar,
                         const int&         a_refRat) noexcept
  : m_isDefined(false)
{
  CH_TIME("EBMGProlong::EBMGProlong(full)");

  this->define(a_eblgFine, a_eblgCoFi, a_eblgCoar, a_refRat);
}

EBMGProlong::~EBMGProlong() noexcept
{
  CH_TIME("EBMGProlong::~EBMGProlong");
}

void
EBMGProlong::define(const EBLevelGrid& a_eblgFine,
                    const EBLevelGrid& a_eblgCoFi,
                    const EBLevelGrid& a_eblgCoar,
                    const int&         a_refRat) noexcept
{
  CH_TIME("EBMGProlong::define");

  CH_assert(a_refRat >= 2);
  CH_assert(a_refRat % 2 == 0);

  m_refRat   = a_refRat;
  m_eblgFine = a_eblgFine;
  m_eblgCoar = a_eblgCoar;

  if (!(a_eblgFine.getDBL().coarsenable(m_refRat))) {
    MayDay::Abort("EBMGProlong::define -- the input grid is not coarsenable. We need to adopt a new strategy!");
  }

  // The coarsened fine layout.
  m_eblgCoFi = a_eblgCoFi;

  CH_assert(m_eblgCoFi.getDomain() == coarsen(m_eblgFine.getDomain(), m_refRat));
  CH_assert(m_eblgCoFi.getDBL().compatible(m_eblgFine.getDBL()));

  const DisjointBoxLayout& dblCoFi = m_eblgCoFi.getDBL();
  const DisjointBoxLayout& dblFine = m_eblgFine.getDBL();

  const EBISLayout& ebislCoFi = m_eblgCoFi.getEBISL();
  const EBISLayout& ebislFine = m_eblgFine.getEBISL();

  // Figure out the EB restriction stencils.
  m_vofitFine.define(dblCoFi);
  m_prolongStencils.define(dblCoFi);

  const DataIterator& dit  = dblFine.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&       cellBox = dblFine[din];
    const EBISBox&   ebisBox = ebislFine[din];
    const EBGraph&   ebgraph = ebisBox.getEBGraph();
    const IntVectSet irreg   = ebisBox.getIrregIVS(cellBox);

    BaseIVFAB<VoFStencil>& prolongStencils = m_prolongStencils[din];
    VoFIterator&           vofit           = m_vofitFine[din];

    vofit.define(irreg, ebgraph);
    prolongStencils.define(irreg, ebgraph, 1);

    for (vofit.reset(); vofit.ok(); ++vofit) {
      const VolIndex& fineVoF = vofit();
      const VolIndex  coarVoF = ebislFine.coarsen(fineVoF, m_refRat, din);

      VoFStencil& prolongSten = prolongStencils(fineVoF, 0);

      prolongSten.clear();
      prolongSten.add(coarVoF, 1.0);
    }
  }

  // Note: MUST have the same number of ghost cells as the buffer being defined in prolongResidual
  m_copier.define(m_eblgCoar.getDBL(), dblCoFi, IntVect::Zero);

  // Buffer on the coarsened fine grids, one variable at a time.
  m_coFiData.define(dblCoFi, 1, IntVect::Zero, EBCellFactory(m_eblgCoFi.getEBISL()));

  m_isDefined = true;
}

void
EBMGProlong::prolongResidual(LevelData<EBCellFAB>&       a_fineData,
                             const LevelData<EBCellFAB>& a_coarData,
                             const Interval              a_variables) const noexcept
{
  CH_TIMERS("EBMGProlong::prolongResidual");
  CH_TIMER("EBMGProlong::prolongResidual::regular_cells", t1);
  CH_TIMER("EBMGProlong::prolongResidual::irregular_cells", t2);

  CH_assert(m_isDefined);
  CH_assert(a_fineData.nComp() > a_variables.end());
  CH_assert(a_coarData.nComp() > a_variables.end());

  LevelData<EBCellFAB>& coFiData = m_coFiData;

  const Box refineBox(IntVect::Zero, (m_refRat - 1) * IntVect::Unit);

  for (int ivar = a_variables.begin(); ivar <= a_variables.end(); ivar++) {

    // Copy coarse data to buffer.
    const Interval srcComps = Interval(ivar, ivar);
    const Interval dstComps = Interval(0, 0);

    a_coarData.copyTo(srcComps, coFiData, dstComps, m_copier);

    // Add coarse-grid residual to the fine grid. Recall that m_eblgCoFi is a coarsening of the fine grid
    // so this runs over the part of the coarse level that is covered by the finer level.
    const DisjointBoxLayout& dblCoFi   = m_eblgCoFi.getDBL();
    const EBISLayout&        ebislFine = m_eblgFine.getEBISL();

    const DataIterator& dit  = dblCoFi.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB&       fineData = a_fineData[din];
      const EBCellFAB& coarData = coFiData[din];

      FArrayBox&       fineDataReg = fineData.getFArrayBox();
      const FArrayBox& coarDataReg = coarData.getFArrayBox();

      const EBISBox& ebisBoxFine = ebislFine[din];

      const BaseIVFAB<VoFStencil>& prolongStencils = m_prolongStencils[din];

      // Regular kernel.
      // Not auto-vectorizable: this is a coarse->fine scatter to the refRat^D fine cells (strided
      // writes plus the inner refinement-box loop), gated per fine cell by the out-of-line
      // ebisBoxFine.isIrregular(ivFine) query (cut cells are handled by the irregular kernel).
      auto regularKernel = [&](const IntVect& ivCoar) -> void {
#if CH_SPACEDIM == 3
        for (int k = refineBox.smallEnd(2); k <= refineBox.bigEnd(2); k++) {
#endif
          for (int j = refineBox.smallEnd(1); j <= refineBox.bigEnd(1); j++) {
            for (int i = refineBox.smallEnd(0); i <= refineBox.bigEnd(0); i++) {
              const IntVect ivFine = m_refRat * ivCoar + IntVect(D_DECL(i, j, k));

              // Put a guard for cut-cells on the fine grid because the irregular will do those.
              if (!(ebisBoxFine.isIrregular(ivFine))) {
                fineDataReg(ivFine, ivar) += coarDataReg(ivCoar, 0);
              }
            }
          }
#if CH_SPACEDIM == 3
        }
#endif
      };

      // Irregular kernel
      auto irregularKernel = [&](const VolIndex& fineVoF) -> void {
        const VoFStencil& prolongSten = prolongStencils(fineVoF, 0);

        for (int i = 0; i < prolongSten.size(); i++) {
          const VolIndex& coarVoF    = prolongSten.vof(i);
          const Real&     coarWeight = prolongSten.weight(i);

          fineData(fineVoF, ivar) += coarWeight * coarData(coarVoF, 0);
        }
      };

      // Run kernels
      const Box    coarBox  = dblCoFi[din];
      VoFIterator& fineVoFs = m_vofitFine[din];

      CH_START(t1);
      BoxLoops::loop<D_DECL(1, 1, 1)>(coarBox, regularKernel);
      CH_STOP(t1);

      CH_START(t2);
      BoxLoops::loop(fineVoFs, irregularKernel);
      CH_STOP(t2);
    }
  }
}

#include <CD_NamespaceFooter.H>
