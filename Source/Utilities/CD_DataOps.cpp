/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_DataOps.cpp
 * @brief  Implementation of CD_DataOps.H
 * @author Robert Marskar
 */

// Std includes
#include <limits>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_DataOps.H>
#include <CD_BoxLoops.H>
#include <CD_ParallelOps.H>
#include <CD_Location.H>
#include <CD_VofUtils.H>
#include <CD_MultifluidAlias.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

void
DataOps::averageCellVelocityToFaceVelocity(
  EBAMRFluxData&                                                         a_faceData,
  const EBAMRCellData&                                                   a_cellData,
  const Vector<ProblemDomain>&                                           a_domains,
  const int                                                              a_tanGhosts,
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter,
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterLo,
  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterHi)
{
  CH_TIME("DataOps::averageCellVelocityToFaceVelocity(EBAMRFluxData, faceIter)");

  for (int lvl = 0; lvl < a_faceData.size(); lvl++) {

    CH_assert(a_faceData[lvl]->nComp() == 1);
    CH_assert(a_cellData[lvl]->nComp() == SpaceDim);

    DataOps::averageCellVelocityToFaceVelocity(*a_faceData[lvl],
                                               *a_cellData[lvl],
                                               a_domains[lvl],
                                               a_tanGhosts,
                                               *a_faceIter[lvl],
                                               *a_domainFaceIterLo[lvl],
                                               *a_domainFaceIterHi[lvl]);
  }
}

void
DataOps::averageCellVelocityToFaceVelocity(LevelData<EBFluxFAB>&                           a_faceData,
                                           const LevelData<EBCellFAB>&                     a_cellData,
                                           const ProblemDomain&                            a_domain,
                                           const int                                       a_tanGhosts,
                                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter,
                                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_domainFaceIterLo,
                                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_domainFaceIterHi)
{
  CH_TIME("DataOps::averageCellVelocityToFaceVelocity(LD<EBFluxFAB>, faceIter)");

  CH_assert(a_faceData.nComp() == 1);
  CH_assert(a_cellData.nComp() == SpaceDim);

  const DisjointBoxLayout& dbl = a_cellData.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& cellData    = a_cellData[din];
    const FArrayBox& cellDataReg = cellData.getFArrayBox();

    const EBISBox& ebisbox = cellData.getEBISBox();
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    for (int faceDir = 0; faceDir < SpaceDim; faceDir++) {
      EBFaceFAB& faceData    = a_faceData[din][faceDir];
      FArrayBox& faceDataReg = faceData.getFArrayBox();

      Box cellBox = dbl[din];
      cellBox.grow(a_tanGhosts);
      cellBox &= a_domain;
      cellBox.grow(faceDir, -a_tanGhosts);

      CH_assert(cellData.getRegion().contains(cellBox));
      CH_assert(faceData.getCellRegion().contains(cellBox));

      const Box faceBox = surroundingNodes(cellBox, faceDir);

      const IntVect shift = BASISV(faceDir);

      auto regularKernel = [&](const IntVect& iv) -> void {
        const Real& cellHi = cellDataReg(iv, faceDir);
        const Real& cellLo = cellDataReg(iv - shift, faceDir);

        faceDataReg(iv, 0) = 0.5 * (cellHi + cellLo);
      };

      auto irregularKernel = [&](const FaceIndex& face) -> void {
        const Real& cellHi = cellData(face.getVoF(Side::Hi), faceDir);
        const Real& cellLo = cellData(face.getVoF(Side::Lo), faceDir);

        faceData(face, 0) = 0.5 * (cellHi + cellLo);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, regularKernel);
      BoxLoops::loop(a_faceIter[din][faceDir], irregularKernel);

      // Fix up domain faces
      for (SideIterator sit; sit.ok(); ++sit) {
        const Box outsideBox = adjCellBox(dbl[din], faceDir, sit(), 1);

        if (!(a_domain.contains(outsideBox))) {
          Box insideBox = outsideBox;

          if ((sit() == Side::Lo)) {
            insideBox.shift(faceDir, 1);
          }
          else {
            insideBox.shift(faceDir, -1);
          }

          const IntVect faceShift = (sit() == Side::Lo) ? IntVect::Zero : BASISV(faceDir);

          auto domainFaceKernel = [&](const IntVect& iv) -> void {
            faceDataReg(iv + faceShift, 0) = cellDataReg(iv, faceDir);
          };
          BoxLoops::loop<D_DECL(1, 1, 1)>(insideBox, domainFaceKernel);

          FaceIterator& bndryFaces = (sit() == Side::Lo) ? a_domainFaceIterLo[din][faceDir]
                                                         : a_domainFaceIterHi[din][faceDir];

          for (bndryFaces.reset(); bndryFaces.ok(); ++bndryFaces) {
            const FaceIndex& bndryFace = bndryFaces();
            const VolIndex&  bndryVoF  = bndryFace.getVoF(flip(sit()));

            faceData(bndryFace, 0) = cellData(bndryVoF, faceDir);
          }
        }
      }
    }
  }

  a_faceData.exchange();
}

void
DataOps::averageCellToFace(EBAMRFluxData&                                                         a_faceData,
                           const EBAMRCellData&                                                   a_cellData,
                           const Vector<ProblemDomain>&                                           a_domains,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterLo,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterHi)
{
  CH_TIME("DataOps::averageCellToFace(EBAMRFluxData, EBAMRCellData, Vector<ProblemDomain>, faceIter)");

  for (int lvl = 0; lvl < a_faceData.size(); lvl++) {
    const Average  average  = Average::Arithmetic;
    const int      tanGhost = 0;
    const Interval interv   = Interval(0, 0);

    DataOps::averageCellToFace(*a_faceData[lvl],
                               *a_cellData[lvl],
                               a_domains[lvl],
                               tanGhost,
                               interv,
                               interv,
                               average,
                               *a_faceIter[lvl],
                               *a_domainFaceIterLo[lvl],
                               *a_domainFaceIterHi[lvl]);
  }
}

void
DataOps::averageCellToFace(EBAMRFluxData&                                                         a_faceData,
                           const EBAMRCellData&                                                   a_cellData,
                           const Vector<ProblemDomain>&                                           a_domains,
                           const int                                                              a_tanGhosts,
                           const Interval&                                                        a_faceInterval,
                           const Interval&                                                        a_cellInterval,
                           const Average&                                                         a_average,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterLo,
                           Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_domainFaceIterHi)
{
  CH_TIME("DataOps::averageCellToFace(EBAMRFluxData, faceIter)");

  for (int lvl = 0; lvl < a_faceData.size(); lvl++) {
    DataOps::averageCellToFace(*a_faceData[lvl],
                               *a_cellData[lvl],
                               a_domains[lvl],
                               a_tanGhosts,
                               a_faceInterval,
                               a_cellInterval,
                               a_average,
                               *a_faceIter[lvl],
                               *a_domainFaceIterLo[lvl],
                               *a_domainFaceIterHi[lvl]);
  }
}

void
DataOps::averageCellToFace(LevelData<EBFluxFAB>&                           a_faceData,
                           const LevelData<EBCellFAB>&                     a_cellData,
                           const ProblemDomain&                            a_domain,
                           const int                                       a_tanGhosts,
                           const Interval&                                 a_faceInterval,
                           const Interval&                                 a_cellInterval,
                           const Average&                                  a_average,
                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter,
                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_domainFaceIterLo,
                           LayoutData<std::array<FaceIterator, SpaceDim>>& a_domainFaceIterHi)
{
  CH_TIME("DataOps::averageCellToFace(LD<EBFluxFAB>, faceIter)");

  // The domain-face iterators exist for the valid boxes and for the boxes grown by one tangential ghost cell.
  CH_assert(a_tanGhosts == 0 || a_tanGhosts == 1);

  const int numVars   = a_cellInterval.size();
  const int cellBegin = a_cellInterval.begin();
  const int faceBegin = a_faceInterval.begin();

  CH_assert(a_faceInterval.size() == a_cellInterval.size());
  CH_assert(a_faceData.nComp() > a_faceInterval.end());
  CH_assert(a_cellData.nComp() > a_faceInterval.end());

  const DisjointBoxLayout& dbl = a_cellData.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& cellData    = a_cellData[din];
    const FArrayBox& cellDataReg = cellData.getFArrayBox();

    const EBISBox& ebisbox = cellData.getEBISBox();
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    for (int faceDir = 0; faceDir < SpaceDim; faceDir++) {
      EBFaceFAB& faceData    = a_faceData[din][faceDir];
      FArrayBox& faceDataReg = faceData.getFArrayBox();

      Box cellBox = dbl[din];
      for (int tanDir = 0; tanDir < SpaceDim; tanDir++) {
        if (tanDir != faceDir) {
          cellBox.grow(tanDir, a_tanGhosts);
        }
      }
      cellBox &= a_domain;

      CH_assert(cellData.getRegion().contains(cellBox));
      CH_assert(faceData.getCellRegion().contains(cellBox));

      Box faceBox = cellBox;
      faceBox.grow(faceDir, 1);
      faceBox &= a_domain;
      faceBox.grow(faceDir, -1);
      faceBox.surroundingNodes(faceDir);

      const IntVect shift = BASISV(faceDir);

      for (int ioff = 0; ioff < numVars; ioff++) {
        const int cellVar = cellBegin + ioff;
        const int faceVar = faceBegin + ioff;

        auto arithmeticRegular = [&](const IntVect& iv) -> void {
          const Real& cellHi = cellDataReg(iv, cellVar);
          const Real& cellLo = cellDataReg(iv - shift, cellVar);

          faceDataReg(iv, faceVar) = 0.5 * (cellHi + cellLo);
        };

        auto arithmeticIrregular = [&](const FaceIndex& face) -> void {
          const Real& cellHi = cellData(face.getVoF(Side::Hi), cellVar);
          const Real& cellLo = cellData(face.getVoF(Side::Lo), cellVar);

          faceData(face, faceVar) = 0.5 * (cellHi + cellLo);
        };

        auto harmonicRegular = [&](const IntVect& iv) -> void {
          const Real& cellHi = cellDataReg(iv, cellVar);
          const Real& cellLo = cellDataReg(iv - shift, cellVar);

          faceDataReg(iv, faceVar) = 2.0 * (cellHi * cellLo) / (cellHi + cellLo);
        };

        auto harmonicIrregular = [&](const FaceIndex& face) -> void {
          const Real& cellHi = cellData(face.getVoF(Side::Hi), cellVar);
          const Real& cellLo = cellData(face.getVoF(Side::Lo), cellVar);

          faceData(face, faceVar) = 2.0 * (cellHi * cellLo) / (cellHi + cellLo);
        };

        auto geometricRegular = [&](const IntVect& iv) -> void {
          const Real& cellHi = cellDataReg(iv, cellVar);
          const Real& cellLo = cellDataReg(iv - shift, cellVar);

          faceDataReg(iv, faceVar) = sqrt(cellLo * cellHi);
        };

        auto geometricIrregular = [&](const FaceIndex& face) -> void {
          const Real& cellHi = cellData(face.getVoF(Side::Hi), cellVar);
          const Real& cellLo = cellData(face.getVoF(Side::Lo), cellVar);

          faceData(face, faceVar) = sqrt(cellHi * cellLo);
        };

        switch (a_average) {
        case Average::Arithmetic: {
          BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, arithmeticRegular);
          BoxLoops::loop(a_faceIter[din][faceDir], arithmeticIrregular);

          break;
        }
        case Average::Harmonic: {
          BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, harmonicRegular);
          BoxLoops::loop(a_faceIter[din][faceDir], harmonicIrregular);

          break;
        }
        case Average::Geometric: {
          BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, geometricRegular);
          BoxLoops::loop(a_faceIter[din][faceDir], geometricIrregular);

          break;
        }
        default: {
          MayDay::Error("DataOps::averageCellToFace -- averaging method not supported");

          break;
        }
        }
      }

      // Fix up domain faces
      for (SideIterator sit; sit.ok(); ++sit) {

        const Box bndryBox = (sit() == Side::Lo) ? adjCellLo(a_domain, faceDir, -1) : adjCellHi(a_domain, faceDir, -1);
        const Box computeBox = cellBox & bndryBox;

        const IntVect faceShift = (sit() == Side::Lo) ? IntVect::Zero : BASISV(faceDir);

        auto domainFaceKernel = [&](const IntVect& iv) -> void {
          for (int ioff = 0; ioff < numVars; ioff++) {
            faceDataReg(iv + faceShift, faceBegin + ioff) = cellDataReg(iv, cellBegin + ioff);
          }
        };
        BoxLoops::loop<D_DECL(1, 1, 1)>(computeBox, domainFaceKernel);

        FaceIterator& bndryFaces = (sit() == Side::Lo) ? a_domainFaceIterLo[din][faceDir]
                                                       : a_domainFaceIterHi[din][faceDir];

        for (bndryFaces.reset(); bndryFaces.ok(); ++bndryFaces) {
          const FaceIndex& bndryFace = bndryFaces();
          const VolIndex&  bndryVoF  = bndryFace.getVoF(flip(sit()));

          for (int ioff = 0; ioff < numVars; ioff++) {
            const int cellVar = cellBegin + ioff;
            const int faceVar = faceBegin + ioff;

            faceData(bndryFace, faceVar) = cellData(bndryVoF, cellVar);
          }
        }
      }
    }
  }

  a_faceData.exchange();
}

void
DataOps::averageFaceToCell(EBAMRCellData&                                        a_cellData,
                           const EBAMRFluxData&                                  a_faceData,
                           const Vector<ProblemDomain>&                          a_domains,
                           const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::averageFaceToCell(EBAMRCellData, EBAMRFluxData, Vector<ProblemDomain>)");

  for (int lvl = 0; lvl < a_faceData.size(); lvl++) {
    DataOps::averageFaceToCell(*a_cellData[lvl], *a_faceData[lvl], a_domains[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::averageFaceToCell(LevelData<EBCellFAB>&       a_cellData,
                           const LevelData<EBFluxFAB>& a_fluxData,
                           const ProblemDomain& /*a_domain*/,
                           LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::averageFaceToCell(LD<EBCellFAB>, LD<EBCellFAB>, ProblemDomain)");

  CH_assert(a_fluxData.nComp() == a_cellData.nComp());

  const int numComp = a_cellData.nComp();

  const DataIterator dit = a_cellData.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       cellData = a_cellData[din];
    const EBFluxFAB& fluxData = a_fluxData[din];
    const EBISBox&   ebisbox  = cellData.getEBISBox();

    // Regions for the kernels.
    const Box&   cellBox = a_cellData.disjointBoxLayout()[din];
    VoFIterator& vofit   = a_vofIter[din];

    // Component loop.
    for (int comp = 0; comp < numComp; comp++) {

      // Hooks for single-valued data.
      BaseFab<Real>& cellreg = cellData.getSingleValuedFAB();

      // Irregular kernel. Same as the above except that we need to explicitly get the faces. Note that this is an
      // arithmetic average, i.e. not weighted by the face area fractions.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        cellData(vof, comp) = 0.0;

        int numFaces = 0;
        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            const Vector<FaceIndex>& faces = ebisbox.getFaces(vof, dir, sit());

            for (int i = 0; i < faces.size(); i++) {
              const FaceIndex& face = faces[i];

              cellData(vof, comp) += fluxData[dir](face, comp);
            }

            numFaces += static_cast<int>(faces.size());
          }
        }

        cellData(vof, comp) *= 1. / numFaces;
      };

      // Regular kernel. We compute phi(cell) = sum(phi(face))/sum(faces). The direction loop is
      // outside the cell loop (one initialization pass plus one accumulation pass per direction) so
      // each cell loop vectorizes.
      constexpr Real factor = 1. / (2 * SpaceDim);

      auto initKernel = [&](const IntVect& iv) -> void {
        cellreg(iv, comp) = 0.0;
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, initKernel);

      for (int dir = 0; dir < SpaceDim; dir++) {
        const BaseFab<Real>& facereg = fluxData[dir].getSingleValuedFAB();
        const IntVect        shift   = BASISV(dir);

        auto regularKernel = [&](const IntVect& iv) -> void {
          cellreg(iv, comp) += factor * (facereg(iv + shift, comp) + facereg(iv, comp));
        };

        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      }

      // Run the irregular kernel.
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  a_cellData.exchange();
}

void
DataOps::axby(LevelData<EBCellFAB>&       a_lhs,
              const LevelData<EBCellFAB>& a_x,
              const LevelData<EBCellFAB>& a_y,
              const Real                  a_a,
              const Real                  a_b) noexcept
{
  CH_TIME("DataOps::axby");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].axby(a_x[din], a_y[din], a_a, a_b);
  }
}

void
DataOps::compute(EBAMRCellData&                                        a_data,
                 const std::function<Real(const Real a_cellValue)>&    a_func,
                 const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter) noexcept
{
  CH_TIME("DataOps::compute(EBAMRCellData, std::function)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::compute(*a_data[lvl], a_func, *a_vofIter[lvl]);
  }
}

void
DataOps::compute(LevelData<EBCellFAB>&                              a_data,
                 const std::function<Real(const Real a_cellValue)>& a_func,
                 LayoutData<VoFIterator>&                           a_vofIter) noexcept
{
  CH_TIME("DataOps::compute(LevelData<EBCellFAB>, std::function)");

  const int nComp = a_data.nComp();

  const DataIterator& dit = a_data.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& data    = a_data[din];
    FArrayBox& dataReg = data.getFArrayBox();

    // Kernel regions
    const Box&   box   = a_data.disjointBoxLayout().get(din);
    VoFIterator& vofit = a_vofIter[din];

    // The regular kernel also runs over the single-valued cut cells, so the cut-cell results are computed first, from
    // the data as it was, and written after the regular kernel.
    std::vector<Real> irregResults;

    for (int comp = 0; comp < nComp; comp++) {
      // Not auto-vectorizable: the std::function callback cannot be inlined into the SIMD loop.
      auto regularKernel = [&](const IntVect& iv) -> void {
        dataReg(iv, comp) = a_func(dataReg(iv, comp));
      };
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        irregResults.emplace_back(a_func(data(vof, comp)));
      };

      size_t irregIndex = 0;

      auto writeKernel = [&](const VolIndex& vof) -> void {
        data(vof, comp) = irregResults[irregIndex];

        irregIndex++;
      };

      irregResults.clear();

      BoxLoops::loop(vofit, irregularKernel);
      BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
      BoxLoops::loop(vofit, writeKernel);
    }
  }
}

void
DataOps::dotProduct(MFAMRCellData& a_result, const MFAMRCellData& a_data1, const MFAMRCellData& a_data2)
{
  CH_TIME("DataOps::dotProduct(mfamrcell)");

  for (int lvl = 0; lvl < a_result.size(); lvl++) {
    DataOps::dotProduct(*a_result[lvl], *a_data1[lvl], *a_data2[lvl]);
  }
}

void
DataOps::dotProduct(LevelData<MFCellFAB>&       a_result,
                    const LevelData<MFCellFAB>& a_data1,
                    const LevelData<MFCellFAB>& a_data2)
{
  CH_TIME("DataOps::dotProduct(LD<MFCellFAB>)");

  CH_assert(a_data2.nComp() == a_data1.nComp());
  CH_assert(a_result.nComp() == 1);

  const DataIterator& dit = a_result.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFCellFAB&       result = a_result[din];
    const MFCellFAB& data1  = a_data1[din];
    const MFCellFAB& data2  = a_data2[din];
    const Box&       box    = a_result.disjointBoxLayout().get(din);

    for (int i = 0; i < result.numPhases(); i++) {
      EBCellFAB&       resultPhase = result.getPhase(i);
      const EBCellFAB& data1Phase  = data1.getPhase(i);
      const EBCellFAB& data2Phase  = data2.getPhase(i);

      const EBISBox& ebisbox = resultPhase.getEBISBox();
      // Cannot use prebuilt iterator: MFCellFAB provides its own per-phase EBISBox; there is no
      // AmrMesh-level per-phase pre-built iterator that covers both phases of an MF level.
      VoFIterator vofit(ebisbox.getIrregIVS(box), ebisbox.getEBGraph());
      DataOps::dotProduct(resultPhase, data1Phase, data2Phase, box, vofit);
    }
  }
}

void
DataOps::dotProduct(EBAMRCellData&                                        a_result,
                    const EBAMRCellData&                                  a_data1,
                    const EBAMRCellData&                                  a_data2,
                    const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::dotProduct(EBAMRCellData)");

  CH_assert(a_data1[0]->nComp() == a_data2[0]->nComp());
  CH_assert(a_result[0]->nComp() == 1);

  for (int lvl = 0; lvl < a_result.size(); lvl++) {
    DataOps::dotProduct(*a_result[lvl], *a_data1[lvl], *a_data2[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::dotProduct(LevelData<EBCellFAB>&       a_result,
                    const LevelData<EBCellFAB>& a_data1,
                    const LevelData<EBCellFAB>& a_data2,
                    LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::dotProduct(LD<EBCellFAB>)");

  CH_assert(a_data1.nComp() == a_data2.nComp());
  CH_assert(a_result.nComp() == 1);

  const DataIterator& dit = a_result.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       result = a_result[din];
    const EBCellFAB& data1  = a_data1[din];
    const EBCellFAB& data2  = a_data2[din];
    const Box&       box    = a_result.disjointBoxLayout().get(din);

    DataOps::dotProduct(result, data1, data2, box, a_vofIter[din]);
  }
}

void
DataOps::dotProduct(EBCellFAB&       a_result,
                    const EBCellFAB& a_data1,
                    const EBCellFAB& a_data2,
                    const Box&       a_box,
                    VoFIterator&     a_vofIter)
{
  CH_TIME("DataOps::dotProduct(EBCellFAB)");

  CH_assert(a_data1.nComp() == a_data2.nComp());
  CH_assert(a_result.nComp() == 1);

  const int dstComp = 0;
  const int numComp = a_data1.nComp();

  // Regular cells
  BaseFab<Real>&       resultReg = a_result.getSingleValuedFAB();
  const BaseFab<Real>& data1Reg  = a_data1.getSingleValuedFAB();
  const BaseFab<Real>& data2Reg  = a_data2.getSingleValuedFAB();

  VoFIterator& vofit = a_vofIter;

  // Cut-cell kernel. Same as the above but the data access is obviously different (because of multi-valued cells).
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    a_result(vof, dstComp) = 0.0;

    for (int comp = 0; comp < numComp; comp++) {
      a_result(vof, dstComp) += a_data1(vof, comp) * a_data2(vof, comp);
    }
  };

  // Regular dot product. The component loop is outside the cell loop (one initialization pass plus
  // one accumulation pass per component) so each cell loop vectorizes.
  auto initKernel = [&](const IntVect& iv) -> void {
    resultReg(iv, dstComp) = 0.0;
  };

  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, initKernel);

  for (int comp = 0; comp < numComp; comp++) {
    auto regularKernel = [&](const IntVect& iv) -> void {
      resultReg(iv, dstComp) += data1Reg(iv, comp) * data2Reg(iv, comp);
    };

    BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  }

  // Run the cut-cell kernel.
  BoxLoops::loop(vofit, irregularKernel);
}

void
DataOps::filterSmooth(EBAMRCellData& a_data, const Real a_alpha, const int a_stride, const bool a_zeroEB) noexcept
{
  CH_TIME("DataOps::filterSmooth(EBAMRCellData)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::filterSmooth(*a_data[lvl], a_alpha, a_stride, a_zeroEB);
  }
}

void
DataOps::filterSmooth(LevelData<EBCellFAB>& a_data,
                      const Real            a_alpha,
                      const int             a_stride,
                      const bool            a_zeroEB) noexcept
{
  CH_TIME("DataOps::filterSmooth(LevelData<EBCellFAB>)");

  const IntVect ghostVec = a_data.ghostVect();
  const int     nComp    = a_data.nComp();

  CH_assert(a_alpha >= 0.0);
  CH_assert(a_stride > 0);
  CH_assert(a_stride <= ghostVec[0]);

  for (int dir = 0; dir < SpaceDim; dir++) {
    if (ghostVec[dir] < a_stride) {
      MayDay::Error("DataOps::filterSmooth -- not enough ghost cells for input stride!");
    }
  }

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& data    = a_data[din];
    FArrayBox& dataReg = data.getFArrayBox();

    const Box            cellBox = dbl[din];
    const Box            dataBox = dataReg.box();
    const EBISBox&       ebisbox = a_data[din].getEBISBox();
    const EBGraph&       ebgraph = ebisbox.getEBGraph();
    const ProblemDomain& domain  = ebisbox.getDomain();

    // Cells handled by the cut-cell kernel: the irregular cells, plus every cell whose stencil can
    // reach a covered cell. A regular cell only ever sees a covered cell at a corner of its stencil,
    // and the cells between the two are irregular, so growing by the stride covers that case.
    IntVectSet irregCells = ebisbox.getIrregIVS(cellBox);
    irregCells.grow(a_stride);
    irregCells &= cellBox;

    // Cannot use prebuilt iterator: the IVS is grown by a_stride beyond the standard irregular IVS,
    // so it does not match any pre-built per-patch iterator.
    VoFIterator vofit(irregCells, ebgraph);

    // Storage for copy of input data.
    EBCellFAB clone;

    clone.define(ebisbox, dataBox, 1);
    FArrayBox& cloneReg = clone.getFArrayBox();

    for (int icomp = 0; icomp < nComp; icomp++) {

      // Do a copy.
      const Box validBox = dataBox & domain;
      clone.setVal(0.0);
      clone.copy(validBox, Interval(0, 0), validBox, data, Interval(icomp, icomp));
      if (a_zeroEB) {
        clone.setCoveredCellVal(0.0, 0, true);
      }

      // Fill ghost cells by extending the data on the inside of the domain. This ignores corner cells.
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          const Box insideBox = adjCellBox(domain.domainBox(), dir, sit(), -1) & cellBox;

          auto ghostKernel = [&](const IntVect& iv) -> void {
            for (int s = 1; s <= a_stride; s++) {
              cloneReg(iv + s * sign(sit()) * BASISV(dir)) = dataReg(iv, icomp);
            }
          };

          BoxLoops::loop<D_DECL(1, 1, 1)>(insideBox, ghostKernel);
        }
      }

#if CH_SPACEDIM == 2
      const Real A = std::pow(a_alpha, 2.0) * std::pow((1.0 - a_alpha) / 2.0, 0.0);
      const Real B = std::pow(a_alpha, 1.0) * std::pow((1.0 - a_alpha) / 2.0, 1.0);
      const Real C = std::pow(a_alpha, 0.0) * std::pow((1.0 - a_alpha) / 2.0, 2.0);

      const IntVect x = a_stride * BASISV(0);
      const IntVect y = a_stride * BASISV(1);

      auto regularKernel = [&](const IntVect& iv) -> void {
        dataReg(iv, icomp) = A * cloneReg(iv);
        dataReg(iv, icomp) += B * (cloneReg(iv + x) + cloneReg(iv - x) + cloneReg(iv + y) + cloneReg(iv - y));
        dataReg(iv, icomp) += C * (cloneReg(iv + x + y) + cloneReg(iv + x - y) + cloneReg(iv - x + y) +
                                   cloneReg(iv - x - y));
      };

#elif CH_SPACEDIM == 3
      const Real A = std::pow(a_alpha, 3.0) * std::pow((1.0 - a_alpha) / 2.0, 0.0);
      const Real B = std::pow(a_alpha, 2.0) * std::pow((1.0 - a_alpha) / 2.0, 1.0);
      const Real C = std::pow(a_alpha, 1.0) * std::pow((1.0 - a_alpha) / 2.0, 2.0);
      const Real D = std::pow(a_alpha, 0.0) * std::pow((1.0 - a_alpha) / 2.0, 3.0);

      const IntVect x = a_stride * BASISV(0);
      const IntVect y = a_stride * BASISV(1);
      const IntVect z = a_stride * BASISV(2);

      auto regularKernel = [&](const IntVect& iv) -> void {
        dataReg(iv, icomp) = A * cloneReg(iv);
        dataReg(iv, icomp) += B * (cloneReg(iv + x) + cloneReg(iv - x) + cloneReg(iv + y) + cloneReg(iv - y) +
                                   cloneReg(iv + z) + cloneReg(iv - z));
        dataReg(iv, icomp) += C * (cloneReg(iv + x + y) + cloneReg(iv + x - y) + cloneReg(iv - x + y) +
                                   cloneReg(iv - x - y));
        dataReg(iv, icomp) += C * (cloneReg(iv + x + z) + cloneReg(iv + x - z) + cloneReg(iv - x + z) +
                                   cloneReg(iv - x - z));
        dataReg(iv, icomp) += C * (cloneReg(iv + y + z) + cloneReg(iv + y - z) + cloneReg(iv - y + z) +
                                   cloneReg(iv - y - z));
        dataReg(iv, icomp) += D * (cloneReg(iv + x + y + z) + cloneReg(iv + x + y - z) + cloneReg(iv + x - y + z) +
                                   cloneReg(iv + x - y - z));
        dataReg(iv, icomp) += D * (cloneReg(iv - x + y + z) + cloneReg(iv - x + y - z) + cloneReg(iv - x - y + z) +
                                   cloneReg(iv - x - y - z));
      };
#else
      MayDay::Error("DataOps::filterSmooth -- dimensionality logic bust");
#endif

      // Weight for a neighbor at offset delta is the tensor product over the coordinate directions of
      // alpha (delta = 0) and beta (|delta| = stride), i.e. the same weights the regular kernel uses.
      const Real beta = 0.5 * (1.0 - a_alpha);

      // Cut-cell kernel. Neighbors that are covered, that lie outside the domain, or that cannot be
      // reached by a monotone path are dropped from the stencil, and their weight is put on the center.
      //
      // Reachability is symmetric -- if j is reachable from i then i is reachable from j -- so two cells
      // always assign each other the same weight. Moving the dropped weight onto the center makes the
      // rows sum to one, and symmetry then makes the columns sum to one as well. The first leaves a
      // uniform field uniform, the second conserves sum(phi). Dropping a neighbor without moving its
      // weight to the center would break both, and filling it with a covered value drains phi into
      // the EB.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect iv = vof.gridIndex();

        const Vector<VolIndex> neighbors = VofUtils::getVofsInRadius(vof,
                                                                     ebisbox,
                                                                     a_stride,
                                                                     VofUtils::Connectivity::MonotonePath,
                                                                     false);

        Real sumWeights = 0.0;
        Real sumPhi     = 0.0;

        for (int i = 0; i < neighbors.size(); i++) {
          const VolIndex& curVof = neighbors[i];
          const IntVect   delta  = curVof.gridIndex() - iv;

          // Outside validBox the clone holds no data. Leaving the weight on the center is what the
          // regular kernel achieves by extending the data outwards across the domain edge.
          if (!validBox.contains(curVof.gridIndex())) {
            continue;
          }

          // Keep only the offsets the tensor-product stencil uses: each component is zero or +/- stride.
          Real weight    = 1.0;
          bool onStencil = true;

          for (int dir = 0; dir < SpaceDim; dir++) {
            if (delta[dir] == 0) {
              weight *= a_alpha;
            }
            else if (delta[dir] == a_stride || delta[dir] == -a_stride) {
              weight *= beta;
            }
            else {
              onStencil = false;
            }
          }

          if (onStencil) {
            sumWeights += weight;
            sumPhi += weight * clone(curVof, 0);
          }
        }

        data(vof, icomp) = sumPhi + (1.0 - sumWeights) * clone(vof, 0);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::incr(MFAMRCellData& a_lhs, const MFAMRCellData& a_rhs, const Real a_scale) noexcept
{
  CH_TIME("DataOps::incr(MFAMRCellData)");

  CH_assert(a_lhs[0]->nComp() == a_rhs[0]->nComp());

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale);
  }
}

void
DataOps::incr(LevelData<MFCellFAB>& a_lhs, const LevelData<MFCellFAB>& a_rhs, const Real a_scale) noexcept
{
  CH_TIME("DataOps::incr(LD<MFCellFAB)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFCellFAB&       mfLHS = a_lhs[din];
    const MFCellFAB& mfRHS = a_rhs[din];

    mfLHS.plus(mfRHS, a_scale);
  }
}

void
DataOps::incr(EBAMRCellData& a_lhs, const EBAMRCellData& a_rhs, const Real& a_scale) noexcept
{
  CH_TIME("DataOps::incr(EBAMRCellData)");

  CH_assert(a_lhs[0]->nComp() == a_rhs[0]->nComp());

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale);
  }
}

void
DataOps::incr(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs, const Real& a_scale) noexcept
{
  CH_TIME("DataOps::incr(LD<EBCellFAB)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].plus(a_rhs[din], a_scale);
  }
}

void
DataOps::plus(EBAMRCellData&       a_lhs,
              const EBAMRCellData& a_rhs,
              const int            a_srcComp,
              const int            a_dstComp,
              const int            a_numComp)
{
  CH_TIME("DataOps::plus(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::plus(*a_lhs[lvl], *a_rhs[lvl], a_srcComp, a_dstComp, a_numComp);
  }
}

void
DataOps::plus(LevelData<EBCellFAB>&       a_lhs,
              const LevelData<EBCellFAB>& a_rhs,
              const int                   a_srcComp,
              const int                   a_dstComp,
              const int                   a_numComp)
{
  CH_TIME("DataOps::plus(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const EBCellFAB& rhs = a_rhs[din];

    lhs.plus(rhs, a_srcComp, a_dstComp, a_numComp);
  }
}

void
DataOps::incr(EBAMRFluxData& a_lhs, const EBAMRFluxData& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(EBAMRFluxData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale);
  }
}

void
DataOps::incr(LevelData<EBFluxFAB>& a_lhs, const LevelData<EBFluxFAB>& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(LD<EBFluxData>)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    DataOps::incr(a_lhs[din], a_rhs[din], a_scale);
  }
}

void
DataOps::incr(EBFluxFAB& a_lhs, const EBFluxFAB& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(EBFluxData)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  EBFluxFAB rhsClone;
  rhsClone.clone(a_rhs);

  for (int dir = 0; dir < SpaceDim; dir++) {
    EBFaceFAB& lhs = a_lhs[dir];

    rhsClone[dir] *= a_scale;
    lhs += rhsClone[dir];
  }
}

void
DataOps::incr(EBAMRIVData& a_lhs, const EBAMRIVData& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(EBAMRIVData, EBAMRIVData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale);
  }
}

void
DataOps::incr(LevelData<BaseIVFAB<Real>>& a_lhs, const LevelData<BaseIVFAB<Real>>& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(LD<BaseIVFAB>, LD<BaseIVFAB>, Real)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit     = a_lhs.dataIterator();
  const int           numComp = a_lhs.nComp();
  const int           nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>&       lhs = a_lhs[din];
    const BaseIVFAB<Real>& rhs = a_rhs[din];

    // Cannot use prebuilt iterator: the data lives on a BaseIVFAB whose IVS (irregular boundary
    // faces only) does not correspond to any per-patch pre-built VoFIterator.
    VoFIterator vofit(lhs.getIVS(), lhs.getEBGraph());

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < numComp; comp++) {
        lhs(vof, comp) += rhs(vof, comp) * a_scale;
      }
    };

    BoxLoops::loop(vofit, kernel);
  }
}

void
DataOps::incr(EBAMRIVData&                                          a_lhs,
              const EBAMRIVData&                                    a_rhs,
              const Real&                                           a_scale,
              const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::incr(EBAMRIVData, EBAMRIVData, Real, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale, *a_vofIter[lvl]);
  }
}

void
DataOps::incr(LevelData<BaseIVFAB<Real>>&       a_lhs,
              const LevelData<BaseIVFAB<Real>>& a_rhs,
              const Real&                       a_scale,
              LayoutData<VoFIterator>&          a_vofIter)
{
  CH_TIME("DataOps::incr(LD<BaseIVFAB>, vofIter)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>&       lhs = a_lhs[din];
    const BaseIVFAB<Real>& rhs = a_rhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < numComp; comp++) {
        lhs(vof, comp) += rhs(vof, comp) * a_scale;
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

void
DataOps::incr(EBAMRIFData& a_lhs, const EBAMRIFData& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(EBAMRIFData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale);
  }
}

void
DataOps::incr(LevelData<DomainFluxIFFAB>& a_lhs, const LevelData<DomainFluxIFFAB>& a_rhs, const Real& a_scale)
{
  CH_TIME("DataOps::incr(LD<DomainFluxIFFAB>)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    DomainFluxIFFAB&       lhs = a_lhs[din];
    const DomainFluxIFFAB& rhs = a_rhs[din];

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        BaseIFFAB<Real>&       curLHS = lhs(dir, sit());
        const BaseIFFAB<Real>& curRHS = rhs(dir, sit());

        const IntVectSet& ivs     = curLHS.getIVS();
        const EBGraph&    ebgraph = curLHS.getEBGraph();

        // Cannot use prebuilt iterator: the data lives on a BaseIFFAB whose IVS (EB boundary
        // faces only) does not correspond to any per-patch pre-built FaceIterator.
        FaceIterator faceit(ivs, ebgraph, dir, FaceStop::SurroundingWithBoundary);

        auto kernel = [&](const FaceIndex& face) -> void {
          for (int comp = 0; comp < numComp; comp++) {
            curLHS(face, comp) += curRHS(face, comp) * a_scale;
          }
        };

        BoxLoops::loop(faceit, kernel);
      }
    }
  }
}

void
DataOps::incr(EBAMRCellData&                                        a_lhs,
              const EBAMRIVData&                                    a_rhs,
              const Real                                            a_scale,
              const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::incr(EBAMRCellData, EBAMRIVData, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale, *a_vofIter[lvl]);
  }
}

void
DataOps::incr(LevelData<EBCellFAB>&             a_lhs,
              const LevelData<BaseIVFAB<Real>>& a_rhs,
              const Real                        a_scale,
              LayoutData<VoFIterator>&          a_vofIter)
{
  CH_TIME("DataOps::incr(LD<EBCellFAB>, LD<BaseIVFAB>, vofIter)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&             lhs = a_lhs[din];
    const BaseIVFAB<Real>& rhs = a_rhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < numComp; comp++) {
        lhs(vof, comp) += rhs(vof, comp) * a_scale;
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

void
DataOps::incr(EBAMRIVData&                                          a_lhs,
              const EBAMRCellData&                                  a_rhs,
              const Real                                            a_scale,
              const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::incr(EBAMRIVData, EBAMRCellData, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::incr(*a_lhs[lvl], *a_rhs[lvl], a_scale, *a_vofIter[lvl]);
  }
}

void
DataOps::incr(LevelData<BaseIVFAB<Real>>& a_lhs,
              const LevelData<EBCellFAB>& a_rhs,
              const Real                  a_scale,
              LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::incr(LD<BaseIVFAB>, LD<EBCellFAB>, vofIter)");

  CH_assert(a_lhs.nComp() == a_rhs.nComp());

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>& lhs = a_lhs[din];
    const EBCellFAB& rhs = a_rhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < numComp; comp++) {
        lhs(vof, comp) += rhs(vof, comp) * a_scale;
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

void
DataOps::copy(MFAMRCellData& a_dst, const MFAMRCellData& a_src)
{
  CH_TIME("DataOps::copy(MFAMRCellData)");

  for (int lvl = 0; lvl < a_dst.size(); lvl++) {
    CH_assert(a_dst[lvl]->nComp() == a_src[lvl]->nComp());

    if (a_src[lvl] != nullptr && a_dst[lvl] != nullptr) {
      a_src[lvl]->localCopyTo(*a_dst[lvl]);
    }
  }
}

void
DataOps::copy(EBAMRCellData& a_dst, const EBAMRCellData& a_src)
{
  CH_TIME("DataOps::copy(EBAMRCellData)");

  for (int lvl = 0; lvl < a_dst.size(); lvl++) {
    CH_assert(a_dst[lvl]->nComp() == a_src[lvl]->nComp());

    if (a_src[lvl] != nullptr && a_dst[lvl] != nullptr) {
      a_src[lvl]->localCopyTo(*a_dst[lvl]);
    }
  }
}

void
DataOps::copy(EBAMRIVData& a_dst, const EBAMRIVData& a_src)
{
  CH_TIME("DataOps::copy(EBAMRIVData)");

  for (int lvl = 0; lvl < a_dst.size(); lvl++) {
    CH_assert(a_dst[lvl]->nComp() == a_src[lvl]->nComp());

    if (a_src[lvl] != nullptr && a_dst[lvl] != nullptr) {
      a_src[lvl]->localCopyTo(*a_dst[lvl]);
    }
  }
}

void
DataOps::divide(EBAMRCellData& a_lhs, const EBAMRCellData& a_rhs, const int a_lhsComp, const int a_rhsComp)
{
  CH_TIME("DataOps::divide(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::divide(*a_lhs[lvl], *a_rhs[lvl], a_lhsComp, a_rhsComp);
  }
}

void
DataOps::divide(LevelData<EBCellFAB>&       a_lhs,
                const LevelData<EBCellFAB>& a_rhs,
                const int                   a_lhsComp,
                const int                   a_rhsComp)
{
  CH_TIME("DataOps::divide(EBAMRCellData)");

  CH_assert(a_lhs.nComp() > a_lhsComp);
  CH_assert(a_rhs.nComp() > a_rhsComp);

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const EBCellFAB& rhs = a_rhs[din];

    lhs.divide(rhs, a_rhsComp, a_lhsComp, 1);
  }
}

void
DataOps::divideByScalar(EBAMRCellData& a_lhs, const EBAMRCellData& a_rhs)
{
  CH_TIME("DataOps::divideByScalar(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::divideByScalar(*a_lhs[lvl], *a_rhs[lvl]);
  }
}

void
DataOps::divideByScalar(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("DataOps::divideByScalar(LD<EBCellFAB>)");

  const int numCompsLHS = a_lhs.nComp();

  CH_assert(a_rhs.nComp() == 1);
  CH_assert(a_lhs.nComp() >= 1);

  constexpr int rhsComp = 0;

  for (int lhsComp = 0; lhsComp < numCompsLHS; lhsComp++) {
    DataOps::divide(a_lhs, a_rhs, lhsComp, rhsComp);
  }
}

void
DataOps::divideFallback(EBAMRCellData&                                        a_numerator,
                        const EBAMRCellData&                                  a_denominator,
                        const EBAMRCellData&                                  a_fallback,
                        const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::divideFallback(EBAMRCellData)");

  for (int lvl = 0; lvl < a_numerator.size(); lvl++) {
    DataOps::divideFallback(*a_numerator[lvl], *a_denominator[lvl], *a_fallback[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::divideFallback(LevelData<EBCellFAB>&       a_numerator,
                        const LevelData<EBCellFAB>& a_denominator,
                        const LevelData<EBCellFAB>& a_fallback,
                        LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::LD<EBCellFAB>)");

  CH_assert(a_numerator.nComp() == a_denominator.nComp());
  CH_assert(a_numerator.nComp() == a_fallback.nComp());

  const DataIterator& dit = a_numerator.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       numerator   = a_numerator[din];
    const EBCellFAB& denominator = a_denominator[din];
    const EBCellFAB& fallback    = a_fallback[din];

    // Hooks to single-valued data.
    BaseFab<Real>&       regNumerator   = numerator.getSingleValuedFAB();
    const BaseFab<Real>& regDenominator = denominator.getSingleValuedFAB();
    const BaseFab<Real>& regFallback    = fallback.getSingleValuedFAB();

    // Kernel regions
    const Box    cellBox = a_numerator.disjointBoxLayout()[din];
    VoFIterator& vofit   = a_vofIter[din];

    // The regular kernel also runs over the single-valued cut cells, so the cut-cell results are computed first, from
    // the numerator as it was, and written after the regular kernel.
    std::vector<Real> irregResults;

    for (int comp = 0; comp < a_numerator.nComp(); comp++) {

      // Regular kernel.
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (std::abs(regDenominator(iv, comp)) > 0.0) {
          regNumerator(iv, comp) /= regDenominator(iv, comp);
        }
        else {
          regNumerator(iv, comp) = regFallback(iv, comp);
        }
      };

      // Irregular kernels. Same as the above but recall that we may have multi-valued cells.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const Real& denom = denominator(vof, comp);

        if (std::abs(denom) > 0.0) {
          irregResults.emplace_back(numerator(vof, comp) / denom);
        }
        else {
          irregResults.emplace_back(fallback(vof, comp));
        }
      };

      size_t irregIndex = 0;

      auto writeKernel = [&](const VolIndex& vof) -> void {
        numerator(vof, comp) = irregResults[irregIndex];

        irregIndex++;
      };

      irregResults.clear();

      // Run the kernels.
      BoxLoops::loop(vofit, irregularKernel);
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, writeKernel);
    }
  }
}

void
DataOps::divideFallback(EBAMRCellData&                                        a_numerator,
                        const EBAMRCellData&                                  a_denominator,
                        const Real                                            a_fallback,
                        const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::divideFallback(EBAMRCellData)");

  for (int lvl = 0; lvl < a_numerator.size(); lvl++) {
    DataOps::divideFallback(*a_numerator[lvl], *a_denominator[lvl], a_fallback, *a_vofIter[lvl]);
  }
}

void
DataOps::divideFallback(LevelData<EBCellFAB>&       a_numerator,
                        const LevelData<EBCellFAB>& a_denominator,
                        const Real                  a_fallback,
                        LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::divdeFallback");

  CH_assert(a_numerator.nComp() == a_denominator.nComp());

  const DataIterator& dit = a_numerator.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       numerator   = a_numerator[din];
    const EBCellFAB& denominator = a_denominator[din];

    // Hook to single-valued data.
    BaseFab<Real>&       regNumerator   = numerator.getSingleValuedFAB();
    const BaseFab<Real>& regDenominator = denominator.getSingleValuedFAB();

    // Kernel regions
    const Box    cellBox = a_numerator.disjointBoxLayout()[din];
    VoFIterator& vofit   = a_vofIter[din];

    // The regular kernel also runs over the single-valued cut cells, so the cut-cell results are computed first, from
    // the numerator as it was, and written after the regular kernel.
    std::vector<Real> irregResults;

    for (int comp = 0; comp < a_numerator.nComp(); comp++) {

      // Regular kernel.
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (std::abs(regDenominator(iv, comp)) > 0.0) {
          regNumerator(iv, comp) /= regDenominator(iv, comp);
        }
        else {
          regNumerator(iv, comp) = a_fallback;
        }
      };

      // Irregular kernels. Same as the above but recall that we may have multi-valued cells.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const Real& denom = denominator(vof, comp);

        if (std::abs(denom) > 0.0) {
          irregResults.emplace_back(numerator(vof, comp) / denom);
        }
        else {
          irregResults.emplace_back(a_fallback);
        }
      };

      size_t irregIndex = 0;

      auto writeKernel = [&](const VolIndex& vof) -> void {
        numerator(vof, comp) = irregResults[irregIndex];

        irregIndex++;
      };

      irregResults.clear();

      // Run the kernels.
      BoxLoops::loop(vofit, irregularKernel);
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, writeKernel);
    }
  }
}

void
DataOps::floor(EBAMRCellData&                                        a_lhs,
               const Real                                            a_value,
               const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::floor(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::floor(*a_lhs[lvl], a_value, *a_vofIter[lvl]);
  }
}

void
DataOps::floor(LevelData<EBCellFAB>& a_lhs, const Real a_value, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::floor(LD<EBCelLFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& lhs     = a_lhs[din];
    const Box  box     = lhs.getRegion(); // Note: all cells are floored (ghosts also)
    const int  numComp = a_lhs.nComp();

    // Hook to single-valued data.
    BaseFab<Real>& lhs_reg = lhs.getSingleValuedFAB();

    VoFIterator& vofit = a_vofIter[din];

    // Components loop -- we do all components.
    for (int comp = 0; comp < numComp; comp++) {

      // Regular kernel.
      auto regularKernel = [&](const IntVect& iv) -> void {
        lhs_reg(iv, comp) = std::max(a_value, lhs_reg(iv, comp));
      };

      // Irregular kernel
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        lhs(vof, comp) = std::max(a_value, lhs(vof, comp));
      };

      // Execute the kernels.
      BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::floor(EBAMRIVData& a_lhs, const Real a_value, const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::floor(EBAMRIVData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::floor(*a_lhs[lvl], a_value, *a_vofIter[lvl]);
  }
}

void
DataOps::floor(LevelData<BaseIVFAB<Real>>& a_lhs, const Real a_value, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::floor(LD<BaseIVFAB<Real> >)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>& lhs   = a_lhs[din];
    VoFIterator&     vofit = a_vofIter[din];

    for (int comp = 0; comp < numComp; comp++) {
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        lhs(vof, comp) = std::max(a_value, lhs(vof, comp));
      };

      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::roof(EBAMRCellData& a_lhs, const Real a_value, const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::roof(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::roof(*a_lhs[lvl], a_value, *a_vofIter[lvl]);
  }
}

void
DataOps::roof(LevelData<EBCellFAB>& a_lhs, const Real a_value, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::roof(LD<EBCelLFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& lhs     = a_lhs[din];
    const Box  box     = lhs.getRegion(); // Note: all cells are roofed (ghosts also)
    const int  numComp = a_lhs.nComp();

    // Hook to single-valued data.
    BaseFab<Real>& lhs_reg = lhs.getSingleValuedFAB();

    VoFIterator& vofit = a_vofIter[din];

    // Components loop -- we do all components.
    for (int comp = 0; comp < numComp; comp++) {

      // Regular kernel.
      auto regularKernel = [&](const IntVect& iv) -> void {
        lhs_reg(iv, comp) = std::min(a_value, lhs_reg(iv, comp));
      };

      // Irregular kernel
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        lhs(vof, comp) = std::min(a_value, lhs(vof, comp));
      };

      // Execute the kernels.
      BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::roof(EBAMRIVData& a_lhs, const Real a_value, const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::roof(EBAMRIVData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::roof(*a_lhs[lvl], a_value, *a_vofIter[lvl]);
  }
}

void
DataOps::roof(LevelData<BaseIVFAB<Real>>& a_lhs, const Real a_value, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::roof(LD<BaseIVFAB<Real> >)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int numComp = a_lhs.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>& lhs   = a_lhs[din];
    VoFIterator&     vofit = a_vofIter[din];

    for (int comp = 0; comp < numComp; comp++) {
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        lhs(vof, comp) = std::min(a_value, lhs(vof, comp));
      };

      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::max(EBAMRCellData&                                        a_data,
             const EBAMRCellData&                                  a_data1,
             const EBAMRCellData&                                  a_data2,
             const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::max(EBAMRCellData x3)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::max(*a_data[lvl], *a_data1[lvl], *a_data2[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::max(LevelData<EBCellFAB>&       a_data,
             const LevelData<EBCellFAB>& a_data1,
             const LevelData<EBCellFAB>& a_data2,
             LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::max(LD<EBCellFAB> x3)");

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = a_data.dataIterator();

  const int numComp = a_data.nComp();
  const int nbox    = dit.size();

  CH_assert(a_data1.nComp() == numComp);
  CH_assert(a_data2.nComp() == numComp);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       data  = a_data[din];
    const EBCellFAB& data1 = a_data1[din];
    const EBCellFAB& data2 = a_data2[din];

    FArrayBox&       dataReg  = data.getFArrayBox();
    const FArrayBox& data1Reg = data1.getFArrayBox();
    const FArrayBox& data2Reg = data2.getFArrayBox();

    auto irregularKernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < numComp; comp++) {
        data(vof, comp) = std::max(data1(vof, comp), data2(vof, comp));
      }
    };

    // Regions for the kernels.
    const Box&   cellBox = dbl[din];
    VoFIterator& vofit   = a_vofIter[din];

    // Run kernels. The component loop is outside the cell loop so the (elementwise) cell loop
    // vectorizes.
    for (int comp = 0; comp < numComp; comp++) {
      auto regularKernel = [&](const IntVect& iv) -> void {
        dataReg(iv, comp) = std::max(data1Reg(iv, comp), data2Reg(iv, comp));
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    }

    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
DataOps::getMaxMin(Real&                                                 a_max,
                   Real&                                                 a_min,
                   EBAMRCellData&                                        a_data,
                   const int                                             a_comp,
                   const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::getMaxMin(EBAMRCellData)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = +std::numeric_limits<Real>::max();

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    Real lvlMax = -std::numeric_limits<Real>::max();
    Real lvlMin = +std::numeric_limits<Real>::max();

    DataOps::getMaxMin(lvlMax, lvlMin, *a_data[lvl], a_comp, *a_vofIter[lvl]);

    a_max = std::max(a_max, lvlMax);
    a_min = std::min(a_min, lvlMin);
  }
}

void
DataOps::getMaxMin(Real&                    a_max,
                   Real&                    a_min,
                   LevelData<EBCellFAB>&    a_data,
                   const int                a_comp,
                   LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::getMaxMin(LD<EBCellFAB>)");

  CH_assert(a_data.nComp() > a_comp);

  a_max = -std::numeric_limits<Real>::max();
  a_min = std::numeric_limits<Real>::max();

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(max : a_max) reduction(min : a_min)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& data    = a_data[din];
    const FArrayBox& dataReg = data.getFArrayBox();

    // Not auto-vectorizable: floating-point min/max reductions are only vectorized under
    // -ffinite-math-only, which is unsafe here (this routine is used to detect non-finite data).
    auto regularKernel = [&](const IntVect& iv) -> void {
      a_max = std::max(a_max, dataReg(iv, a_comp));
      a_min = std::min(a_min, dataReg(iv, a_comp));
    };

    auto irregularKernel = [&](const VolIndex& vof) -> void {
      a_max = std::max(a_max, data(vof, a_comp));
      a_min = std::min(a_min, data(vof, a_comp));
    };

    const Box&   cellBox = dbl[din];
    VoFIterator& vofit   = a_vofIter[din];

    BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }

  a_max = ParallelOps::max(a_max);
  a_min = ParallelOps::min(a_min);
}

void
DataOps::getMaxMin(Real&                                                                  a_max,
                   Real&                                                                  a_min,
                   EBAMRFluxData&                                                         a_data,
                   const int                                                              a_comp,
                   Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter) noexcept
{
  CH_TIME("DataOps::getMaxMin(Real, Real, EBAMRFluxData, int, faceIter)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = +std::numeric_limits<Real>::max();

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    Real lvlMax = -std::numeric_limits<Real>::max();
    Real lvlMin = +std::numeric_limits<Real>::max();

    DataOps::getMaxMin(lvlMax, lvlMin, *a_data[lvl], a_comp, *a_faceIter[lvl]);

    a_max = std::max(a_max, lvlMax);
    a_min = std::min(a_min, lvlMin);
  }
}

void
DataOps::getMaxMin(Real&                                           a_max,
                   Real&                                           a_min,
                   LevelData<EBFluxFAB>&                           a_data,
                   const int                                       a_comp,
                   LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter) noexcept
{
  CH_TIME("DataOps::getMaxMin(Real, Real, LD<EBFluxFAB>, int, faceIter)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = +std::numeric_limits<Real>::max();

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime) reduction(max : a_max) reduction(min : a_min)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box cellBox = dbl[din];

    for (int dir = 0; dir < SpaceDim; dir++) {
      const EBFaceFAB& data    = a_data[din][dir];
      const FArrayBox& dataReg = data.getFArrayBox();

      auto regularKernel = [&](const IntVect& iv) {
        a_max = std::max(a_max, dataReg(iv, a_comp));
        a_min = std::min(a_min, dataReg(iv, a_comp));
      };

      auto irregularKernel = [&](const FaceIndex& f) {
        a_max = std::max(a_max, data(f, a_comp));
        a_min = std::min(a_min, data(f, a_comp));
      };

      const Box faceBox = surroundingNodes(cellBox, dir);

      BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, regularKernel);
      BoxLoops::loop(a_faceIter[din][dir], irregularKernel);
    }
  }
}

void
DataOps::getMaxMin(Vector<Real>& a_max, Vector<Real>& a_min, Vector<EBAMRCellData>& a_data)
{
  CH_TIME("DataOps::getMaxMin(Vector<EBAMRCellData>)");

  a_max.resize(a_data.size(), -std::numeric_limits<Real>::max());
  a_min.resize(a_data.size(), std::numeric_limits<Real>::max());

  constexpr int comp    = 0;
  constexpr int numComp = 1;

  for (int i = 0; i < a_data.size(); i++) {
    CH_assert(a_data[i][0]->nComp() == numComp);

    Vector<RefCountedPtr<LayoutData<VoFIterator>>> vofIter(a_data[i].size());
    for (int lvl = 0; lvl < a_data[i].size(); lvl++) {
      const DisjointBoxLayout& dbl = a_data[i][lvl]->disjointBoxLayout();
      vofIter[lvl]                 = RefCountedPtr<LayoutData<VoFIterator>>(new LayoutData<VoFIterator>(dbl));
      for (DataIterator dit = dbl.dataIterator(); dit.ok(); ++dit) {
        const EBCellFAB& fab     = (*a_data[i][lvl])[dit()];
        const EBISBox&   ebisbox = fab.getEBISBox();
        (*vofIter[lvl])[dit()].define(ebisbox.getIrregIVS(dbl.get(dit())), ebisbox.getEBGraph());
      }
    }

    DataOps::getMaxMin(a_max[i], a_min[i], a_data[i], comp, vofIter);
  }
}

void
DataOps::getMaxMinNorm(Real&                                                 a_max,
                       Real&                                                 a_min,
                       EBAMRCellData&                                        a_data,
                       const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::getMaxMinNorm(EBAMRCellData)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = std::numeric_limits<Real>::max();

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    Real lvlMax;
    Real lvlMin;

    DataOps::getMaxMinNorm(lvlMax, lvlMin, *a_data[lvl], *a_vofIter[lvl]);

    a_max = std::max(a_max, lvlMax);
    a_min = std::min(a_min, lvlMin);
  }
}

void
DataOps::getMaxMinNorm(Real& a_max, Real& a_min, LevelData<EBCellFAB>& a_data, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::LD<EBCelLFAB>");

  a_max = -std::numeric_limits<Real>::max();
  a_min = std::numeric_limits<Real>::max();

  const DataIterator& dit = a_data.dataIterator();

  const int numComp = a_data.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime) reduction(min : a_min) reduction(max : a_max)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&       box     = a_data.disjointBoxLayout().get(din);
    const EBCellFAB& data    = a_data[din];
    const EBISBox&   ebisbox = data.getEBISBox();

    // Hook to single-valued data
    const BaseFab<Real>& dataReg = data.getSingleValuedFAB();

    VoFIterator& vofit = a_vofIter[din];

    // Regular kernel. This computes the max/min values from sqrt(x1*x1 + x2*x2 + x3*x3 + ...).
    // Not auto-vectorizable: floating-point min/max reductions are only vectorized under
    // -ffinite-math-only, which is unsafe here (this routine is used to detect non-finite data).
    // Covered cells are skipped, since their data can be bogus.
    auto regularKernel = [&](const IntVect& iv) -> void {
      if (!ebisbox.isCovered(iv)) {
        Real curValue = 0.0;
        for (int comp = 0; comp < numComp; comp++) {
          curValue += dataReg(iv, comp) * dataReg(iv, comp);
        }
        curValue = sqrt(curValue);

        a_max = std::max(a_max, curValue);
        a_min = std::min(a_min, curValue);
      }
    };

    // Irregular kernel. This computes the max/min values from sqrt(x1*x1 + x2*x2 + x3*x3 + ...).
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      Real cur = 0.0;
      for (int comp = 0; comp < numComp; comp++) {
        cur += data(vof, comp) * data(vof, comp);
      }
      cur = sqrt(cur);

      a_max = std::max(a_max, cur);
      a_min = std::min(a_min, cur);
    };

    // Run the kernels.
    BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }

  // If running with MPI then we need to reduce the result.
  a_max = ParallelOps::max(a_max);
  a_min = ParallelOps::min(a_min);
}

void
DataOps::getMaxMinNorm(Real&                                                 a_max,
                       Real&                                                 a_min,
                       EBAMRIVData&                                          a_data,
                       const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::getMaxMinNorm(EBAMRIVData)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = +std::numeric_limits<Real>::max();

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    Real lvlMax;
    Real lvlMin;

    DataOps::getMaxMinNorm(lvlMax, lvlMin, *a_data[lvl], *a_vofIter[lvl]);

    a_max = std::max(a_max, lvlMax);
    a_min = std::min(a_min, lvlMin);
  }
}

void
DataOps::getMaxMinNorm(Real& a_max, Real& a_min, LevelData<BaseIVFAB<Real>>& a_data, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::getMaxMinNorm(LD<BaseIVFAB>)");

  a_max = -std::numeric_limits<Real>::max();
  a_min = +std::numeric_limits<Real>::max();

  const DataIterator& dit = a_data.dataIterator();

  const int numComp = a_data.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime) reduction(min : a_min) reduction(max : a_max)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const BaseIVFAB<Real>& data  = a_data[din];
    VoFIterator&           vofit = a_vofIter[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      Real cur = 0.0;
      for (int comp = 0; comp < numComp; comp++) {
        cur += data(vof, comp) * data(vof, comp);
      }
      cur = sqrt(cur);

      a_max = std::max(a_max, cur);
      a_min = std::min(a_min, cur);
    };

    BoxLoops::loop(vofit, kernel);
  }

  // If running with MPI then we need to reduce the result.
  a_max = ParallelOps::max(a_max);
  a_min = ParallelOps::min(a_min);
}

void
DataOps::invert(EBAMRFluxData&                                                         a_data,
                Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter)
{
  CH_TIME("DataOps::invert(EBAMRFluxData, faceIter)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::invert(*a_data[lvl], *a_faceIter[lvl]);
  }
}

void
DataOps::invert(LevelData<EBFluxFAB>& a_data, LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter)
{
  CH_TIME("DataOps::invert(LD<EBFluxFAB>, faceIter)");

  const DataIterator& dit = a_data.dataIterator();

  const int numComp = a_data.nComp();
  const int nbox    = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = a_data.disjointBoxLayout().get(din);

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB& data = a_data[din][dir];

      const Box facebox = surroundingNodes(box, dir);
      EBFaceFAB cpy(data.getEBISBox(), box, dir, numComp);
      cpy.setVal(0.0);
      cpy += data;

      BaseFab<Real>& dataReg = data.getSingleValuedFAB();

      for (int comp = 0; comp < numComp; comp++) {

        auto regularKernel = [&](const IntVect& iv) -> void {
          dataReg(iv, comp) = 1. / dataReg(iv, comp);
        };

        auto irregularKernel = [&](const FaceIndex& face) -> void {
          data(face, comp) = 1. / cpy(face, comp);
        };

        BoxLoops::loop<D_DECL(1, 1, 1)>(facebox, regularKernel);
        BoxLoops::loop(a_faceIter[din][dir], irregularKernel);
      }
    }
  }
}

void
DataOps::kappaSum(Real&                       a_mass,
                  const LevelData<EBCellFAB>& a_lhs,
                  const LevelData<EBCellFAB>& a_regularMask,
                  const int                   a_comp,
                  LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::kappaSum");

  CH_assert(a_lhs.nComp() > a_comp);

  a_mass = 0.;

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : a_mass)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& lhs    = a_lhs[din];
    const FArrayBox& lhsReg = lhs.getFArrayBox();

    const Box      cellbox = dbl[din];
    const EBISBox& ebisbox = lhs.getEBISBox();

    // Regular-cell mask (1 in regular cells, 0 in covered/irregular cells). Replaces the per-cell
    // ebisbox.isRegular(iv) query so the kernel reads contiguous data.
    const FArrayBox& maskReg = a_regularMask[din].getFArrayBox();

    // Accumulate into a local so the inner loop vectorizes as a reduction. a_mass is a reference
    // parameter (and OpenMP reduction variable), which the vectorizer cannot reduce into directly.
    Real boxMass = 0.0;

    auto regularKernel = [&](const IntVect& iv) -> void {
      boxMass += maskReg(iv, 0) * lhsReg(iv, a_comp);
    };

    auto irregularKernel = [&](const VolIndex& vof) -> void {
      boxMass += ebisbox.volFrac(vof) * lhs(vof, a_comp);
    };

    VoFIterator& vofit = a_vofIter[din];

    BoxLoops::loop<D_DECL(1, 1, 1)>(cellbox, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);

    a_mass += boxMass;
  }

  a_mass = ParallelOps::sum(a_mass);
}

void
DataOps::kappaScale(EBAMRCellData& a_data, const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter) noexcept
{
  CH_TIME("DataOps::kappaScale(EBAMRCellData");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::kappaScale(*a_data[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::kappaScale(LevelData<EBCellFAB>& a_data, LayoutData<VoFIterator>& a_vofIter) noexcept
{
  CH_TIME("DataOps::kappaScale(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& data = a_data[din];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisbox = data.getEBISBox();

    VoFIterator& vofit = a_vofIter[din];

    for (int comp = 0; comp < a_data.nComp(); comp++) {

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        data(vof, comp) *= ebisbox.volFrac(vof);
      };

      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
DataOps::kappaScale(MFAMRCellData&                                        a_data,
                    const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase0,
                    const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase1) noexcept
{
  CH_TIME("DataOps::kappaScale(MFAMRCellData, vofIter)");

  const RefCountedPtr<LayoutData<VoFIterator>> nullIter;

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    const RefCountedPtr<LayoutData<VoFIterator>> iter0 = (lvl < a_vofIterPhase0.size()) ? a_vofIterPhase0[lvl]
                                                                                        : nullIter;
    const RefCountedPtr<LayoutData<VoFIterator>> iter1 = (lvl < a_vofIterPhase1.size()) ? a_vofIterPhase1[lvl]
                                                                                        : nullIter;
    DataOps::kappaScale(*a_data[lvl], iter0, iter1);
  }
}

void
DataOps::kappaScale(LevelData<MFCellFAB>&                         a_data,
                    const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase0,
                    const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase1) noexcept
{
  CH_TIME("DataOps::kappaScale(LD<MFCellFAB>, vofIter)");

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFCellFAB& mfdata = a_data[din];

    for (int iphase = 0; iphase < mfdata.numPhases(); iphase++) {
      const RefCountedPtr<LayoutData<VoFIterator>>& vofIter = (iphase == 0) ? a_vofIterPhase0 : a_vofIterPhase1;
      if (vofIter.isNull())
        continue;

      EBCellFAB&     data    = mfdata.getPhase(iphase);
      const EBISBox& ebisbox = data.getEBISBox();

      for (int comp = 0; comp < data.nComp(); comp++) {
        auto irregularKernel = [&](const VolIndex& vof) -> void {
          data(vof, comp) *= ebisbox.volFrac(vof);
        };
        BoxLoops::loop((*vofIter)[din], irregularKernel);
      }
    }
  }
}

void
DataOps::volumeScale(EBAMRCellData& a_data, const Vector<RealVect>& a_dx, const RealVect& a_probLo)
{
  CH_TIME("DataOps::volumeScale(EBAMRCellData, Vector<RealVect>, RealVect)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::volumeScale(*a_data[lvl], a_dx[lvl], a_probLo);
  }
}

void
DataOps::volumeScale(LevelData<EBCellFAB>& a_data, const RealVect& a_dx, const RealVect& a_probLo)
{
  CH_TIME("DataOps::volumeScale(LD<EBCellFAB>, RealVect, RealVect)");

  if (!Measure::axisymmetric) {
    DataOps::scale(a_data, a_dx.product());

    return;
  }

  const DataIterator& dit = a_data.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& data    = a_data[din];
    FArrayBox& dataReg = data.getFArrayBox();

    const Box      box   = dataReg.box();
    const EBGraph& graph = data.getEBISBox().getEBGraph();
    const int      ncomp = data.nComp();

    auto regularKernel = [&](const IntVect& iv) -> void {
      const Real volume = Measure::cellVolume(iv, a_dx, a_probLo);

      for (int comp = 0; comp < ncomp; comp++) {
        dataReg(iv, comp) *= volume;
      }
    };

    // multi-valued cells are stored apart from the regular data
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const Real volume = Measure::cellVolume(vof.gridIndex(), a_dx, a_probLo);

      for (int comp = 0; comp < ncomp; comp++) {
        data(vof, comp) *= volume;
      }
    };

    VoFIterator vofit(graph.getMultiCells(box), graph);

    BoxLoops::loop(box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
DataOps::multiply(EBAMRCellData& a_lhs, const EBAMRCellData& a_rhs)
{
  CH_TIME("DataOps::multiply(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::multiply(*a_lhs[lvl], *a_rhs[lvl]);
  }
}

void
DataOps::multiply(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("DataOps::multiply(LD<EBCellFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din] *= a_rhs[din];
  }
}

void
DataOps::multiply(EBAMRFluxData& a_lhs, const EBAMRFluxData& a_rhs)
{
  CH_TIME("DataOps::multiply(EBAMRFluxData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::multiply(*a_lhs[lvl], *a_rhs[lvl]);
  }
}

void
DataOps::multiply(LevelData<EBFluxFAB>& a_lhs, const LevelData<EBFluxFAB>& a_rhs)
{
  CH_TIME("DataOps::multiply(LD<EBFluxFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din] *= a_rhs[din];
  }
}

void
DataOps::multiply(EBAMRIVData&                                          a_lhs,
                  const EBAMRIVData&                                    a_rhs,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::multiply(EBAMRIVData, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::multiply(*a_lhs[lvl], *a_rhs[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::multiply(LevelData<BaseIVFAB<Real>>&       a_lhs,
                  const LevelData<BaseIVFAB<Real>>& a_rhs,
                  LayoutData<VoFIterator>&          a_vofIter)
{
  CH_TIME("DataOps::multiply(LD<BaseIVFAB>, vofIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int ncomp = a_lhs.nComp();
  const int nbox  = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>&       lhs = a_lhs[din];
    const BaseIVFAB<Real>& rhs = a_rhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < ncomp; comp++) {
        lhs(vof, comp) *= rhs(vof, comp);
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

void
DataOps::multiplyScalar(EBAMRCellData& a_lhs, const EBAMRCellData& a_rhs)
{
  CH_TIME("DataOps::multiplyScalar(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::multiplyScalar(*a_lhs[lvl], *a_rhs[lvl]);
  }
}

void
DataOps::multiplyScalar(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("DataOps::multiplyScalar(LD<EBCellFAB>)");

  CH_assert(a_rhs.nComp() == 1);

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const EBCellFAB& rhs = a_rhs[din];

    for (int comp = 0; comp < lhs.nComp(); comp++) {
      lhs.mult(rhs, 0, comp, 1);
    }
  }
}

void
DataOps::multiplyScalar(EBAMRIVData&                                          a_lhs,
                        const EBAMRIVData&                                    a_rhs,
                        const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::multiplyScalar(EBAMRIVData, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::multiplyScalar(*a_lhs[lvl], *a_rhs[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::multiplyScalar(LevelData<BaseIVFAB<Real>>&       a_lhs,
                        const LevelData<BaseIVFAB<Real>>& a_rhs,
                        LayoutData<VoFIterator>&          a_vofIter)
{
  CH_TIME("DataOps::multiplyScalar(LD<BaseIVFAB>, vofIter)");

  CH_assert(a_rhs.nComp() == 1);

  const DataIterator& dit = a_lhs.dataIterator();

  const int ncomp = a_lhs.nComp();
  const int nbox  = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>&       lhs = a_lhs[din];
    const BaseIVFAB<Real>& rhs = a_rhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < ncomp; comp++) {
        lhs(vof, comp) *= rhs(vof, 0);
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

Real
DataOps::norm(const LevelData<EBCellFAB>& a_data,
              const LevelData<EBCellFAB>& a_regularMask,
              const int                   a_p,
              LayoutData<VoFIterator>&    a_vofIter,
              const int                   a_comp)
{
  CH_TIME("DataOps::norm");

  Real L = 0.0;

  const DisjointBoxLayout& dbl = a_data.disjointBoxLayout();
  const DataIterator&      dit = a_data.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : L)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& data    = a_data[din];
    const FArrayBox& dataReg = data.getFArrayBox();

    const Box cellBox = dbl[din];

    // Regular-cell mask (1 in regular cells, 0 in covered/irregular cells). Multiplied into the data
    // before abs()/pow() so that covered cells (which may hold bogus values) contribute exactly 0 and
    // the per-cell ebisbox.isRegular(iv) query is avoided.
    const FArrayBox& maskReg = a_regularMask[din].getFArrayBox();

    VoFIterator& vofit = a_vofIter[din];

    if (a_p == 0) {
      // Local accumulator, combined into the OpenMP reduction variable after the kernels.
      // Not auto-vectorizable: the floating-point max-reduction is only vectorized under
      // -ffinite-math-only, which is unsafe for a norm (it must be able to detect non-finite data).
      Real Lbox = 0.0;

      auto regularKernel = [&](const IntVect& iv) -> void {
        Lbox = std::max(Lbox, std::abs(maskReg(iv, 0) * dataReg(iv, a_comp)));
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        Lbox = std::max(Lbox, std::abs(data(vof, a_comp)));
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);

      L = std::max(L, Lbox);
    }
    else if (a_p > 0) {
      // Local accumulator, combined into the OpenMP reduction variable after the kernels. The
      // sum-reduction itself vectorizes, but std::pow with a runtime integer exponent does not, so
      // this kernel is not auto-vectorizable (special-case p==1/p==2 if vectorization is needed).
      Real Lbox = 0.0;

      auto regularKernel = [&](const IntVect& iv) -> void {
        Lbox += std::pow(std::abs(maskReg(iv, 0) * dataReg(iv, a_comp)), a_p);
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        Lbox += std::pow(std::abs(data(vof, a_comp)), a_p);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);

      L += Lbox;
    }
  }

  if (a_p == 0) {
    L = ParallelOps::max(L);
  }
  else if (a_p > 0) {
    L = ParallelOps::sum(L);
  }
  else {
    MayDay::Error("DataOps::norm -- norm must be 'a_p >= 0'");
  }

  return L;
}

void
DataOps::scale(MFAMRCellData& a_lhs, const Real& a_scale) noexcept
{
  CH_TIME("DataOps::scale(MFAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::scale(*a_lhs[lvl], a_scale);
  }
}

void
DataOps::scale(LevelData<MFCellFAB>& a_lhs, const Real& a_scale) noexcept

{
  CH_TIME("DataOps::scale(LD<MFCellFAB>)");

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].mult(a_scale);
  }
}

void
DataOps::scale(MFAMRFluxData& a_lhs, const Real& a_scale)
{
  CH_TIME("DataOps::scale(MFAMRFluxData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::scale(*a_lhs[lvl], a_scale);
  }
}

void
DataOps::scale(LevelData<MFFluxFAB>& a_lhs, const Real& a_scale)
{
  CH_TIME("DataOps::scale(LD<MFFluxFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    for (int iphase = 0; iphase < a_lhs[din].numPhases(); iphase++) {
      for (int dir = 0; dir < SpaceDim; dir++) {
        EBFaceFAB& lhs = a_lhs[din].getPhase(iphase)[dir];

        lhs *= a_scale;
      }
    }
  }
}

void
DataOps::scale(EBAMRIVData& a_lhs, const Real& a_scale, const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::scale(EBAMRIVData, vofIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::scale(*a_lhs[lvl], a_scale, *a_vofIter[lvl]);
  }
}

void
DataOps::scale(EBAMRCellData& a_lhs, const Real a_scale) noexcept
{
  CH_TIME("DataOps::scale(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::scale(*a_lhs[lvl], a_scale);
  }
}

void
DataOps::scale(LevelData<EBCellFAB>& a_lhs, const Real a_scale) noexcept
{
  CH_TIME("DataOps::scale(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].mult(a_scale);
  }
}

void
DataOps::scale(EBAMRFluxData& a_lhs, const Real a_scale)
{
  CH_TIME("DataOps::scale(EBAMRFluxData))");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::scale(*a_lhs[lvl], a_scale);
  }
}

void
DataOps::scale(LevelData<EBFluxFAB>& a_lhs, const Real a_scale)
{
  CH_TIME("DataOps::scale(LD<EBFluxFAB>)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    for (int dir = 0; dir < SpaceDim; dir++) {
      a_lhs[din][dir] *= a_scale;
    }
  }
}

void
DataOps::scale(LevelData<BaseIVFAB<Real>>& a_lhs, const Real& a_scale, LayoutData<VoFIterator>& a_vofIter)
{
  CH_TIME("DataOps::scale(LD<BaseIVFAB>, vofIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>& lhs = a_lhs[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      for (int comp = 0; comp < a_lhs.nComp(); comp++) {
        lhs(vof, comp) *= a_scale;
      }
    };

    BoxLoops::loop(a_vofIter[din], kernel);
  }
}

void
DataOps::setCoveredValue(EBAMRCellData& a_lhs, const EBAMRCellData& a_coveredMask, const int a_comp, const Real a_value)
{
  CH_TIME("DataOps::setCoveredValue(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setCoveredValue(*a_lhs[lvl], *a_coveredMask[lvl], a_comp, a_value);
  }
}

void
DataOps::setCoveredValue(LevelData<EBCellFAB>&       a_lhs,
                         const LevelData<EBCellFAB>& a_coveredMask,
                         const int                   a_comp,
                         const Real                  a_value)
{
  CH_TIME("DataOps::setCoveredValue(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB& data    = a_lhs[din];
    FArrayBox& dataReg = data.getFArrayBox();

    const Box cellBox = dbl[din];

    // Covered-cell mask (1.0 on covered cells, 0.0 elsewhere). The kernel reads this contiguous
    // array instead of calling the out-of-line ebisbox.isCovered(iv). A ternary (select) is used so
    // that covered cells, which may hold bogus values, are overwritten rather than multiplied.
    const FArrayBox& maskReg = a_coveredMask[din].getFArrayBox();

    auto regularKernel = [&](const IntVect& iv) -> void {
      dataReg(iv, a_comp) = (maskReg(iv, 0) > 0.0) ? a_value : dataReg(iv, a_comp);
    };

    BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
  }
}

void
DataOps::setCoveredValue(EBAMRCellData& a_lhs, const EBAMRCellData& a_coveredMask, const Real a_value)
{
  CH_TIME("DataOps::setCoveredValue(EBAMRCellData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setCoveredValue(*a_lhs[lvl], *a_coveredMask[lvl], a_value);
  }
}

void
DataOps::setCoveredValue(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_coveredMask, const Real a_value)
{
  CH_TIME("DataOps::setCoveredValue(LD<EBCellFAB>, Real)");

  for (int comp = 0; comp < a_lhs.nComp(); comp++) {
    DataOps::setCoveredValue(a_lhs, a_coveredMask, comp, a_value);
  }
}

void
DataOps::setCoveredValue(EBAMRFluxData& a_lhs, const int a_comp, const Real a_value) noexcept
{
  CH_TIME("DataOps::setCoveredValue(EBAMRFluxData, int, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setCoveredValue(*a_lhs[lvl], a_comp, a_value);
  }
}

void
DataOps::setCoveredValue(LevelData<EBFluxFAB>& a_lhs, const int a_comp, const Real a_value) noexcept
{
  CH_TIME("DataOps::setCoveredValue(LD<EBFluxFAB>, int, Real)");

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB& lhs = a_lhs[din][dir];

      lhs.setCoveredFaceVal(a_value, a_comp);
    }
  }
}

void
DataOps::setCoveredValue(EBAMRFluxData& a_lhs, const Real a_value) noexcept
{
  CH_TIME("DataOps::setCoveredValue(EBAMRFluxData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setCoveredValue(*a_lhs[lvl], a_value);
  }
}

void
DataOps::setCoveredValue(LevelData<EBFluxFAB>& a_lhs, const Real a_value) noexcept
{
  CH_TIME("DataOps::setCoveredValue(LD<EBFluxFAB>, Real)");

  for (int comp = 0; comp < a_lhs.nComp(); comp++) {
    DataOps::setCoveredValue(a_lhs, comp, a_value);
  }
}

void
DataOps::setInvalidValue(EBAMRCellData& a_lhs, const Vector<int>& a_refRat, const Real a_value)
{
  CH_TIME("DataOps::setInvalidValud(EBAMRCellData, Vector<int>, Real)");

  const int finestLevel = a_lhs.size() - 1;

  for (int lvl = finestLevel; lvl > 0; lvl--) {
    LevelData<EBCellFAB>&       coarLD = *a_lhs[lvl - 1];
    const LevelData<EBCellFAB>& fineLD = *a_lhs[lvl];

    const DisjointBoxLayout& dblCoar = coarLD.disjointBoxLayout();
    const DisjointBoxLayout& dblFine = fineLD.disjointBoxLayout();

    const int nComp = coarLD.nComp();

    const DataIterator& dit = dblCoar.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB& coarData = coarLD[din];
      const Box  cellBox  = dblCoar[din];

      const EBISBox& ebisBox = coarData.getEBISBox();
      const EBGraph& ebGraph = ebisBox.getEBGraph();

      for (LayoutIterator lit = dblFine.layoutIterator(); lit.ok(); ++lit) {
        const Box fineBox = dblFine[lit()];
        const Box coFiBox = coarsen(fineBox, a_refRat[lvl - 1]);

        const Box overlapBox = cellBox & coFiBox;

        if (!overlapBox.isEmpty()) {

          // Multi-cut cells need a second pass because getSingleValuedFAB covers VoF 0.
          // Cannot use prebuilt iterator: the IVS is multi-cut cells within overlapBox (a
          // coarse-fine overlap region), not the full valid box — no pre-built iterator covers this.
          VoFIterator vofit(ebGraph.getMultiCells(overlapBox), ebGraph);

          BaseFab<Real>& coarFAB = coarData.getSingleValuedFAB();

          for (int comp = 0; comp < nComp; comp++) {

            auto regularKernel = [&](const IntVect& iv) -> void {
              coarFAB(iv, comp) = a_value;
            };

            auto irregularKernel = [&](const VolIndex& vof) -> void {
              coarData(vof, comp) = a_value;
            };

            BoxLoops::loop<D_DECL(1, 1, 1)>(overlapBox, regularKernel);
            BoxLoops::loop(vofit, irregularKernel);
          }
        }
      }
    }
  }
}

void
DataOps::setValue(MFAMRCellData&                                        a_lhs,
                  const std::function<Real(const RealVect)>&            a_function,
                  const RealVect&                                       a_probLo,
                  const Vector<RealVect>&                               a_dx,
                  const int                                             a_comp,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase0,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase1)
{
  CH_TIME("DataOps::setValue(MFAMRCellData, std::function, vofIter)");

  const RefCountedPtr<LayoutData<VoFIterator>> nullIter;

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    const RefCountedPtr<LayoutData<VoFIterator>> iter0 = (lvl < a_vofIterPhase0.size()) ? a_vofIterPhase0[lvl]
                                                                                        : nullIter;
    const RefCountedPtr<LayoutData<VoFIterator>> iter1 = (lvl < a_vofIterPhase1.size()) ? a_vofIterPhase1[lvl]
                                                                                        : nullIter;
    DataOps::setValue(*a_lhs[lvl], a_function, a_probLo, a_dx[lvl], a_comp, iter0, iter1);
  }
}

void
DataOps::setValue(LevelData<MFCellFAB>&                         a_lhs,
                  const std::function<Real(const RealVect)>&    a_function,
                  const RealVect                                a_probLo,
                  const RealVect&                               a_dx,
                  const int                                     a_comp,
                  const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase0,
                  const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase1)
{
  CH_TIME("DataOps::setValue(LD<MFCellFAB>, std::function, vofIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFCellFAB& lhs = a_lhs[din];

    for (int i = 0; i < lhs.numPhases(); i++) {
      const RefCountedPtr<LayoutData<VoFIterator>>& vofIter = (i == 0) ? a_vofIterPhase0 : a_vofIterPhase1;
      if (vofIter.isNull())
        continue;

      EBCellFAB&     phaseData    = lhs.getPhase(i);
      BaseFab<Real>& phaseDataFAB = phaseData.getSingleValuedFAB();

      const Box box = phaseData.box();

      // Not auto-vectorizable: the std::function callback cannot be inlined into the SIMD loop.
      auto regularKernel = [&](const IntVect& iv) -> void {
        const RealVect pos       = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
        phaseDataFAB(iv, a_comp) = a_function(pos);
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect& iv      = vof.gridIndex();
        const RealVect pos     = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
        phaseData(vof, a_comp) = a_function(pos);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
      BoxLoops::loop((*vofIter)[din], irregularKernel);
    }
  }
}

void
DataOps::setValue(EBAMRCellData&                                        a_lhs,
                  const std::function<Real(const RealVect)>&            a_function,
                  const RealVect&                                       a_probLo,
                  const Vector<RealVect>&                               a_dx,
                  const int                                             a_comp,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::setValue(EBAMRCellData, std::function)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_function, a_probLo, a_dx[lvl], a_comp, *a_vofIter[lvl]);
  }
}

void
DataOps::setValue(LevelData<EBCellFAB>&                      a_lhs,
                  const std::function<Real(const RealVect)>& a_function,
                  const RealVect                             a_probLo,
                  const RealVect&                            a_dx,
                  const int                                  a_comp,
                  LayoutData<VoFIterator>&                   a_vofIter)
{
  CH_TIME("DataOps::setValue(LD<EBCellFAB>, std::function)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&     lhs    = a_lhs[din];
    BaseFab<Real>& lhsFAB = lhs.getSingleValuedFAB();

    // Kernel regions.
    const Box    box   = lhs.box();
    VoFIterator& vofit = a_vofIter[din];

    // Regular cells. Not auto-vectorizable: the std::function callback cannot be inlined into the
    // SIMD loop.
    auto regularKernel = [&](const IntVect& iv) -> void {
      const RealVect pos = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;

      lhsFAB(iv, a_comp) = a_function(pos);
    };

    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect& iv = vof.gridIndex();

      const RealVect pos = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx; // + ebisbox.centroid(vof)*a_dx;

      lhs(vof, a_comp) = a_function(pos);
    };

    // Run kernels.
    BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
DataOps::setValue(EBAMRFluxData&                                                         a_lhs,
                  const std::function<Real(const RealVect)>&                             a_function,
                  const RealVect&                                                        a_probLo,
                  const Vector<RealVect>&                                                a_dx,
                  const int                                                              a_comp,
                  Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter)
{
  CH_TIME("DataOps::setValue(EBAMRFluxData, std::function, faceIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_function, a_probLo, a_dx[lvl], a_comp, *a_faceIter[lvl]);
  }
}

void
DataOps::setValue(LevelData<EBFluxFAB>&                           a_lhs,
                  const std::function<Real(const RealVect)>&      a_function,
                  const RealVect                                  a_probLo,
                  const RealVect&                                 a_dx,
                  const int                                       a_comp,
                  LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter)
{
  CH_TIME("DataOps::setValue(LD<EBFluxFAB>, std::function, faceIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB&     lhs    = a_lhs[din][dir];
      BaseFab<Real>& lhsFAB = lhs.getSingleValuedFAB();

      const Box      box     = lhs.getCellRegion();
      const EBISBox& ebisbox = lhs.getEBISBox();
      const Box      facebox = surroundingNodes(box, dir);

      // The face centre: on the low face of the cell in direction dir, and at the cell centre in the other directions.
      const RealVect faceOffset = 0.5 * (RealVect::Unit - BASISREALV(dir));

      // Not auto-vectorizable: the std::function callback cannot be inlined into the SIMD loop.
      auto regularKernel = [&](const IntVect& iv) -> void {
        const RealVect pos = a_probLo + (RealVect(iv) + faceOffset) * a_dx;

        lhsFAB(iv, a_comp) = a_function(pos);
      };

      auto irregularKernel = [&](const FaceIndex& face) -> void {
        const RealVect pos = a_probLo + Location::position(Location::Face::Center, face, ebisbox, a_dx);

        lhs(face, a_comp) = a_function(pos);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(facebox, regularKernel);
      BoxLoops::loop(a_faceIter[din][dir], irregularKernel);
    }
  }
}

void
DataOps::setValue(EBAMRIVData&                                          a_lhs,
                  const std::function<Real(const RealVect)>&            a_function,
                  const RealVect&                                       a_probLo,
                  const Vector<RealVect>&                               a_dx,
                  const int                                             a_comp,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::setValue(EBAMRIVData, std::function)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_function, a_probLo, a_dx[lvl], a_comp, *a_vofIter[lvl]);
  }
}

void
DataOps::setValue(LevelData<BaseIVFAB<Real>>&                a_lhs,
                  const std::function<Real(const RealVect)>& a_function,
                  const RealVect                             a_probLo,
                  const RealVect&                            a_dx,
                  const int                                  a_comp,
                  LayoutData<VoFIterator>&                   a_vofIter)
{
  CH_TIME("DataOps::setValue(LD<BaseIVFAB>, std::function)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseIVFAB<Real>& lhs   = a_lhs[din];
    VoFIterator&     vofit = a_vofIter[din];

    auto kernel = [&](const VolIndex& vof) {
      const IntVect  iv  = vof.gridIndex();
      const RealVect pos = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;

      lhs(vof, a_comp) = a_function(pos);
    };

    BoxLoops::loop(vofit, kernel);
  }
}

void
DataOps::setValue(EBAMRCellData&                                        a_lhs,
                  const std::function<RealVect(const RealVect)>&        a_function,
                  const RealVect&                                       a_probLo,
                  const Vector<RealVect>&                               a_dx,
                  const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::setValue(EBAMRCellData, std::function<RealVect>)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_function, a_probLo, a_dx[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::setValue(LevelData<EBCellFAB>&                          a_lhs,
                  const std::function<RealVect(const RealVect)>& a_function,
                  const RealVect                                 a_probLo,
                  const RealVect&                                a_dx,
                  LayoutData<VoFIterator>&                       a_vofIter)
{
  CH_TIME("DataOps::setValue(LD<EBCellFAB>, std::function<RealVect>)");

  CH_assert(a_lhs.nComp() == SpaceDim);

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&     lhs    = a_lhs[din];
    BaseFab<Real>& lhsFAB = lhs.getSingleValuedFAB();

    // Kernel regions.
    const Box    box   = lhs.box();
    VoFIterator& vofit = a_vofIter[din];

    // Regular kernel. Not auto-vectorizable: the std::function callback cannot be inlined into the
    // SIMD loop.
    auto regularKernel = [&](const IntVect& iv) -> void {
      const RealVect pos = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
      const RealVect val = a_function(pos);

      for (int comp = 0; comp < SpaceDim; comp++) {
        lhsFAB(iv, comp) = val[comp];
      }
    };

    // Irregular cells
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect& iv = vof.gridIndex();

      const RealVect pos = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx; // + ebisbox.centroid(vof)*a_dx;
      const RealVect val = a_function(pos);

      for (int comp = 0; comp < SpaceDim; comp++) {
        lhs(vof, comp) = val[comp];
      }
    };

    // Run the kernels.
    BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
DataOps::setValue(EBAMRCellData& a_data, const Real& a_value)
{
  CH_TIME("DataOps::setValue(EBAMRCellData, Real)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::setValue(*a_data[lvl], a_value);
  }
}

void
DataOps::setValue(EBAMRCellData& a_lhs, const Real a_value, const int a_comp)
{
  CH_TIME("DataOps::setValue(EBAMRCellData, Real, int)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_value, a_comp);
  }
}

void
DataOps::setValue(EBAMRFAB& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(EBAMRFAB, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    const DataIterator& dit  = a_lhs[lvl]->dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      (*a_lhs[lvl])[din].setVal(a_value);
    }
  }
}

void
DataOps::setValue(LevelData<EBCellFAB>& a_lhs, const Real a_value, const int a_comp)
{
  CH_TIME("DataOps::setValue(LD<EBCellFAB>, Real, int)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_comp, a_value);
  }
}

void
DataOps::setValue(LevelData<EBCellFAB>& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(LD<EBCellFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_value);
  }
}

void
DataOps::setValue(LevelData<EBFluxFAB>& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(LD<EBFluxFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_value);
  }
}

void
DataOps::setValue(LevelData<BaseIVFAB<Real>>& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(LD<BaseIVFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_value);
  }
}

void
DataOps::setValue(EBAMRFluxData& a_data, const Real& a_value)
{
  CH_TIME("DataOps::setValue(EBAMRFluxData, Real)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::setValue(*a_data[lvl], a_value);
  }
}

void
DataOps::setValue(EBAMRIVData& a_data, const Real& a_value)
{
  CH_TIME("DataOps::setValue(EBAMRIVData, Real)");

  for (int lvl = 0; lvl < a_data.size(); lvl++) {
    DataOps::setValue(*a_data[lvl], a_value);
  }
}

void
DataOps::setValue(MFAMRCellData& a_lhs, const Real& a_value) noexcept
{
  CH_TIME("DataOps::setValue(MFAMRCellData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_value);
  }
}

void
DataOps::setValue(LevelData<MFCellFAB>& a_lhs, const Real& a_value) noexcept
{
  CH_TIME("DataOps::setValue(LD<MFCellFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_value);
  }
}

void
DataOps::setValue(MFAMRFluxData& a_lhs, const Real& a_value)
{
  CH_TIME("DataOps::setValue(MFAMRFluxFAB, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_value);
  }
}

void
DataOps::setValue(LevelData<MFFluxFAB>& a_lhs, const Real& a_value)
{
  CH_TIME("DataOps::setValue(LD<MFFluxFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFFluxFAB& lhs = a_lhs[din];
    lhs.setVal(a_value);
  }
}

void
DataOps::setValue(MFAMRIVData& a_lhs, const Real& a_value)
{
  CH_TIME("DataOps::setValue(MFAMRIVData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_value);
  }
}

void
DataOps::setValue(LevelData<MFBaseIVFAB>& a_lhs, const Real& a_value)
{
  CH_TIME("DataOps::setValue(LD<MFBaseIVFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_lhs[din].setVal(a_value);
  }
}

void
DataOps::setValue(EBAMRIFData& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(EBAMRIFData, Real)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::setValue(*a_lhs[lvl], a_value);
  }
}

void
DataOps::setValue(LevelData<DomainFluxIFFAB>& a_lhs, const Real a_value)
{
  CH_TIME("DataOps::setValue(LD<DomainFluxIFFAB>, Real)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    DomainFluxIFFAB& lhs = a_lhs[din];
    for (SideIterator sit; sit.ok(); ++sit) {
      for (int dir = 0; dir < SpaceDim; dir++) {
        BaseIFFAB<Real>& fab = lhs(dir, sit());
        fab.setVal(a_value);
      }
    }
  }
}

void
DataOps::sum(Real& a_value)
{
  CH_TIME("DataOps::sum");

#ifdef CH_MPI
  Real cur    = a_value;
  Real tmp    = a_value;
  int  result = MPI_Allreduce(&cur, &tmp, 1, MPI_CH_REAL, MPI_SUM, Chombo_MPI::comm);
  if (result != MPI_SUCCESS) {
    MayDay::Error("DataOps::sum - communication error on Allreduce");
  }

  a_value = tmp;
#endif
}

void
DataOps::squareRoot(EBAMRFluxData&                                                         a_lhs,
                    Vector<RefCountedPtr<LayoutData<std::array<FaceIterator, SpaceDim>>>>& a_faceIter)
{
  CH_TIME("DataOps::squareRoot(EBAMRFluxData, faceIter)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::squareRoot(*a_lhs[lvl], *a_faceIter[lvl]);
  }
}

void
DataOps::squareRoot(LevelData<EBFluxFAB>& a_lhs, LayoutData<std::array<FaceIterator, SpaceDim>>& a_faceIter)
{
  CH_TIME("DataOps::squareRoot(LD<EBFluxFAB>, faceIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box& box = a_lhs.disjointBoxLayout().get(din);

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB& lhs = a_lhs[din][dir];

      const Box      facebox = surroundingNodes(box, dir);
      const EBISBox& ebisbox = lhs.getEBISBox();

      EBFaceFAB cpy(ebisbox, box, dir, lhs.nComp());
      cpy.setVal(0.0);
      cpy += lhs;

      BaseFab<Real>& lhs_reg = lhs.getSingleValuedFAB();

      for (int comp = 0; comp < lhs.nComp(); comp++) {

        auto regularKernel = [&](const IntVect& iv) -> void {
          lhs_reg(iv, comp) = sqrt(lhs_reg(iv, comp));
        };

        auto irregularKernel = [&](const FaceIndex& face) -> void {
          lhs(face, comp) = sqrt(cpy(face, comp));
        };

        BoxLoops::loop<D_DECL(1, 1, 1)>(facebox, regularKernel);
        BoxLoops::loop(a_faceIter[din][dir], irregularKernel);
      }
    }
  }
}

void
DataOps::squareRoot(MFAMRCellData&                                        a_lhs,
                    const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase0,
                    const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIterPhase1)
{
  CH_TIME("DataOps::squareRoot(MFAMRCellData, vofIter)");

  const RefCountedPtr<LayoutData<VoFIterator>> nullIter;

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    const RefCountedPtr<LayoutData<VoFIterator>> iter0 = (lvl < a_vofIterPhase0.size()) ? a_vofIterPhase0[lvl]
                                                                                        : nullIter;
    const RefCountedPtr<LayoutData<VoFIterator>> iter1 = (lvl < a_vofIterPhase1.size()) ? a_vofIterPhase1[lvl]
                                                                                        : nullIter;
    DataOps::squareRoot(*a_lhs[lvl], iter0, iter1);
  }
}

void
DataOps::squareRoot(LevelData<MFCellFAB>&                         a_lhs,
                    const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase0,
                    const RefCountedPtr<LayoutData<VoFIterator>>& a_vofIterPhase1)
{
  CH_TIME("DataOps::squareRoot(LD<MFCellFAB>, vofIter)");

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    MFCellFAB& lhs = a_lhs[din];

    for (int i = 0; i < lhs.numPhases(); i++) {
      const RefCountedPtr<LayoutData<VoFIterator>>& vofIter = (i == 0) ? a_vofIterPhase0 : a_vofIterPhase1;
      if (vofIter.isNull())
        continue;

      EBCellFAB& phaseData    = lhs.getPhase(i);
      FArrayBox& phaseDataReg = phaseData.getFArrayBox();

      const Box box = phaseData.box();

      for (int comp = 0; comp < phaseData.nComp(); comp++) {
        auto regularKernel = [&](const IntVect& iv) -> void {
          phaseDataReg(iv, comp) = sqrt(phaseDataReg(iv, comp));
        };

        auto irregularKernel = [&](const VolIndex& vof) -> void {
          phaseData(vof, comp) = sqrt(phaseData(vof, comp));
        };

        BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
        BoxLoops::loop((*vofIter)[din], irregularKernel);
      }
    }
  }
}

void
DataOps::vectorLength(EBAMRCellData&                                        a_lhs,
                      const EBAMRCellData&                                  a_rhs,
                      const EBAMRCellData&                                  a_notCovered,
                      const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::vectorLength(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::vectorLength(*a_lhs[lvl], *a_rhs[lvl], *a_notCovered[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::vectorLength(LevelData<EBCellFAB>&       a_lhs,
                      const LevelData<EBCellFAB>& a_rhs,
                      const LevelData<EBCellFAB>& a_notCovered,
                      LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::vectorLength(LD<EBCellFAB>");

  CH_assert(a_lhs.nComp() == 1);
  CH_assert(a_rhs.nComp() == SpaceDim);

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const Box&       box = a_lhs.disjointBoxLayout().get(din);
    const EBCellFAB& rhs = a_rhs[din];

    DataOps::vectorLength(lhs, rhs, a_notCovered[din], box, a_vofIter[din]);
  }
}

void
DataOps::vectorLength(EBCellFAB&       a_lhs,
                      const EBCellFAB& a_rhs,
                      const EBCellFAB& a_notCovered,
                      const Box&       a_box,
                      VoFIterator&     a_vofIter)
{
  CH_TIME("DataOps::vectorLength(EBCellFAB)");

  CH_assert(a_lhs.nComp() == 1);
  CH_assert(a_rhs.nComp() == SpaceDim);

  // Component in a_lhs that put the data into.
  constexpr int comp = 0;

  VoFIterator& vofit = a_vofIter;

  // Hooks to single-valued data.
  BaseFab<Real>&       lhsReg     = a_lhs.getSingleValuedFAB();
  const BaseFab<Real>& rhsReg     = a_rhs.getSingleValuedFAB();
  const BaseFab<Real>& notCovered = a_notCovered.getSingleValuedFAB();

  // Regular kernel. The non-covered mask (1 in regular/irregular cells, 0 in covered cells) makes
  // this branchless and correct on covered cells (result 0) and singly-cut cells. Multi-valued cells
  // are recomputed by the irregular kernel, which the caller restricts to multi-cut cells. The mask
  // is multiplied into the components before squaring so that covered cells (which may hold large or
  // bogus values) contribute exactly 0 and cannot overflow to inf/NaN.
  auto regularKernel = [&](const IntVect& iv) -> void {
    Real sum = 0.0;
    for (int dir = 0; dir < SpaceDim; dir++) {
      const Real r = notCovered(iv, comp) * rhsReg(iv, dir);

      sum += r * r;
    }

    lhsReg(iv, comp) = sqrt(sum);
  };

  // Irregular kernel. Same as the above.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    a_lhs(vof, comp) = 0.;

    for (int i = 0; i < SpaceDim; i++) {
      a_lhs(vof, comp) += a_rhs(vof, i) * a_rhs(vof, i);
    }

    a_lhs(vof, comp) = sqrt(a_lhs(vof, comp));
  };

  // Run the kernels
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  BoxLoops::loop(vofit, irregularKernel);
}

void
DataOps::vectorLength2(EBAMRCellData&                                        a_lhs,
                       const EBAMRCellData&                                  a_rhs,
                       const EBAMRCellData&                                  a_notCovered,
                       const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter)
{
  CH_TIME("DataOps::vectorLength2(EBAMRCellData)");

  for (int lvl = 0; lvl < a_lhs.size(); lvl++) {
    DataOps::vectorLength2(*a_lhs[lvl], *a_rhs[lvl], *a_notCovered[lvl], *a_vofIter[lvl]);
  }
}

void
DataOps::vectorLength2(LevelData<EBCellFAB>&       a_lhs,
                       const LevelData<EBCellFAB>& a_rhs,
                       const LevelData<EBCellFAB>& a_notCovered,
                       LayoutData<VoFIterator>&    a_vofIter)
{
  CH_TIME("DataOps::vectorLength2(LD<EBCellFAB>)");

  CH_assert(a_lhs.nComp() == 1);
  CH_assert(a_rhs.nComp() == SpaceDim);

  const DisjointBoxLayout& dbl = a_lhs.disjointBoxLayout();
  const DataIterator&      dit = a_lhs.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const Box&       box = dbl[din];
    const EBCellFAB& rhs = a_rhs[din];

    DataOps::vectorLength2(lhs, rhs, a_notCovered[din], box, a_vofIter[din]);
  }
}

void
DataOps::vectorLength2(EBCellFAB&       a_lhs,
                       const EBCellFAB& a_rhs,
                       const EBCellFAB& a_notCovered,
                       const Box&       a_box,
                       VoFIterator&     a_vofIter)
{
  CH_TIME("DataOps::vectorLength2(EBCellFAB)");

  CH_assert(a_lhs.nComp() == 1);
  CH_assert(a_rhs.nComp() == SpaceDim);

  // Component in a_lhs that put the data into.
  constexpr int comp = 0;

  VoFIterator& vofit = a_vofIter;

  // Hooks to single-valued data.
  BaseFab<Real>&       lhsReg     = a_lhs.getSingleValuedFAB();
  const BaseFab<Real>& rhsReg     = a_rhs.getSingleValuedFAB();
  const BaseFab<Real>& notCovered = a_notCovered.getSingleValuedFAB();

  // Regular kernel. The non-covered mask (1 in regular/irregular cells, 0 in covered cells) makes
  // this branchless and correct on covered cells (result 0) and singly-cut cells. Multi-valued cells
  // are recomputed by the irregular kernel, which the caller restricts to multi-cut cells. The mask
  // is multiplied into the components before squaring so that covered cells (which may hold large or
  // bogus values) contribute exactly 0 and cannot overflow to inf/NaN.
  auto regularKernel = [&](const IntVect& iv) -> void {
    Real sum = 0.0;
    for (int dir = 0; dir < SpaceDim; dir++) {
      const Real r = notCovered(iv, comp) * rhsReg(iv, dir);

      sum += r * r;
    }

    lhsReg(iv, comp) = sum;
  };

  // Irregular kernel. Same as the above.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    a_lhs(vof, comp) = 0.;

    for (int i = 0; i < SpaceDim; i++) {
      a_lhs(vof, comp) += a_rhs(vof, i) * a_rhs(vof, i);
    }
  };

  // Run the kernels
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  BoxLoops::loop(vofit, irregularKernel);
}

void
DataOps::computeMinValidBox(RealVect&       a_lo,
                            RealVect&       a_hi,
                            const RealVect& a_normal,
                            const RealVect& a_centroid,
                            const RealVect& a_dx)
{
  // TLDR: A stupid routine. The below code shifts planes until we "hit" the EB, but we
  //       should be able to compute up with a way better method of doing this.

  const int num_segments = 10;

  // The box is found in the unit cell.
  const RealVect normal = Location::unitCellNormal(a_normal, a_dx);

  // Default values
  a_lo = -0.5 * RealVect::Unit;
  a_hi = 0.5 * RealVect::Unit;

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      const RealVect plane_normal = (sit() == Side::Lo) ? BASISREALV(dir) : -BASISREALV(dir);
      const RealVect plane_point  = RealVect::Zero - 0.5 * plane_normal; // Center point on plane
      const RealVect base_shift   = plane_normal / (1.0 * num_segments);

#if CH_SPACEDIM == 2
      Vector<RealVect> corners(2);
      const int        otherDir = (dir + 1) % SpaceDim;
      corners[0]                = plane_point - 0.5 * RealVect(BASISV(otherDir));
      corners[1]                = plane_point + 0.5 * RealVect(BASISV(otherDir));
#elif CH_SPACEDIM == 3
      Vector<RealVect> corners(4);
      const int        otherDir1 = (dir + 1) % SpaceDim;
      const int        otherDir2 = (dir + 2) % SpaceDim;
      corners[0]                 = plane_point - 0.5 * RealVect(BASISV(otherDir1)) - 0.5 * RealVect(BASISV(otherDir2));
      corners[1]                 = plane_point - 0.5 * RealVect(BASISV(otherDir1)) + 0.5 * RealVect(BASISV(otherDir2));
      corners[2]                 = plane_point + 0.5 * RealVect(BASISV(otherDir1)) - 0.5 * RealVect(BASISV(otherDir2));
      corners[3]                 = plane_point + 0.5 * RealVect(BASISV(otherDir1)) + 0.5 * RealVect(BASISV(otherDir2));
#endif

      // Shift corners in direction plane_normal with length base_shift. Keep track of the total
      // displacement of the plane.
      RealVect shift_vector = RealVect::Zero;
      bool     allInside    = DataOps::allCornersInsideEb(corners, normal, a_centroid);

      int numIter = 0;

      while (allInside && numIter < num_segments) {

        // Shift the corners
        DataOps::shiftCorners(corners, base_shift);
        shift_vector += base_shift;

        // Check if shifted corners are inside EB
        allInside = DataOps::allCornersInsideEb(corners, normal, a_centroid);

        // If they are, we can change some components of a_lo
        if (allInside) {
          if (sit() == Side::Lo) {
            a_lo[dir] = -0.5 + shift_vector[dir];
          }
          else if (sit() == Side::Hi) {
            a_hi[dir] = 0.5 + shift_vector[dir];
          }
        }

        numIter++;
      }
    }
  }
}

bool
DataOps::allCornersInsideEb(const Vector<RealVect>& a_corners, const RealVect& a_normal, const RealVect& a_centroid)
{
  bool ret = true;

  // If any point it outside the EB, i.e. inside the domain boundary, return false.
  for (int i = 0; i < a_corners.size(); i++) {
    if (a_normal.dotProduct(a_corners[i] - a_centroid) > 0.0) {
      ret = false;
    }
  }

  return ret;
}

void
DataOps::shiftCorners(Vector<RealVect>& a_corners, const RealVect& a_distance)
{
  for (int i = 0; i < a_corners.size(); i++) {
    a_corners[i] += a_distance;
  }
}

#include <CD_NamespaceFooter.H>
