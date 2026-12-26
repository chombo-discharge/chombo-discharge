/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AdvectionDiffusionTagger.cpp
 * @brief  Implementation of CD_AdvectionDiffusionTagger.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_AdvectionDiffusionTagger.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::AdvectionDiffusion;

AdvectionDiffusionTagger::AdvectionDiffusionTagger(RefCountedPtr<CdrSolver>& a_solver, RefCountedPtr<AmrMesh>& a_amr)
  : m_realm(a_solver->getRealm()), m_solver(a_solver), m_amr(a_amr)
{
  CH_TIME("AdvectionDiffusionTagger::AdvectionDiffusionTagger");

  m_name      = "AdvectionDiffusion";
  m_verbosity = -1;
}

AdvectionDiffusionTagger::~AdvectionDiffusionTagger()
{
  CH_TIME("AdvectionDiffusionTagger::~AdvectionDiffusionTagger");
}

void
AdvectionDiffusionTagger::regrid()
{
  CH_TIME("AdvectionDiffusionTagger::regrid");
}

const Options&
AdvectionDiffusionTagger::options()
{
  static const Options
    table = CellTagger::baseOptions("AdvectionDiffusionTagger",
                                    "Refines where the density has a large relative gradient")
              .add<Real>(
                "refine_curvature",
                "Refine cells where the relative gradient |grad phi| dx / |phi| exceeds this value, and |phi| exceeds "
                "refine_magnitude. Smaller values refine more")
              .defaultValue(0.25)
              .minimum(0.0)
              .runtime()
              .add<Real>(
                "refine_magnitude",
                "Only cells where |phi| exceeds this value can be refined, which keeps the tagger from refining the "
                "noise in the tails of the solution. Same unit as phi")
              .runtime();

  return table;
}

void
AdvectionDiffusionTagger::parseOptions()
{
  CH_TIME("AdvectionDiffusionTagger::parseOptions");

  this->readCaseBlock(AdvectionDiffusionTagger::options(), "AdvectionDiffusionTagger");

  m_refCurv = this->option<Real>("refine_curvature");
  m_refMagn = this->option<Real>("refine_magnitude");

  this->parseVerbosity();
  this->parseBuffer();
  this->parseTagBoxes();
  this->parseRefinementBoxes();
}

void
AdvectionDiffusionTagger::parseRuntimeOptions()
{
  CH_TIME("AdvectionDiffusionTagger::parseRuntimeOptions");

  this->readCaseBlock(AdvectionDiffusionTagger::options(), "AdvectionDiffusionTagger");

  m_refCurv = this->option<Real>("refine_curvature");
  m_refMagn = this->option<Real>("refine_magnitude");

  this->parseVerbosity();
  this->parseBuffer();
}

bool
AdvectionDiffusionTagger::tagCells(EBAMRTags& a_tags) // NOLINT(readability-convert-member-functions-to-static)
{
  CH_TIME("AdvectionDiffusionTagger::tagCells");

  // TLDR: We allocate storage for computing grad(phi) and |grad(phi)|. We then run through the cells on each level and
  //       refine cells where |grad(phi)|*dx/phi > m_refCurv or where phi > m_refMagn.

  // Data allocation

  Scratch<EBAMRCellData> sca = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                  phase::gas,
                                                                  1,
                                                                  m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> vec = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                  phase::gas,
                                                                  SpaceDim,
                                                                  m_amr->getNumberOfGhostCells());

  // Get cell-centered state from the solver.
  const EBAMRCellData& state = m_solver->getPhi();

  // Update ghost cells so we can safely compute gradient.
  DataOps::copy(sca, state);
  m_amr->interpGhostMG(sca, m_realm, phase::gas);

  // Compute the gradient
  m_amr->computeGradient(vec, sca, m_realm, phase::gas); // vec =  grad(phi)
  DataOps::vectorLength(sca,
                        vec,
                        m_amr->getNotCoveredCells(m_realm, phase::gas),
                        m_amr->getMultiCutVofIterator(m_realm, phase::gas));
  DataOps::setCoveredValue(sca,
                           m_amr->getCoveredCells(m_realm, phase::gas),
                           0,
                           0.0); // Set covered cell values to zero.

  const RealVect probLo = m_amr->getProbLo();

  int foundTags = 0;

  // Never tag on finest possible AMR level.
  const int finestLevel    = m_amr->getFinestLevel();
  const int maxLevel       = m_amr->getMaxDomainDepth();
  const int finestTagLevel = (finestLevel == maxLevel) ? maxLevel - 1 : finestLevel;

  for (int lvl = 0; lvl <= finestTagLevel; lvl++) {
    const RealVect dx = m_amr->getDx()[lvl];

    DataOps::scale(*(*sca)[lvl], dx[dx.maxDir(false)]); // sca = |grad(phi)|*dx

    constexpr Real SAFETY = 1.E-6; // To avoid division by zero

    // Get this on this level
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : foundTags)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box        cellBox = dbl[din];
      const EBCellFAB& gradPhi = (*(*sca)[lvl])[din]; // |grad(phi)|
      const EBCellFAB& phi     = (*state[lvl])[din];  //  phi
      const EBISBox&   ebisBox = phi.getEBISBox();

      // Clear all previous cell tags.
      DenseIntVectSet& tags = (*a_tags[lvl])[din];
      tags.makeEmptyBits();

      // Single-valued data of every cell.
      const BaseFab<Real>& gradReg = gradPhi.getSingleValuedFAB();
      const BaseFab<Real>& phiReg  = phi.getSingleValuedFAB();

      // Kernel for tagging. Cut cells are tagged by their single-valued data, as regular cells are. Cells in a
      // refinement box are tagged until the box's level is reached.
      auto taggingKernel = [&](const IntVect& iv) -> void {
        if (!(ebisBox.isCovered(iv))) {
          const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

          bool refine = this->getManualRefinementLevel(pos) > lvl;

          if (this->insideTagBox(pos)) {
            const Real curv = std::abs(gradReg(iv, 0)) / (SAFETY + std::abs(phiReg(iv, 0)));

            refine = refine || (curv > m_refCurv && std::abs(phiReg(iv, 0)) > m_refMagn);
          }

          if (refine) {
            tags |= iv;

            foundTags += 1;
          }
        }
      };

      // Not vectorizable: data-dependent tests and DenseIntVectSet insertion (tags |= iv). reduction(+ : foundTags)
      // and per-box tags, so there is no race.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, taggingKernel);
    }
  }

  return (ParallelOps::max(foundTags) > 0) ? true : false;
}

#include <CD_NamespaceFooter.H>
