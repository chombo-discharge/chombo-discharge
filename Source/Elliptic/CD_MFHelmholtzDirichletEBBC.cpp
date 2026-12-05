/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MFHelmholtzDirichletEBBC.cpp
 * @brief  Implementation of CD_MFHelmholtzDirichletEBBC.H
 * @author Robert Marskar
 */

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_MFHelmholtzDirichletEBBC.H>
#include <CD_LeastSquares.H>
#include <CD_BoxLoops.H>
#include <CD_NamespaceHeader.H>

MFHelmholtzDirichletEBBC::MFHelmholtzDirichletEBBC(const int a_phase, const RefCountedPtr<MFHelmholtzJumpBC>& a_jumpBC)
  : MFHelmholtzEBBC(a_phase, a_jumpBC),
    m_useConstant(false),
    m_useFunction(false),
    m_order(-1),
    m_weight(-1),
    m_dropOrder(false)
{
  CH_TIME("MFHelmholtzDirichletEBBC::MFHelmholtzDirichletEBBC(int, RefCountedPtr<MFHelmholtzJumpBC>)");

  // Default settings.
}

MFHelmholtzDirichletEBBC::~MFHelmholtzDirichletEBBC()
{
  CH_TIME("MFHelmholtzDirichletEBBC::~MFHelmholtzDirichletEBBC()");
}

void
MFHelmholtzDirichletEBBC::setValue(const Real a_value)
{
  CH_TIME("MFHelmholtzDirichletEBBC::setValue(Real)");

  m_useConstant = true;
  m_useFunction = false;

  m_constantValue = a_value;
}

void
MFHelmholtzDirichletEBBC::setValue(const std::function<Real(const RealVect& a_pos)>& a_value)
{
  CH_TIME("MFHelmholtzDirichletEBBC::setValue(std:function<Real(RealVect)>)");

  m_useConstant = false;
  m_useFunction = true;

  m_functionValue = a_value;
}

void
MFHelmholtzDirichletEBBC::setOrder(const int a_order)
{
  CH_TIME("MFHelmholtzDirichletEBBC::setOrder(int)");

  CH_assert(a_order > 0);

  m_order = a_order;
}

void
MFHelmholtzDirichletEBBC::setWeight(const int a_weight)
{
  CH_TIME("MFHelmholtzDirichletEBBC::setWeight(int)");

  CH_assert(a_weight >= 0);

  m_weight = a_weight;
}

void
MFHelmholtzDirichletEBBC::setDomainDropOrder(const int a_domainSize)
{
  CH_TIME("MFHelmholtzDirichletEBBC::setDomainDropOrder()");

  m_domainDropOrder = a_domainSize;
}

void
MFHelmholtzDirichletEBBC::setCoarseGridDropOrder(const bool a_dropOrder)
{
  m_dropOrder = a_dropOrder;
}

void
MFHelmholtzDirichletEBBC::defineSinglePhase()
{
  CH_TIME("MFHelmholtzDirichletEBBC::defineSinglePhase()");

  CH_assert(m_order > 0);
  CH_assert(m_weight >= 0);
  CH_assert(m_useConstant || m_useFunction);

  // Also issue run-time errors because those errors can break everything. But I don't see how you would get in a
  // position where that happens.
  if (m_order <= 0 || m_weight < 0) {
    MayDay::Error("MFHelmholtzDirichletEBBC - must have order > 0 and weight >= 0");
  }
  if (!(m_useConstant || m_useFunction)) {
    MayDay::Error("MFHelmholtzDirichletEBBC - not using constant or function!");
  }

  // TLDR: We compute the stencil for reconstructing dphi/dn on the boundary. This is done with least squares
  // reconstruction.
  const DisjointBoxLayout& dbl    = m_eblg.getDBL();
  const ProblemDomain&     domain = m_eblg.getDomain();
  const DataIterator&      dit    = dbl.dataIterator();

  const int nbox = dit.size();

  // Drop order if we must
  for (int dir = 0; dir < SpaceDim; dir++) {
    if (domain.size()[dir] <= m_domainDropOrder) {
      m_order = 1;
    }
  }

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box         box     = dbl[din];
    const EBISBox&    ebisbox = m_eblg.getEBISL()[din];
    const IntVectSet& ivs     = ebisbox.getIrregIVS(box);

    BaseIVFAB<Real>&       weights  = m_boundaryWeights[din];
    BaseIVFAB<VoFStencil>& stencils = m_gradPhiStencils[din];

    VoFIterator& singlePhaseVofs = m_jumpBC->getSinglePhaseVofs(m_phase, din);

    // Not auto-vectorizable (and not hot): one-time, sparse VoFIterator sweep that builds a
    // least-squares gradient stencil per single-phase cut-cell.
    auto kernel = [&](const VolIndex& vof) -> void {
      const Real areaFrac = ebisbox.bndryArea(vof);

      int order = -1;

      bool foundStencil = false;
      bool dropOrder    = false;

      std::pair<Real, VoFStencil> pairSten;

      // Drop stencil order if this cell is not a valid grid cell. I.e., one that lies on the AMR grids and is
      // not covered by a finer grid)
      if (m_dropOrder) {
        if (!(m_validCells.isNull())) {
          if ((*m_validCells)[din](vof.gridIndex(), 0) == false) {
            dropOrder = true;
          }
        }
        else {
          dropOrder = true;
        }
      }

      // Try semi-circle first.
      order = dropOrder ? 1 : m_order;
      while (!foundStencil && order > 0) {
        foundStencil = this->getLeastSquaresBoundaryGradStencil(pairSten,
                                                                vof,
                                                                VofUtils::Neighborhood::SemiCircle,
                                                                din,
                                                                order,
                                                                m_weight);
        order--;

        // Check if stencil reaches too far across CF
        if (foundStencil) {
          foundStencil = this->isStencilValidCF(pairSten.second, din);
        }
      }

      // Try quadrants first.
      order = dropOrder ? 1 : m_order;
      while (!foundStencil && order > 0) {
        foundStencil = this->getLeastSquaresBoundaryGradStencil(pairSten,
                                                                vof,
                                                                VofUtils::Neighborhood::Quadrant,
                                                                din,
                                                                order,
                                                                m_weight);
        order--;

        // Check if stencil reaches too far across CF
        if (foundStencil) {
          foundStencil = this->isStencilValidCF(pairSten.second, din);
        }
      }

      // If we couldn't find in a quadrant, try a larger neighborhood
      order = dropOrder ? 1 : m_order;
      while (!foundStencil && order > 0) {
        foundStencil = this->getLeastSquaresBoundaryGradStencil(pairSten,
                                                                vof,
                                                                VofUtils::Neighborhood::Radius,
                                                                din,
                                                                order,
                                                                m_weight);
        order--;

        // Check if stencil reaches too far across CF
        if (foundStencil) {
          foundStencil = this->isStencilValidCF(pairSten.second, din);
        }
      }

      if (foundStencil) {
        weights(vof, m_comp)  = pairSten.first;
        stencils(vof, m_comp) = pairSten.second;

        // Stencil and weight must also be scaled by the B-coefficient, dx (because it's used in kappa*Div(F)) and the
        // area fraction.
        weights(vof, m_comp) *= areaFrac / m_dx[0];
        stencils(vof, m_comp) *= areaFrac / m_dx[0];
      }
      else {
        // Dead cell. No flux.
        // const std::string baseErr = "MFHelmholtzDirichletEBBC::defineSinglePhase - dead cell on domain = ";
        // const std::string vofErr  = " on vof = ";
        // const std::string impErr  = " (this may cause multigrid divergence)";

        // std::cout << baseErr << m_eblg.getDomain() << vofErr << vof << impErr << endl;

        weights(vof, m_comp) = 0.0;
        stencils(vof, m_comp).clear();
      }
    };

    BoxLoops::loop(singlePhaseVofs, kernel);
  }
}

void
MFHelmholtzDirichletEBBC::applyEBFluxSinglePhase(VoFIterator& a_singlePhaseVofs,
                                                 EBCellFAB&   a_Lphi,
                                                 const EBCellFAB& /*a_phi*/,
                                                 const BaseIVFAB<Real>& a_Bcoef,
                                                 const DataIndex&       a_dit,
                                                 const Real&            a_beta,
                                                 const bool&            a_homogeneousPhysBC) const
{
  CH_TIME("MFHelmholtzDirichletEBBC::applyEBFluxSinglePhase(VoFIterator, EBCellFAB, EBCellFAB, DataIndex, Real, bool)");

  // Apply the stencil for computing the contribution to kappaDivF. Note divF is sum(faces) B*grad(Phi)/dx and that this
  // is the contribution from the EB face. B/dx is already included in the stencils and boundary weights, but beta is
  // not.

  // Do single phase cells. Only inhomogeneous contribution here.
  //
  // Not auto-vectorizable: sparse VoFIterator scatter over single-phase cut-cells, with the per-vof
  // cost dominated by out-of-line BaseIVFAB/EBCellFAB operator() lookups (and the std::function BC
  // value when m_useFunction). Unlike MFHelmholtzEBBC there is no hoistable out-of-line container
  // lookup here -- m_boundaryWeights[a_dit] is an inline index the compiler already lifts.
  if (!a_homogeneousPhysBC) {

    auto kernel = [&](const VolIndex& vof) -> void {
      Real value = 0.0;

      const Real B = a_Bcoef(vof, m_comp);

      if (m_useConstant) {
        value = m_constantValue;
      }
      else if (m_useFunction) {
        const RealVect pos = this->getBoundaryPosition(vof, a_dit);
        value              = m_functionValue(pos);
      }
      else {
        value = 0.0;
        MayDay::Error("MFHelmholtzDirichletEBBC::applyEBFluxSinglePhase - logic bust");
      }

      a_Lphi(vof, m_comp) += a_beta * B * value * m_boundaryWeights[a_dit](vof, m_comp);
    };

    BoxLoops::loop(a_singlePhaseVofs, kernel);
  }
}

#include <CD_NamespaceFooter.H>
