/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrCTU.cpp
 * @brief  Implementation of CD_CdrCTU.H
 * @author Robert Marskar
 */

// Std includes
#include <optional>

// Chombo includes

// Our includes
#include <CD_CdrCTU.H>
#include <CD_BoxLoops.H>
#include <CD_DataOps.H>
#include <CD_ParallelOps.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

CdrCTU::CdrCTU()
  : m_limiter(Limiter::MonotonizedCentral), m_useCTU(true), m_ebInflowState(false), m_fluxCorrection(false)
{
  CH_TIME("CdrCTU::CdrCTU()");

  // Class and object name
  m_className    = "CdrCTU";
  m_optionsTable = &CdrCTU::options();
  m_name         = "CdrCTU";
}

CdrCTU::~CdrCTU()
{
  CH_TIME("CdrCTU::~CdrCTU()");
}

const Options&
CdrCTU::options()
{
  static const Options table = []() {
    Options ret = CdrSolver::baseOptions("CdrCTU");

    CdrMultigrid::addMultigridOptions(ret);

    ret
      .add<std::string>(
        "slope_limiter",
        "Limiter of the normal slopes in the face extrapolation: 'none' (first-order upwind), 'minmod' "
        "(most diffusive), 'monotonized_central' or 'superbee' (most compressive). 'monotonized_central' and "
        "'superbee' sharpen profiles along grid diagonals together with the transverse terms")
      .defaultValue(std::string("minmod"))
      .choices({"none", "minmod", "monotonized_central", "superbee"})
      .runtime()
      .add<bool>("use_ctu",
                 "Add the transverse (corner transport upwind) terms to the face states, which allows the time step "
                 "dx/max|v_i| instead of the donor-cell bound dx/sum|v_i|. Only has effect with time integrators that "
                 "extrapolate the face states in time")
      .defaultValue(true)
      .runtime()
      .add<bool>("eb_inflow_state",
                 "Where the flow leaves the embedded boundary, treat it as an inflow boundary with a state given by "
                 "the boundary flux. This limits the outflow of small cut cells to their content")
      .defaultValue(true)
      .runtime()
      .advanced()
      .add<bool>("flux_correction",
                 "Limit the second-order corrections of the face fluxes so that one advective update stays "
                 "non-negative. No effect with slope_limiter 'none', which is non-negative already. Cut cells are not "
                 "covered")
      .defaultValue(true)
      .runtime();

    return ret;
  }();

  return table;
}

void
CdrCTU::parseOptions()
{
  CH_TIME("CdrCTU::parseOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parsePlotMode();              // Parses plot mode
  this->parseDomainBc();              // Parses domain BC options
  this->parseSlopeLimiter();          // Parses slope limiter settings
  this->parsePlotVariables();         // Parses plot variables
  this->parseMultigridSettings();     // Parses multigrid settings.
  this->parseDivergenceComputation(); // Non-conservative divergence blending
  this->parseRegridSlopes();          // Parses regrid slopes
}

void
CdrCTU::parseRuntimeOptions()
{
  CH_TIME("CdrCTU::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parsePlotMode();              // Parses plot mode
  this->parseDomainBc();              // Parses domain BC options
  this->parseSlopeLimiter();          // Parses slope limiter settings
  this->parsePlotVariables();         // Parses plot variables
  this->parseMultigridSettings();     // Parses multigrid settings.
  this->parseDivergenceComputation(); // Non-conservative divergence blending.
  this->parseRegridSlopes();          // Parses regrid slopes
}

void
CdrCTU::registerOperators()
{
  CH_TIME("CdrCTU::registerOperators()");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators()" << endl;
  }

  CdrMultigrid::registerOperators();

  m_amr->registerMask(s_coarse_fine_ghost, 1, m_realm);
}

void
CdrCTU::allocate()
{
  CH_TIME("CdrCTU::allocate()");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate()" << endl;
  }

  CdrMultigrid::allocate();
  this->defineIterators();
}

void
CdrCTU::preRegrid(const int a_lbase, const int a_oldFinestLevel)
{
  CH_TIME("CdrCTU::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid(int, int)" << endl;
  }

  CdrMultigrid::preRegrid(a_lbase, a_oldFinestLevel);
  m_grownVofIter.resize(0);
  m_irregFaces.resize(0);
}

void
CdrCTU::regrid(const int a_lbase, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("CdrCTU::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid(int, int, int)" << endl;
  }

  CdrMultigrid::regrid(a_lbase, a_oldFinestLevel, a_newFinestLevel);
  this->defineIterators();
}

void
CdrCTU::defineIterators()
{
  CH_TIME("CdrCTU::defineIterators()");
  if (m_verbosity > 5) {
    pout() << m_name + "::defineIterators()" << endl;
  }

  const int finest = m_amr->getFinestLevel();

  m_grownVofIter.resize(1 + finest);
  m_irregFaces.resize(1 + finest);

  for (int lvl = 0; lvl <= finest; lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const ProblemDomain&     domain = m_amr->getDomains()[lvl];

    m_grownVofIter[lvl] = RefCountedPtr<LayoutData<VoFIterator>>(new LayoutData<VoFIterator>(dbl));
    m_irregFaces[lvl]   = RefCountedPtr<LayoutData<std::array<Vector<FaceIndex>, SpaceDim>>>(
      new LayoutData<std::array<Vector<FaceIndex>, SpaceDim>>(dbl));

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box         grownBox = grow(dbl[din], 1) & domain;
      const EBISBox&    ebisbox  = ebisl[din];
      const EBGraph&    ebgraph  = ebisbox.getEBGraph();
      const IntVectSet& irregIVS = ebisbox.getIrregIVS(grownBox);

      VoFIterator& vofit = (*m_grownVofIter[lvl])[din];

      vofit.define(irregIVS, ebgraph);

      for (int dir = 0; dir < SpaceDim; dir++) {
        (*m_irregFaces[lvl])[din][dir] = ebgraph.getIrregFaces(dbl[din], dir);
      }
    }
  }
}

Real
CdrCTU::computeAdvectionDt()
{
  CH_TIME("CdrCTU::computeAdvectionDt()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeAdvectionDt()" << endl;
  }

  Real minDt = std::numeric_limits<Real>::max();

  if (!m_useCTU) {
    minDt = CdrMultigrid::computeAdvectionDt();
  }
  else {

    // TLDR: For advection, Bell, Collela, and Glaz says we must have dt <= min(dx/|vx|, dy/|vy|, dz/|vz|). See these
    // three papers for details:
    //
    //       Colella, J. Comp. Phys. 87 (171-200), 1990
    //       Bell, Colella, Glaz, J. Comp. Phys 85 (257), 1989
    //       Minion, J. Comp. Phys 123 (435), 1996
    if (m_isMobile) {
      for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
        const RealVect           dx  = m_amr->getDx()[lvl];
        const DataIterator&      dit = dbl.dataIterator();

        const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(min : minDt)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          const Box        cellBox = dbl[din];
          const EBCellFAB& velo    = (*m_cellVelocity[lvl])[din];

          // Use the precomputed not-covered mask (1 in regular/irregular cells, 0 in covered) instead of a per-cell
          // out-of-line EBISBox::isRegular query, and iterate only the MULTI-valued cut-cells below. Singly-cut cells
          // are handled by the regular box loop (their single-valued cell velocity equals the VoF velocity), so cut
          // cells are no longer processed twice and the min-reduction is unchanged.
          VoFIterator& vofit = (*m_amr->getMultiCutVofIterator(m_realm, m_phase)[lvl])[din];

          // Regular grid data.
          const BaseFab<Real>& veloReg    = velo.getSingleValuedFAB();
          const BaseFab<Real>& notCovered = (*m_amr->getNotCoveredCells(m_realm, m_phase)[lvl])[din]
                                              .getSingleValuedFAB();

          // Compute dt = min(dx/|vx|, dy/|vy|, dz/|vz|) and check if it's smaller than the smallest so far.
          auto regularKernel = [&](const IntVect& iv) -> void {
            if (notCovered(iv, m_comp) > 0.0) {
              for (int dir = 0; dir < SpaceDim; dir++) {
                const Real vel = std::abs(veloReg(iv, dir));

                if (vel > 0.0) {
                  minDt = std::min(dx[dir] / vel, minDt);
                }
              }
            }
          };

          // Same kernel, but for cut-cells.
          auto irregularKernel = [&](const VolIndex& vof) -> void {
            for (int dir = 0; dir < SpaceDim; dir++) {
              const Real vel = std::abs(velo(vof, dir));

              if (vel > 0.0) {
                minDt = std::min(dx[dir] / vel, minDt);
              }
            }
          };

          // Execute the kernels.
          BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
          BoxLoops::loop(vofit, irregularKernel);
        }
      }
    }
  }

  return ParallelOps::min(minDt);
}

void
CdrCTU::parseSlopeLimiter()
{
  CH_TIME("CdrCTU::parseSlopeLimiter()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseSlopeLimiter()" << endl;
  }

  std::string slopeLimiter;
  m_useCTU         = this->option<bool>("use_ctu");
  slopeLimiter     = this->option<std::string>("slope_limiter");
  m_ebInflowState  = this->option<bool>("eb_inflow_state");
  m_fluxCorrection = this->option<bool>("flux_correction");

  if (slopeLimiter == "none") {
    m_limiter = Limiter::None;
  }
  else if (slopeLimiter == "minmod") {
    m_limiter = Limiter::MinMod;
  }
  else if (slopeLimiter == "superbee") {
    m_limiter = Limiter::Superbee;
  }
  else if (slopeLimiter == "monotonized_central") {
    m_limiter = Limiter::MonotonizedCentral;
  }
  else {
    MayDay::Error("CdrCTU::parseSlopeLimiter -- unknown limiter requested");
  }
}

void
CdrCTU::advectToFaces(EBAMRFluxData&       a_facePhi,
                      const EBAMRCellData& a_cellPhi,
                      const EBAMRFluxData& a_faceVelocity,
                      const Real           a_extrapDt,
                      const Real           a_dt)
{
  CH_TIME("CdrCTU::advectToFaces(EBAMRFluxData, EBAMRCellData, EBAMRFluxData, Real, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advectToFaces(EBAMRFluxData, EBAMRCellData, EBAMRFluxData, Real, Real)" << endl;
  }

  const int numberOfGhostCells = m_amr->getNumberOfGhostCells();

  CH_assert(a_facePhi[0]->nComp() == 1);
  CH_assert(a_cellPhi[0]->nComp() == 1);
  CH_assert(numberOfGhostCells >= 2);

  DataOps::setValue(a_facePhi, 0.0);

  // Ghost cells need to be interpolated. We make a copy of a_cellPhi which we use for that. This requires
  Scratch<EBAMRCellData> phi = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                  m_phase,
                                                                  m_nComp,
                                                                  m_amr->getNumberOfGhostCells());

  DataOps::copy(phi, a_cellPhi);

  m_amr->conservativeAverage(phi, m_realm, m_phase);
  m_amr->interpGhostPwl(phi, m_realm, m_phase);

  // The EB inflow state on the faces of the grids needs the EB flux in the ghost cells.
  if (m_ebInflowState) {
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      m_ebFlux[lvl]->exchange();
    }
  }

  // With flux correction, the first-order states (zero slopes) are kept for the correction. Without slopes, the
  // first-order and second-order states are the same and there is nothing to correct.
  const bool useFluxCorrection = m_fluxCorrection && a_dt > 0.0 && m_limiter != Limiter::None;

  std::optional<Scratch<EBAMRFluxData>> facePhiLow;

  if (useFluxCorrection) {
    facePhiLow.emplace(m_amr->fetchScratch<EBAMRFluxData>(m_realm, m_phase, m_nComp, m_amr->getNumberOfGhostCells()));
  }

  // Storage for the normal slopes in each box and its first layer of ghost cells, and for the zero slopes of the
  // first-order states.
  Scratch<EBAMRCellData> normalSlopesData = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, SpaceDim, 1);

  std::optional<Scratch<EBAMRCellData>> zeroSlopesData;

  if (useFluxCorrection) {
    zeroSlopesData.emplace(m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, SpaceDim, 1));
  }

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
    const ProblemDomain&     domain = m_amr->getDomains()[lvl];
    const DataIterator&      dit    = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBFluxFAB&       facePhi = (*a_facePhi[lvl])[din];
      const EBCellFAB& cellPhi = (*(*phi)[lvl])[din];
      const EBCellFAB& cellVel = (*m_cellVelocity[lvl])[din];
      const EBFluxFAB& faceVel = (*a_faceVelocity[lvl])[din];

      const Box cellBox = dbl[din];

      // Limit slopes and solve Riemann problem (which yields the upwind state at the face). Note that we need one ghost
      // cell for the slopes because in order to extrapolate to the left/right sides of a face, we need the centered
      // slope on both sides for the upwind. So, normalSlopes is bigger than cellBox (by one). Since the limited slope
      // is computed using the left/right slopes, we end up needing two grid cells.
      EBCellFAB& normalSlopes = (*(*normalSlopesData)[lvl])[din];

      CH_assert(normalSlopes.getRegion() == (grow(cellBox, 1) & domain.domainBox()));

      normalSlopes.setVal(0.0);

      // Compute normal slopes.
      if (m_limiter != Limiter::None) {
        this->computeNormalSlopes(normalSlopes, cellPhi, cellBox, domain, lvl, din);
      }

      this->upwind(facePhi, normalSlopes, cellPhi, cellVel, faceVel, domain, cellBox, lvl, din, a_extrapDt);

      if (m_ebInflowState && a_dt > 0.0) {
        for (int dir = 0; dir < SpaceDim; dir++) {
          this->ebInflowState(facePhi[dir], cellVel, faceVel[dir], cellBox, dir, lvl, din, a_dt);
        }
      }

      if (useFluxCorrection) {
        EBFluxFAB& facePhiFirst = (*(**facePhiLow)[lvl])[din];
        EBCellFAB& zeroSlopes   = (*(**zeroSlopesData)[lvl])[din];

        zeroSlopes.setVal(0.0);

        this->upwind(facePhiFirst, zeroSlopes, cellPhi, cellVel, faceVel, domain, cellBox, lvl, din, a_extrapDt);

        if (m_ebInflowState) {
          for (int dir = 0; dir < SpaceDim; dir++) {
            this->ebInflowState(facePhiFirst[dir], cellVel, faceVel[dir], cellBox, dir, lvl, din, a_dt);
          }
        }
      }
    }
  }

  if (useFluxCorrection) {
    this->fluxCorrection(a_facePhi, **facePhiLow, phi, a_faceVelocity, a_dt);
  }
}

void
CdrCTU::computeNormalSlopes(EBCellFAB&           a_normalSlopes,
                            const EBCellFAB&     a_cellPhi,
                            const Box&           a_cellBox,
                            const ProblemDomain& a_domain,
                            const int            a_level,
                            const DataIndex&     a_dit)
{
  CH_TIME("CdrCTU::computeNormalSlopes(EBCellFAB, EBCellFAB, Box, ProblemDomain, int, DataIndex)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeNormalSlopes(EBCellFAB, EBCellFAB, Box, ProblemDomain, int, DataIndex)" << endl;
  }

  CH_assert(a_normalSlopes.nComp() == SpaceDim);
  CH_assert(a_cellPhi.nComp() == 1);

  const Box&     domainBox = a_domain.domainBox();
  const EBISBox& ebisbox   = a_cellPhi.getEBISBox();

  const BaseFab<bool>& coarseFineGhost = (*m_amr->getMask(s_coarse_fine_ghost, 1, m_realm)[a_level])[a_dit];

  // Compute slopes in regular cells.
  BaseFab<Real>&       slopesReg = a_normalSlopes.getSingleValuedFAB();
  const BaseFab<Real>& phiReg    = a_cellPhi.getSingleValuedFAB();

  // Compute slopes in regular grid cells. Note that we need to grow the input box by one ghost cell in direction 'dir'
  // because we need the centered slopes on both sides of the faces that we extrapolate to.
  for (int dir = 0; dir < SpaceDim; dir++) {

    // Grown box
    const Box grownBox = grow(a_cellBox, 1) & domainBox;

    // Computation box for the regular kernel. We need slopes outside the grid patch, so grow the box by one, but leave
    // out the cells on the domain boundaries in direction dir, which the boundary kernels below handle. Cells on the
    // domain boundaries in the other directions have both neighbors in direction dir and get the regular slope.
    Box interiorCells = grow(a_cellBox, 1);
    interiorCells &= grow(domainBox, -BASISV(dir));

    // Boundary cells on the low/high sides.
    Box bndryLo = adjCellLo(domainBox, dir, -1);
    Box bndryHi = adjCellHi(domainBox, dir, -1);

    bndryLo &= grownBox;
    bndryHi &= grownBox;

    CH_assert(a_domain.contains(interiorCells));
    CH_assert(a_domain.contains(bndryLo));
    CH_assert(a_domain.contains(bndryHi));

    // In an axisymmetric build with r = 0 on the low side, the low boundary in r is the axis, across which the state is
    // even. The difference to the mirror cell is zero, so every limiter gives a zero r-slope in the cells on the axis.
    const bool lowSideIsAxis = Measure::axisymmetric && (dir == 0) && (m_amr->getProbLo()[0] == 0.0);

    // Irregular kernel domain -- also does boundary cells if they are cut.
    VoFIterator&                  vofit        = (*m_grownVofIter[a_level])[a_dit];
    const BaseIVFAB<FaceStencil>& cutCellFaces = (*m_amr->getCutCellFaces(m_realm, m_phase)[a_level])[a_dit];

    const IntVect shift = BASISV(dir);

    // Regular slope kernels, one per limiter. Each is passed to BoxLoops::loop directly (see below), so that it is
    // inlined; add more slopes if you need them.
    auto noSlopeKernel = [&](const IntVect& iv) -> void {
      CH_assert(a_domain.contains(iv));
      slopesReg(iv, dir) = 0.0;
    };

    auto minmodKernel = [&](const IntVect& iv) -> void {
      CH_assert(a_domain.contains(iv + shift));
      CH_assert(a_domain.contains(iv - shift));

      const Real dwl = phiReg(iv, m_comp) - phiReg(iv - shift, m_comp);
      const Real dwr = phiReg(iv + shift, m_comp) - phiReg(iv, m_comp);

      if (dwl * dwr > 0.0) {
        slopesReg(iv, dir) = ChomboDischarge::CdrCTU::minmod(dwl, dwr);
      }
      else {
        slopesReg(iv, dir) = 0.0;
      }
    };

    auto superbeeKernel = [&](const IntVect& iv) -> void {
      CH_assert(a_domain.contains(iv + shift));
      CH_assert(a_domain.contains(iv - shift));

      const Real dwl = phiReg(iv, m_comp) - phiReg(iv - shift, m_comp);
      const Real dwr = phiReg(iv + shift, m_comp) - phiReg(iv, m_comp);

      if (dwl * dwr > 0.0) {
        slopesReg(iv, dir) = superbee(dwl, dwr);
      }
      else {
        slopesReg(iv, dir) = 0.0;
      }
    };

    auto monotonizedCentralKernel = [&](const IntVect& iv) -> void {
      const Real dwl = phiReg(iv, m_comp) - phiReg(iv - shift, m_comp);
      const Real dwr = phiReg(iv + shift, m_comp) - phiReg(iv, m_comp);

      if (dwl * dwr > 0.0) {
        slopesReg(iv, dir) = ChomboDischarge::CdrCTU::monotonizedCentral(dwl, dwr);
      }
      else {
        slopesReg(iv, dir) = 0.0;
      }
    };

    // Kernel for cells abutting the boundaries.
    auto boundaryKernelLo = [&](const IntVect& iv) -> void {
      CH_assert(a_domain.contains(iv));
      CH_assert(a_domain.contains(iv + shift));

      slopesReg(iv, dir) = lowSideIsAxis ? 0.0 : phiReg(iv + shift, m_comp) - phiReg(iv, m_comp);
    };

    auto boundaryKernelHi = [&](const IntVect& iv) -> void {
      CH_assert(a_domain.contains(iv));
      CH_assert(a_domain.contains(iv - shift));

      slopesReg(iv, dir) = phiReg(iv, m_comp) - phiReg(iv - shift, m_comp);
    };

    // Cut-cell kernel -- also does cut-cells on the boundary.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect iv = vof.gridIndex();

      const bool onLoSide = (iv[dir] == domainBox.smallEnd(dir));
      const bool onHiSide = (iv[dir] == domainBox.bigEnd(dir));

      if (onLoSide && lowSideIsAxis) {
        a_normalSlopes(vof, dir) = 0.0;

        return;
      }

      // The faces of the cut cell on the low and high side in direction dir. On the domain boundary side they are
      // boundary faces, which onLoSide and onHiSide exclude.
      const FaceStencil& neighborsLeft = cutCellFaces(vof, 2 * dir);
      const FaceStencil& neighborsRigh = cutCellFaces(vof, 2 * dir + 1);

      const bool hasFacesLeft = (neighborsLeft.size() == 1) && !onLoSide;
      const bool hasFacesRigh = (neighborsRigh.size() == 1) && !onHiSide;

      Real dwl = 0.0;
      Real dwr = 0.0;

      Real phiLeft = 0.0;
      Real phiRigh = 0.0;

      // Compute left and right slope
      if (hasFacesLeft) {
        phiLeft = a_cellPhi(neighborsLeft.face(0).getVoF(Side::Lo), m_comp);
        dwl     = a_cellPhi(vof, m_comp) - phiLeft;
      }
      if (hasFacesRigh) {
        phiRigh = a_cellPhi(neighborsRigh.face(0).getVoF(Side::Hi), m_comp);
        dwr     = phiRigh - a_cellPhi(vof, m_comp);
      }

      if (!hasFacesLeft && hasFacesRigh) {
        dwl = dwr;
      }
      else if (hasFacesLeft && !hasFacesRigh) {
        dwr = dwl;
      }

      // Where the flow leaves the EB, the neighbor on the side that the EB closes (no face, and not the domain
      // boundary) is the EB inflow state, one cell away, instead of a copy of the difference on the other side.
      const bool closedLeft = (neighborsLeft.size() == 0) && !onLoSide;
      const bool closedRigh = (neighborsRigh.size() == 0) && !onHiSide;

      if (m_ebInflowState && ((closedLeft && hasFacesRigh) || (closedRigh && hasFacesLeft))) {
        Real phiEB = 0.0;

        if (this->getEbInflowState(phiEB, vof, ebisbox, a_level, a_dit, coarseFineGhost)) {
          if (closedLeft) {
            dwl = a_cellPhi(vof, m_comp) - phiEB;
          }
          else {
            dwr = phiEB - a_cellPhi(vof, m_comp);
          }
        }
      }

      // Limit the slopes.
      switch (m_limiter) {
      case Limiter::None: {
        a_normalSlopes(vof, dir) = 0.0;

        break;
      }
      case Limiter::MinMod: {
        a_normalSlopes(vof, dir) = ChomboDischarge::CdrCTU::minmod(dwl, dwr);

        break;
      }
      case Limiter::Superbee: {
        a_normalSlopes(vof, dir) = superbee(dwl, dwr);

        break;
      }
      case Limiter::MonotonizedCentral: {
        a_normalSlopes(vof, dir) = ChomboDischarge::CdrCTU::monotonizedCentral(dwl, dwr);

        break;
      }
      default: {
        MayDay::Error("CD_CdrCTU::computeNormalSlopes -- logic bust 2");
      }
      }
    };

    // Apply the kernels. Beware of corrected slopes near the boundaries.
    switch (m_limiter) {
    case Limiter::None: {
      BoxLoops::loop<D_DECL(1, 1, 1)>(interiorCells, noSlopeKernel);

      break;
    }
    case Limiter::MinMod: {
      BoxLoops::loop<D_DECL(1, 1, 1)>(interiorCells, minmodKernel);

      break;
    }
    case Limiter::Superbee: {
      BoxLoops::loop<D_DECL(1, 1, 1)>(interiorCells, superbeeKernel);

      break;
    }
    case Limiter::MonotonizedCentral: {
      BoxLoops::loop<D_DECL(1, 1, 1)>(interiorCells, monotonizedCentralKernel);

      break;
    }
    default: {
      MayDay::Error("CdrCTU::computeNormalSlopes -- logic bust");

      break;
    }
    }
    BoxLoops::loop<D_DECL(1, 1, 1)>(bndryLo, boundaryKernelLo);
    BoxLoops::loop<D_DECL(1, 1, 1)>(bndryHi, boundaryKernelHi);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
CdrCTU::upwind(EBFluxFAB&           a_facePhi,
               const EBCellFAB&     a_normalSlopes,
               const EBCellFAB&     a_cellPhi,
               const EBCellFAB&     a_cellVel,
               const EBFluxFAB&     a_faceVel,
               const ProblemDomain& a_domain,
               const Box&           a_cellBox,
               const int&           a_level,
               const DataIndex&     a_dit,
               const Real&          a_dt)
{
  CH_TIME("CdrCTU::upwind(EBFluxFAB, EBCellFABx3, EBFluxFAB, ProblemDomain, Box, int, DataIndex, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::upwind(EBFluxFAB, EBCellFABx3, EBFluxFAB, ProblemDomain, Box, int, DataIndex, Real)" << endl;
  }

  CH_assert(a_facePhi.nComp() == 1);
  CH_assert(a_normalSlopes.nComp() == SpaceDim);
  CH_assert(a_cellPhi.nComp() == 1);
  CH_assert(a_cellVel.nComp() == SpaceDim);
  CH_assert(a_faceVel.nComp() == 1);

  // TLDR: We want to compute the states at cell-centers, and possible at the half time step. E.g. we
  //       want phi_[(i+1/2),j,k]^(k+1/2). The normal slopes (slopes that are normal to the face normal)
  //       come into this routine through a_normalSlopes, and the transverse slopes are added in this method.

  const Real     dt  = m_useCTU ? a_dt : 0.0;
  const RealVect dx  = m_amr->getDx()[a_level];
  const RealVect dtx = dt / dx;

  const Box& domainBox = a_domain.domainBox();

  for (int dir = 0; dir < SpaceDim; dir++) {
    EBFaceFAB&       facePhi = a_facePhi[dir];
    const EBFaceFAB& faceVel = a_faceVel[dir];
    const EBISBox&   ebisbox = a_cellPhi.getEBISBox();

    // Single-valued data.
    BaseFab<Real>&       regFacePhi = a_facePhi[dir].getSingleValuedFAB();
    const BaseFab<Real>& regSlopes  = a_normalSlopes.getSingleValuedFAB();
    const BaseFab<Real>& regStates  = a_cellPhi.getSingleValuedFAB();
    const BaseFab<Real>& regCellVel = a_cellVel.getSingleValuedFAB();
    const BaseFab<Real>& regFaceVel = a_faceVel[dir].getSingleValuedFAB();

    // Iteration space for the kernels. When upwinding we want to set phi on the faces, so the iteration space is
    // defined by the faces of this box (in direction dir).
    CH_assert(a_cellBox == m_amr->getGrids(m_realm)[a_level][a_dit]);

    const Vector<FaceIndex>& irregFaces = (*m_irregFaces[a_level])[a_dit][dir];

    // Interior faces.
    Box interiorFaces = grow(a_cellBox, 1);
    interiorFaces &= a_domain;
    interiorFaces.grow(dir, -1);
    interiorFaces.surroundingNodes(dir);

    // Boundary faces on lo/high side.
    Box bndryFacesLo = adjCellLo(domainBox, dir, -1);
    Box bndryFacesHi = adjCellHi(domainBox, dir, -1);

    bndryFacesLo &= a_cellBox;
    bndryFacesHi &= a_cellBox;

    // In 3D, the corner term of the corner transport upwind method,
    //
    //    (dt/dx)^2 * |v_t| * |v_s| * (phi - phi_t - phi_s + phi_ts)/3,
    //
    // with t and s the transverse directions and phi_t, phi_s, phi_ts the upwind neighbors in t, in s, and across the
    // corner. Summed over the three face directions, it completes the update to the product of one-dimensional upwind
    // updates. Without it the update is unstable for Courant numbers above 1/2 in all three directions.
    auto regularCornerTerm = [&](const IntVect& a_cell) -> Real {
      Real term = 0.0;

#if CH_SPACEDIM == 3
      const int  t  = (dir + 1) % 3;
      const int  s  = (dir + 2) % 3;
      const Real vt = regCellVel(a_cell, t);
      const Real vs = regCellVel(a_cell, s);

      if (vt != 0.0 && vs != 0.0) {
        const IntVect et = (vt > 0.0) ? -BASISV(t) : BASISV(t);
        const IntVect es = (vs > 0.0) ? -BASISV(s) : BASISV(s);

        // Covered cells have no state, and the cells outside the domain have no corner value, so the term is left out
        // next to them.
        if (!a_domain.contains(a_cell + et + es) || ebisbox.isCovered(a_cell + et) || ebisbox.isCovered(a_cell + es) ||
            ebisbox.isCovered(a_cell + et + es)) {
          return term;
        }

        term = dtx[t] * dtx[s] * std::abs(vt) * std::abs(vs) *
               (regStates(a_cell, m_comp) - regStates(a_cell + et, m_comp) - regStates(a_cell + es, m_comp) +
                regStates(a_cell + et + es, m_comp)) /
               3.0;
      }
#endif

      return term;
    };

    // The faces of a cell on one side, for a side that lies inside the domain. The cut cells of the box and its first
    // layer of ghost cells read them from the faces stored by the realm; other cells query the graph. The returned
    // reference is valid until the next call.
    const BaseIVFAB<FaceStencil>& cutCellFaces = (*m_amr->getCutCellFaces(m_realm, m_phase)[a_level])[a_dit];
    const Box                     grownBox     = grow(a_cellBox, 1) & a_domain;

    FaceStencil graphFaces;

    auto facesOf = [&](const VolIndex& a_vof, const int a_dir, const Side::LoHiSide a_side) -> const FaceStencil& {
      const IntVect iv = a_vof.gridIndex();

      if (grownBox.contains(iv) && ebisbox.isIrregular(iv)) {
        return cutCellFaces(a_vof, 2 * a_dir + ((a_side == Side::Lo) ? 0 : 1));
      }

      graphFaces.clear();

      const Vector<FaceIndex> faces = ebisbox.getFaces(a_vof, a_dir, a_side);

      for (int iface = 0; iface < faces.size(); iface++) {
        graphFaces.add(faces[iface], 1.0);
      }

      return graphFaces;
    };

    // The upwind neighbor of a cut cell in a direction, if it is reached through a single face inside the domain.
    auto upwindNeighbour =
      [&](VolIndex& a_neighbour, const VolIndex& a_vof, const int a_dir, const Real a_vel) -> bool {
      const Side::LoHiSide side = (a_vel > 0.0) ? Side::Lo : Side::Hi;
      const IntVect        iv   = a_vof.gridIndex() + ((a_vel > 0.0) ? -BASISV(a_dir) : BASISV(a_dir));

      if (!a_domain.contains(iv)) {
        return false;
      }

      const FaceStencil& faces = facesOf(a_vof, a_dir, side);

      if (faces.size() != 1) {
        return false;
      }

      a_neighbour = faces.face(0).getVoF(side);

      return true;
    };

    // The corner term in cut cells. It is left out where the upwind neighbors cannot be reached.
    auto irregularCornerTerm = [&](const VolIndex& a_vof) -> Real {
      Real term = 0.0;

#if CH_SPACEDIM == 3
      const int  t  = (dir + 1) % 3;
      const int  s  = (dir + 2) % 3;
      const Real vt = a_cellVel(a_vof, t);
      const Real vs = a_cellVel(a_vof, s);

      VolIndex vofT;
      VolIndex vofS;
      VolIndex vofTS;

      if (vt != 0.0 && vs != 0.0 && upwindNeighbour(vofT, a_vof, t, vt) && upwindNeighbour(vofS, a_vof, s, vs) &&
          upwindNeighbour(vofTS, vofT, s, vs)) {
        term = dtx[t] * dtx[s] * std::abs(vt) * std::abs(vs) *
               (a_cellPhi(a_vof, m_comp) - a_cellPhi(vofT, m_comp) - a_cellPhi(vofS, m_comp) +
                a_cellPhi(vofTS, m_comp)) /
               3.0;
      }
#endif

      return term;
    };

    // The upwind difference of a regular cell in a transverse direction. Cells outside the domain have no state, so
    // the difference is zero where the upwind neighbor lies outside it.
    auto transverseSlope = [&](const IntVect& a_cell, const int a_transverseDir) -> Real {
      const Real    vel        = regCellVel(a_cell, a_transverseDir);
      const IntVect upwindCell = (vel > 0.0) ? a_cell - BASISV(a_transverseDir) : a_cell + BASISV(a_transverseDir);

      if (vel == 0.0 || !domainBox.contains(upwindCell)) {
        return 0.0;
      }

      return (vel > 0.0) ? regStates(a_cell, m_comp) - regStates(upwindCell, m_comp)
                         : regStates(upwindCell, m_comp) - regStates(a_cell, m_comp);
    };

    // Transverse (CTU) terms of a cell, added to an extrapolated state.
    auto addTransverseTerms = [&](Real& a_prim, const IntVect& a_cell) -> void {
      for (int transverseDir = 0; transverseDir < SpaceDim; transverseDir++) {
        if (transverseDir != dir) {
          a_prim -= 0.5 * dtx[transverseDir] * regCellVel(a_cell, transverseDir) *
                    transverseSlope(a_cell, transverseDir);
        }
      }

      a_prim += regularCornerTerm(a_cell);
    };

    // Regular upwind kernel. This also includes the transverse terms; also not that we call this on the
    // face-centered box so for a grid face with index iv, the cell on the left side of the face has index
    // iv - BASISV(dir)
    auto regularKernel = [&](const IntVect& iv) -> void {
      // Cells that are left/right of the current face.
      const IntVect cellLeft = iv - BASISV(dir);
      const IntVect cellRigh = iv;

      // Normal extrapolation.
      Real primLeft = regStates(cellLeft, m_comp) +
                      0.5 * std::min(1.0, 1.0 - regCellVel(cellLeft, dir) * dtx[dir]) * regSlopes(cellLeft, dir);
      Real primRigh = regStates(cellRigh, m_comp) -
                      0.5 * std::min(1.0, 1.0 + regCellVel(cellRigh, dir) * dtx[dir]) * regSlopes(cellRigh, dir);

      // The transverse (CTU) terms.
      addTransverseTerms(primLeft, cellLeft);
      addTransverseTerms(primRigh, cellRigh);

      // Solve the Riemann problem.
      Real&       facePhi = regFacePhi(iv, m_comp);
      const Real& faceVel = regFaceVel(iv, m_comp);

      if (faceVel > 0.0) {
        facePhi = primLeft;
      }
      else if (faceVel < 0.0) {
        facePhi = primRigh;
      }
      else {
        facePhi = 0.0;
      }
    };

    // Kernel for cells abutting the boundaries on the low end. Note that the input box
    // to this kernel is a cell-centered box, so the input IntVect is the
    // both the face index and the cell index to the right of the face.
    auto boundaryKernelLo = [&](const IntVect& iv) -> void {
      // Normal extrapolation from the cell to the right of the face, and the transverse terms.
      Real primLeft = 0.0;
      Real primRigh = regStates(iv, m_comp) -
                      0.5 * std::min(1.0, 1.0 + regCellVel(iv, dir) * dtx[dir]) * regSlopes(iv, dir);

      addTransverseTerms(primRigh, iv);

      // Solve the Riemann problem.
      Real&       facePhi = regFacePhi(iv, m_comp);
      const Real& faceVel = regFaceVel(iv, m_comp);

      if (faceVel > 0.0) {
        facePhi = primLeft;
      }
      else if (faceVel < 0.0) {
        facePhi = primRigh;
      }
      else {
        facePhi = 0.0;
      }
    };

    // Kernel for cells abutting the boundaries on the low end. Note that the input box
    // to this kernel is a cell-centered box, so the boundary face index is the input
    // IntVect + BASISV(dir)
    // both the face index and the cell index to the right of the face.
    auto boundaryKernelHi = [&](const IntVect& iv) -> void {
      // Normal extrapolation from the cell to the left of the face, and the transverse terms.
      Real primLeft = regStates(iv, m_comp) +
                      0.5 * std::min(1.0, 1.0 - regCellVel(iv, dir) * dtx[dir]) * regSlopes(iv, dir);
      Real primRigh = 0.0;

      addTransverseTerms(primLeft, iv);

      // Solve the Riemann problem.
      Real&       facePhi = regFacePhi(iv + BASISV(dir), m_comp);
      const Real& faceVel = regFaceVel(iv + BASISV(dir), m_comp);

      if (faceVel > 0.0) {
        facePhi = primLeft;
      }
      else if (faceVel < 0.0) {
        facePhi = primRigh;
      }
      else {
        facePhi = 0.0;
      }
    };

    // Cut-cell kernel. Same as the above but we need to explicitly ensure that
    // we are getting the correct left/right vofs (cells might be multi-valued).
    auto irregularKernel = [&](const FaceIndex& face) -> void {
      const VolIndex& vofLeft = face.getVoF(Side::Lo);
      const VolIndex& vofRigh = face.getVoF(Side::Hi);

      if (!face.isBoundary()) {
        CH_assert(a_domain.contains(vofLeft.gridIndex()));
        CH_assert(a_domain.contains(vofRigh.gridIndex()));

        Real primLeft = a_cellPhi(vofLeft, m_comp) +
                        0.5 * std::min(1.0, 1.0 - a_cellVel(vofLeft, dir) * dtx[dir]) * a_normalSlopes(vofLeft, dir);
        Real primRigh = a_cellPhi(vofRigh, m_comp) -
                        0.5 * std::min(1.0, 1.0 + a_cellVel(vofRigh, dir) * dtx[dir]) * a_normalSlopes(vofRigh, dir);

        // Compute the transverse (CTU) terms.
        if (m_useCTU) {
          for (int transverseDir = 0; transverseDir < SpaceDim; transverseDir++) {

            if (transverseDir != dir) {
              Real slopeLeft = 0.0;
              Real slopeRigh = 0.0;

              // Availability of cells used for transverse slopes. We turn off the transverse
              // terms if the required cells are not available.
              const IntVect ivLeftUp   = vofLeft.gridIndex() + BASISV(transverseDir);
              const IntVect ivLeftDown = vofLeft.gridIndex() - BASISV(transverseDir);
              const IntVect ivRighUp   = vofRigh.gridIndex() + BASISV(transverseDir);
              const IntVect ivRighDown = vofRigh.gridIndex() - BASISV(transverseDir);

              // Transverse term in cell to the left.
              if (a_cellVel(vofLeft, transverseDir) < 0.0 && a_domain.contains(ivLeftUp)) {
                const FaceStencil& facesHi = facesOf(vofLeft, transverseDir, Side::Hi);

                const int nFaces = facesHi.size();

                if (nFaces > 0) {
                  Real phiUp = 0.0;
                  for (int iface = 0; iface < nFaces; iface++) {
                    phiUp += a_cellPhi(facesHi.face(iface).getVoF(Side::Hi), m_comp);
                  }

                  phiUp /= nFaces;

                  slopeLeft = phiUp - a_cellPhi(vofLeft, m_comp);
                }
              }
              else if (a_cellVel(vofLeft, transverseDir) > 0.0 && a_domain.contains(ivLeftDown)) {
                const FaceStencil& facesLo = facesOf(vofLeft, transverseDir, Side::Lo);

                const int nFaces = facesLo.size();

                if (nFaces > 0) {
                  Real phiDown = 0.0;
                  for (int iface = 0; iface < nFaces; iface++) {
                    phiDown += a_cellPhi(facesLo.face(iface).getVoF(Side::Lo), m_comp);
                  }

                  phiDown /= nFaces;

                  slopeLeft = a_cellPhi(vofLeft, m_comp) - phiDown;
                }
              }

              // Transverse term in cell to the right
              if (a_cellVel(vofRigh, transverseDir) < 0.0 && a_domain.contains(ivRighUp)) {
                const FaceStencil& facesHi = facesOf(vofRigh, transverseDir, Side::Hi);

                const int nFaces = facesHi.size();

                if (nFaces > 0) {
                  Real phiUp = 0.0;
                  for (int iface = 0; iface < nFaces; iface++) {
                    phiUp += a_cellPhi(facesHi.face(iface).getVoF(Side::Hi), m_comp);
                  }
                  phiUp /= nFaces;

                  slopeRigh = phiUp - a_cellPhi(vofRigh, m_comp);
                }
              }
              else if (a_cellVel(vofRigh, transverseDir) > 0.0 && a_domain.contains(ivRighDown)) {
                const FaceStencil& facesLo = facesOf(vofRigh, transverseDir, Side::Lo);

                const int nFaces = facesLo.size();

                if (nFaces > 0) {
                  Real phiDown = 0.0;
                  for (int iface = 0; iface < nFaces; iface++) {
                    phiDown += a_cellPhi(facesLo.face(iface).getVoF(Side::Lo), m_comp);
                  }

                  phiDown /= nFaces;

                  slopeRigh = a_cellPhi(vofRigh, m_comp) - phiDown;
                }
              }

              primLeft -= 0.5 * dtx[transverseDir] * a_cellVel(vofLeft, transverseDir) * slopeLeft;
              primRigh -= 0.5 * dtx[transverseDir] * a_cellVel(vofRigh, transverseDir) * slopeRigh;
            }
          }

          primLeft += irregularCornerTerm(vofLeft);
          primRigh += irregularCornerTerm(vofRigh);
        }

        // Solve the Riemann problem.
        if (faceVel(face, m_comp) > 0.0) {
          facePhi(face, m_comp) = primLeft;
        }
        else if (faceVel(face, m_comp) < 0.0) {
          facePhi(face, m_comp) = primRigh;
        }
        else {
          facePhi(face, m_comp) = 0.0;
        }
      }
      else {
        // On the low/high boundary we don't have a characteristic coming into the domain so just set
        // the flux to whatever. If the domain face is multi-valued then set the outgoing flux equal to
        // the single-valued face flux.
        if (a_domain.contains(vofRigh.gridIndex())) {
          // Lo boundary face.
          facePhi(face, m_comp) = regFacePhi(vofRigh.gridIndex());
        }
        if (a_domain.contains(vofLeft.gridIndex())) {
          facePhi(face, m_comp) = regFacePhi(vofLeft.gridIndex() + BASISV(dir));
        }
      }
    };

    // Launch the kernels.
    BoxLoops::loop<D_DECL(1, 1, 1)>(interiorFaces, regularKernel);
    BoxLoops::loop<D_DECL(1, 1, 1)>(bndryFacesLo, boundaryKernelLo);
    BoxLoops::loop<D_DECL(1, 1, 1)>(bndryFacesHi, boundaryKernelHi);
    BoxLoops::loop(irregFaces, irregularKernel);
  }
}

void
CdrCTU::fluxCorrection(EBAMRFluxData&       a_facePhi,
                       const EBAMRFluxData& a_facePhiLow,
                       const EBAMRCellData& a_cellPhi,
                       const EBAMRFluxData& a_faceVelocity,
                       const Real           a_dt) noexcept
{
  CH_TIME("CdrCTU::fluxCorrection");
  if (m_verbosity > 5) {
    pout() << m_name + "::fluxCorrection" << endl;
  }

  // Fraction R of the correction that may take mass from each cell. It is 1 where nothing is limited, also in ghost
  // cells that no box owns.
  Scratch<EBAMRCellData> fraction = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, 1);

  DataOps::setValue(fraction, 1.0);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const RealVect           dtx   = a_dt / m_amr->getDx()[lvl];
    const RealVect           dx    = m_amr->getDx()[lvl];
    const RealVect           lo    = m_amr->getProbLo();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const Box        box     = dbl[din];
      const EBISBox&   ebisbox = ebisl[din];

      EBCellFAB&             frac    = (*(*fraction)[lvl])[din];
      const EBCellFAB&       phi     = (*a_cellPhi[lvl])[din];
      const EBFluxFAB&       phiHigh = (*a_facePhi[lvl])[din];
      const EBFluxFAB&       phiLow  = (*a_facePhiLow[lvl])[din];
      const EBFluxFAB&       faceVel = (*a_faceVelocity[lvl])[din];
      const BaseIVFAB<Real>& ebFlux  = (*m_ebFlux[lvl])[din];

      BaseFab<Real>&       fracReg = frac.getSingleValuedFAB();
      const BaseFab<Real>& phiReg  = phi.getSingleValuedFAB();

      // Regular cells: the first-order update, and the mass that the correction takes out of the cell. Cut cells are
      // done again below with their volume and area fractions and the EB flux.
      auto regularKernel = [&](const IntVect& iv) -> void {
        Real netLow  = 0.0;
        Real removed = 0.0;

        for (int dir = 0; dir < SpaceDim; dir++) {
          const BaseFab<Real>& fh = phiHigh[dir].getSingleValuedFAB();
          const BaseFab<Real>& fl = phiLow[dir].getSingleValuedFAB();
          const BaseFab<Real>& fv = faceVel[dir].getSingleValuedFAB();

          const IntVect hi = iv + BASISV(dir);

          // In an axisymmetric build an r-face's flux is weighted by r_f / r_c, see Measure::faceWeight.
          const Real wHi = Measure::faceWeight(iv, dir, Side::Hi, dx, lo);
          const Real wLo = Measure::faceWeight(iv, dir, Side::Lo, dx, lo);

          netLow += dtx[dir] * (wHi * fv(hi, m_comp) * fl(hi, m_comp) - wLo * fv(iv, m_comp) * fl(iv, m_comp));
          removed += dtx[dir] * std::max(0.0, wHi * fv(hi, m_comp) * (fh(hi, m_comp) - fl(hi, m_comp)));
          removed += dtx[dir] * std::max(0.0, -wLo * fv(iv, m_comp) * (fh(iv, m_comp) - fl(iv, m_comp)));
        }

        const Real massLow = std::max(0.0, phiReg(iv, m_comp) - netLow);

        fracReg(iv, m_comp) = (removed > massLow) ? massLow / removed : 1.0;
      };

      VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      const BaseIVFAB<FaceStencil>& cutCellFaces = (*m_amr->getCutCellFaces(m_realm, m_phase)[lvl])[din];

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        Real netLow  = dtx[0] * ebFlux(vof, m_comp) * ebisbox.bndryArea(vof);
        Real removed = 0.0;

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            const int          isign = sign(sit());
            const FaceStencil& faces = cutCellFaces(vof, 2 * dir + ((sit() == Side::Lo) ? 0 : 1));

            for (int iface = 0; iface < faces.size(); iface++) {
              const FaceIndex& face = faces.face(iface);
              const Real       area = ebisbox.areaFrac(face) * Measure::faceWeight(vof.gridIndex(), dir, sit(), dx, lo);
              const Real       v    = faceVel[dir](face, m_comp);

              netLow += dtx[dir] * isign * area * v * phiLow[dir](face, m_comp);
              removed += dtx[dir] *
                         std::max(0.0, isign * area * v * (phiHigh[dir](face, m_comp) - phiLow[dir](face, m_comp)));
            }
          }
        }

        const Real massLow = std::max(0.0, ebisbox.volFrac(vof) * phi(vof, m_comp) - netLow);

        frac(vof, m_comp) = (removed > massLow) ? massLow / removed : 1.0;
      };

      BoxLoops::loop(box, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }

    (*fraction)[lvl]->exchange();

    // The corrected face states. The correction on a face takes mass from the cell on one side and is limited by the
    // fraction of that cell.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const Box        box     = dbl[din];
      const EBISBox&   ebisbox = ebisl[din];

      const BaseFab<Real>& fracReg = (*(*fraction)[lvl])[din].getSingleValuedFAB();

      for (int dir = 0; dir < SpaceDim; dir++) {
        BaseFab<Real>&       fh = (*a_facePhi[lvl])[din][dir].getSingleValuedFAB();
        const BaseFab<Real>& fl = (*a_facePhiLow[lvl])[din][dir].getSingleValuedFAB();
        const BaseFab<Real>& fv = (*a_faceVelocity[lvl])[din][dir].getSingleValuedFAB();

        auto faceKernel = [&](const IntVect& iv) -> void {
          const IntVect left = iv - BASISV(dir);

          if (ebisbox.isMultiValued(left) || ebisbox.isMultiValued(iv)) {
            return;
          }

          const Real correction = fh(iv, m_comp) - fl(iv, m_comp);
          const Real flux       = fv(iv, m_comp) * correction;

          Real c = 1.0;

          if (flux > 0.0) {
            c = fracReg(left, m_comp);
          }
          else if (flux < 0.0) {
            c = fracReg(iv, m_comp);
          }

          fh(iv, m_comp) = fl(iv, m_comp) + c * correction;
        };

        BoxLoops::loop(surroundingNodes(box, dir), faceKernel);
      }
    }
  }
}

RealVect
CdrCTU::getEbNormalIntoFluid(const VolIndex& a_vof, const EBISBox& a_ebisbox) const noexcept
{
  return a_ebisbox.normal(a_vof);
}

bool
CdrCTU::getEbInflowState(Real&                a_phiEB,
                         const VolIndex&      a_vof,
                         const EBISBox&       a_ebisbox,
                         const int            a_level,
                         const DataIndex&     a_dit,
                         const BaseFab<bool>& a_coarseFineGhost) const noexcept
{
  // The EB flux is only known in cells of this level's grids, not in ghost cells on refinement boundaries.
  if (a_ebisbox.bndryArea(a_vof) <= 0.0 || a_coarseFineGhost(a_vof.gridIndex(), 0)) {
    return false;
  }

  const RealVect   n       = this->getEbNormalIntoFluid(a_vof, a_ebisbox);
  const EBCellFAB& cellVel = (*m_cellVelocity[a_level])[a_dit];

  RealVect v;

  for (int dir = 0; dir < SpaceDim; dir++) {
    v[dir] = cellVel(a_vof, dir);
  }

  const Real vn = v.dotProduct(n);

  if (vn <= 0.0) {
    return false;
  }

  a_phiEB = std::max(0.0, -(*m_ebFlux[a_level])[a_dit](a_vof, m_comp) / vn);

  return true;
}

void
CdrCTU::ebInflowState(EBFaceFAB&       a_facePhi,
                      const EBCellFAB& a_cellVel,
                      const EBFaceFAB& a_faceVel,
                      const Box&       a_cellBox,
                      const int        a_dir,
                      const int        a_level,
                      const DataIndex& a_dit,
                      const Real       a_dt) noexcept
{
  CH_TIME("CdrCTU::ebInflowState");
  if (m_verbosity > 5) {
    pout() << m_name + "::ebInflowState" << endl;
  }

  const RealVect dx      = m_amr->getDx()[a_level];
  const RealVect scale   = dx / dx[0];
  const EBISBox& ebisbox = a_cellVel.getEBISBox();
  const Box      faceBox = surroundingNodes(a_cellBox, a_dir);

  const BaseFab<bool>& coarseFineGhost = (*m_amr->getMask(s_coarse_fine_ghost, 1, m_realm)[a_level])[a_dit];

  // The cut cells of the box and its first layer of ghost cells, which are upwind of the faces of the box.
  VoFIterator& vofit = (*m_grownVofIter[a_level])[a_dit];

  const BaseIVFAB<FaceStencil>& cutCellFaces = (*m_amr->getCutCellFaces(m_realm, m_phase)[a_level])[a_dit];

  auto kernel = [&](const VolIndex& vof) -> void {
    Real phiEB = 0.0;

    // Only where the flow leaves the EB.
    if (!this->getEbInflowState(phiEB, vof, ebisbox, a_level, a_dit, coarseFineGhost)) {
      return;
    }

    const RealVect n = this->getEbNormalIntoFluid(vof, ebisbox);
    RealVect       v;

    for (int dir = 0; dir < SpaceDim; dir++) {
      v[dir] = a_cellVel(vof, dir);
    }

    const Real vn = v.dotProduct(n);

    for (SideIterator sit; sit.ok(); ++sit) {
      const Side::LoHiSide side  = sit();
      const int            isign = sign(side);

      const FaceStencil& faces = cutCellFaces(vof, 2 * a_dir + ((side == Side::Lo) ? 0 : 1));

      for (int iface = 0; iface < faces.size(); iface++) {
        const FaceIndex& face = faces.face(iface);

        if (face.isBoundary() || !faceBox.contains(face.gridIndex(Side::Hi))) {
          continue;
        }

        // Outgoing faces only.
        if (isign * a_faceVel(face, m_comp) <= 0.0) {
          continue;
        }

        // Face centroid relative to the cell center, and its distance from the EB plane in units of dx[0]. The offset
        // is in the unit cell, so its components are scaled by the spacing in their direction before the projection on
        // the physical normal.
        RealVect xf = ebisbox.centroid(face);

        xf[a_dir] = 0.5 * isign;

        const Real s   = std::max(0.0, ((xf - ebisbox.bndryCentroid(vof)) * scale).dotProduct(n));
        const Real tEB = s * dx[0] / vn;
        const Real f   = std::min(1.0, tEB / a_dt);

        a_facePhi(face, m_comp) = f * a_facePhi(face, m_comp) + (1.0 - f) * phiEB;
      }
    }
  };

  BoxLoops::loop(vofit, kernel);
}

Real
CdrCTU::minmod(const Real& dwl, const Real& dwr) noexcept
{
  Real slope = 0.0;

  if (dwl * dwr > 0.0) {
    slope = std::abs(dwl) < std::abs(dwr) ? dwl : dwr;
  }

  return slope;
}

Real
CdrCTU::superbee(const Real& dwl, const Real& dwr) noexcept
{
  Real slope = 0.0;

  if (dwl * dwr > 0.0) {
    const Real s1 = ChomboDischarge::CdrCTU::minmod(dwl, 2 * dwr);
    const Real s2 = ChomboDischarge::CdrCTU::minmod(dwr, 2 * dwl);

    if (s1 * s2 > 0.0) {
      slope = std::abs(s1) > std::abs(s2) ? s1 : s2;
    }
  }

  return slope;
}

Real
CdrCTU::monotonizedCentral(const Real& dwl, const Real& dwr) noexcept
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
