/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/*
  @file   CD_EBHelmholtzOp.cpp
  @brief  Implementation of CD_EBHelmholtzOp.H
  @author Robert Marskar
  @todo   Once performance and stability has settled down, remove the debug code in applyOpIrregular
*/

// Std includes
#include <cmath>
#include <vector>

// Chombo includes
#include <ParmParse.H>
#include <EBCellFactory.H>
#include <EBLevelGrid.H>
#include <EBFluxFactory.H>
#include <EBLevelDataOps.H>
#include <CH_Timer.H>

// Our includes
#include <CD_EBHelmholtzOp.H>
#include <CD_LeastSquares.H>
#include <CD_BoxLoops.H>
#include <CD_EBReflux.H>
#include <CD_DataOps.H>
#include <CD_ParallelOps.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

constexpr int EBHelmholtzOp::m_nComp;
constexpr int EBHelmholtzOp::m_comp;

EBHelmholtzOp::EBHelmholtzOp(const Location::Cell                             a_dataLocation,
                             const EBLevelGrid&                               a_eblgFine,
                             const EBLevelGrid&                               a_eblg,
                             const EBLevelGrid&                               a_eblgCoFi,
                             const EBLevelGrid&                               a_eblgCoar,
                             const EBLevelGrid&                               a_eblgCoarMG,
                             const RefCountedPtr<LevelData<BaseFab<bool>>>&   a_validCells,
                             const RefCountedPtr<EBMultigridInterpolator>&    a_interpolator,
                             const RefCountedPtr<EBReflux>&                   a_fluxReg,
                             const RefCountedPtr<EBCoarAve>&                  a_coarAve,
                             const RefCountedPtr<EBMGRestrict>&               a_restrictOp,
                             const RefCountedPtr<EBMGProlong>&                a_prolongOp,
                             const RefCountedPtr<EBMGRestrict>&               a_restrictOpMG,
                             const RefCountedPtr<EBMGProlong>&                a_prolongOpMG,
                             const RefCountedPtr<EBHelmholtzDomainBC>&        a_domainBc,
                             const RefCountedPtr<EBHelmholtzEBBC>&            a_ebBc,
                             const RealVect&                                  a_probLo,
                             const RealVect&                                  a_dx,
                             const int&                                       a_refToFine,
                             const int&                                       a_refToCoar,
                             const bool&                                      a_hasFine,
                             const bool&                                      a_hasCoar,
                             const bool&                                      a_hasMGObjects,
                             const Real&                                      a_alpha,
                             const Real&                                      a_beta,
                             const RefCountedPtr<LevelData<EBCellFAB>>&       a_Acoef,
                             const RefCountedPtr<LevelData<EBFluxFAB>>&       a_Bcoef,
                             const RefCountedPtr<LevelData<BaseIVFAB<Real>>>& a_BcoefIrreg,
                             const IntVect&                                   a_ghostPhi,
                             const IntVect&                                   a_ghostRhs,
                             const Smoother&                                  a_smoother,
                             const Real&                                      a_relaxFactor,
                             const int&                                       a_chebyOrder,
                             const Real&                                      a_chebyEigRatio,
                             const int&                                       a_rasInnerSweeps,
                             const bool                                       a_refluxFree)
  : LevelTGAHelmOp<LevelData<EBCellFAB>, EBFluxFAB>(false), // Time-independent
    m_smoother(a_smoother),
    m_dataLocation(a_dataLocation),
    m_hasMGObjects(a_hasMGObjects),
    m_hasFine(a_hasFine),
    m_hasCoar(a_hasCoar),
    m_refToCoar(a_hasCoar ? a_refToCoar : 1),
    m_refToFine(a_hasFine ? a_refToFine : 1),
    m_ghostPhi(a_ghostPhi),
    m_ghostRhs(a_ghostRhs),
    m_alpha(a_alpha),
    m_beta(a_beta),
    m_dx(a_dx),
    m_probLo(a_probLo),

    m_eblg(a_eblg),

    m_validCells(a_validCells),
    m_domainBc(a_domainBc),
    m_ebBc(a_ebBc),
    m_interpolator(a_interpolator),
    m_fluxReg(a_fluxReg),
    m_coarAve(a_coarAve),
    m_Acoef(a_Acoef),
    m_Bcoef(a_Bcoef),
    m_BcoefIrreg(a_BcoefIrreg)
{

  CH_TIME("EBHelmholtzOp::EBHelmholtzOp(...)");

  CH_assert(!a_Acoef.isNull());
  CH_assert(!a_Bcoef.isNull());
  CH_assert(!a_BcoefIrreg.isNull());

  CH_assert(a_Acoef->nComp() == 1);
  CH_assert(a_Bcoef->nComp() == 1);
  CH_assert(a_BcoefIrreg->nComp() == 1);

  // Default settings. Always solve for comp = 0. If you want something different, copy your
  // input two different data holders before you use AMRMultiGrid.
  m_doInterpCF       = true;
  m_doCoarsen        = true;
  m_doExchange       = true;
  m_refluxFree       = a_refluxFree;
  m_profile          = false;
  m_interval         = Interval(m_comp, m_comp);
  m_relaxFactor      = a_relaxFactor;
  m_numSmoothPreCond = 10;
  m_chebyOrder       = a_chebyOrder;
  m_chebyEigRatio    = a_chebyEigRatio;
  m_spectralRadius   = 2.0;
  m_spectralStale    = true;
  m_rasInnerSweeps   = a_rasInnerSweeps;

  ParmParse pp("EBHelmholtzOp");
  pp.query("reflux_free", m_refluxFree);
  pp.query("profile", m_profile);
  pp.query("precond_smooth", m_numSmoothPreCond);

  m_timer = Timer("EBHelmholtzOp");

  if (m_hasFine) {
    m_eblgFine = a_eblgFine;
    m_exchangeCopierFine.exchangeDefine(m_eblgFine.getDBL(), a_ghostPhi);
  }

  m_exchangeCopier.exchangeDefine(m_eblg.getDBL(), a_ghostPhi);

  // If we are using a centroid discretization we must interpolate three ghost cells in the general case. Issue a
  // warning if the interpolator doesn't fill enough ghost cells.
  if (m_dataLocation == Location::Cell::Centroid && m_hasCoar) {
    const int numFill = m_interpolator->getGhostCF();
    if (numFill < 3) {
      MayDay::Warning(
        "EBHelmholtzOp::EBHelmholtzOp() - interpolator is not filling enough ghost cells. Your discretization may be incorrect!");
    }
  }

  // Define restriction and prolongation operators.
  if (m_hasCoar) {
    m_eblgCoFi = a_eblgCoFi;
    m_eblgCoar = a_eblgCoar;

    m_restrictOp = a_restrictOp;
    m_prolongOp  = a_prolongOp;

    CH_assert(!(m_restrictOp.isNull()));
    CH_assert(!(m_prolongOp.isNull()));
  }

  if (m_hasMGObjects) {
    m_eblgCoarMG   = a_eblgCoarMG;
    m_restrictOpMG = a_restrictOpMG;
    m_prolongOpMG  = a_prolongOpMG;

    CH_assert(!(m_restrictOpMG.isNull()));
    CH_assert(!(m_prolongOpMG.isNull()));
  }

  // Define BC objects.
  const int ghostCF = m_hasCoar ? m_interpolator->getGhostCF() : 99;
  m_domainBc->define(m_dataLocation, m_eblg, m_probLo, m_dx);
  m_ebBc->define(m_dataLocation, m_eblg, m_validCells, m_probLo, m_dx, ghostCF);

  // Define the geometric cut-face stencils, the iterators and the stencil storage once, and then the stencils and
  // relaxation terms.
  this->defineCutFaceStencils();
  this->defineIterators();
  this->defineStencils();
}

void
EBHelmholtzOp::setAcoAndBco(const RefCountedPtr<LevelData<EBCellFAB>>&       a_Acoef,
                            const RefCountedPtr<LevelData<EBFluxFAB>>&       a_Bcoef,
                            const RefCountedPtr<LevelData<BaseIVFAB<Real>>>& a_BcoefIrreg)
{
  CH_TIME("EBHelmholtzOp::setAcoAndBco()");

  // Set new coefficients and then run defineStencils which will update all the stencils
  // and relaxation weights. The iterators and the stencil storage do not depend on the coefficients.
  m_Acoef      = a_Acoef;
  m_Bcoef      = a_Bcoef;
  m_BcoefIrreg = a_BcoefIrreg;

  this->defineStencils();
}

const RefCountedPtr<LevelData<EBCellFAB>>&
EBHelmholtzOp::getAcoef()
{
  return m_Acoef;
}

const RefCountedPtr<LevelData<EBFluxFAB>>&
EBHelmholtzOp::getBcoef()
{
  return m_Bcoef;
}

const RefCountedPtr<LevelData<BaseIVFAB<Real>>>&
EBHelmholtzOp::getBcoefIrreg()
{
  return m_BcoefIrreg;
}

EBHelmholtzOp::~EBHelmholtzOp()
{
  CH_TIME("EBHelmholtzOp::~EBHelmholtzOp()");
}

void
EBHelmholtzOp::turnOffCFInterp()
{
  CH_TIME("EBHelmholtzOp::turnOffCFInterp()");

  m_doInterpCF = false;
}

void
EBHelmholtzOp::turnOnCFInterp()
{
  CH_TIME("EBHelmholtzOp::turnOnCFInterp()");

  m_doInterpCF = true;
}

void
EBHelmholtzOp::turnOffExchange()
{
  CH_TIME("EBHelmholtzOp::turnOffExchange()");

  m_doExchange = false;
}

void
EBHelmholtzOp::turnOnExchange()
{
  CH_TIME("EBHelmholtzOp::turnOnExchange()");

  m_doExchange = true;
}

void
EBHelmholtzOp::turnOffCoarsening()
{
  CH_TIME("EBHelmholtzOp::turnOffCoarsening()");

  m_doCoarsen = false;
}

void
EBHelmholtzOp::turnOnCoarsening()
{
  CH_TIME("EBHelmholtzOp::turnOnCoarsening()");

  m_doCoarsen = true;
}

void
EBHelmholtzOp::allocateFlux() const noexcept
{
  CH_TIME("EBHelmholtzOp::allocateFlux");

  if (!m_flux.isDefined()) {
    m_flux.define(m_eblg.getDBL(), m_nComp, IntVect::Zero, EBFluxFactory(m_eblg.getEBISL()));

    // Refluxing only computes the faces on the refinement boundary, but EBReflux coarsens a wider band of fine faces.
    // Zero the storage once so that the faces which are never computed hold defined values.
    const DataIterator& dit  = m_flux.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      m_flux[dit[mybox]].setVal(0.0);
    }
  }
}

LevelData<EBFluxFAB>&
EBHelmholtzOp::getFlux() const
{
  CH_TIME("EBHelmholtzOp::getFlux()");

  return m_flux;
}

const LevelData<EBCellFAB>&
EBHelmholtzOp::getRelaxationCoeff() const noexcept
{
  CH_TIME("EBHelmholtzOp::getRelaxationCoeff");

  return m_relCoef;
}

int
EBHelmholtzOp::getChebyOrder() const noexcept
{
  return m_chebyOrder;
}

Real
EBHelmholtzOp::getChebyEigRatio() const noexcept
{
  return m_chebyEigRatio;
}

Real
EBHelmholtzOp::getSpectralRadius()
{
  CH_TIME("EBHelmholtzOp::getSpectralRadius");

  if (m_spectralStale) {
    this->computeSpectralRadius();

    m_spectralStale = false;
  }

  return m_spectralRadius;
}

int
EBHelmholtzOp::getRasInnerSweeps() const noexcept
{
  return m_rasInnerSweeps;
}

LayoutData<VoFIterator>&
EBHelmholtzOp::getVofIterIrreg() const noexcept
{
  return m_vofIterIrreg;
}

void
EBHelmholtzOp::defineCutFaceStencils()
{
  CH_TIME("EBHelmholtzOp::defineCutFaceStencils");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  for (int dir = 0; dir < SpaceDim; dir++) {
    m_interpStencil[dir].define(dbl);
    m_centroidGradStencil[dir].define(dbl);
  }

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBISBox& ebisbox = ebisl[din];
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    // The faces that connect one or more irregular vofs and that defineStencils visits are faces of the cut cells in
    // the grid box or its first layer of ghost cells.
    const Box        cellBox  = dbl[din];
    const Box        grownBox = grow(cellBox, 1) & m_eblg.getDomain();
    const IntVectSet irregIVS = ebisbox.getIrregIVS(grownBox);

    for (int dir = 0; dir < SpaceDim; dir++) {
      if (m_dataLocation == Location::Cell::Center) {
        m_interpStencil[dir][din].define(irregIVS, ebgraph, dir, m_nComp);
      }
      else {
        m_centroidGradStencil[dir][din].define(irregIVS, ebgraph, dir, m_nComp);
      }

      FaceIterator faceIt(irregIVS, ebgraph, dir, FaceStop::SurroundingNoBoundary);

      // defineStencils only visits faces with at least one vof in the grid box.
      auto kernel = [&](const FaceIndex& face) -> void {
        const bool inBox = cellBox.contains(face.gridIndex(Side::Lo)) || cellBox.contains(face.gridIndex(Side::Hi));

        if (!face.isBoundary() && inBox) {
          if (m_dataLocation == Location::Cell::Center) {
            m_interpStencil[dir][din](
              face,
              m_comp) = EBArith::getInterpStencil(face, IntVectSet(), ebisbox, m_eblg.getDomain());
          }
          else {
            constexpr int stencilWeight = 2;
            constexpr int stencilRadius = 2;
            constexpr int stencilOrder  = 2;

            const VoFStencil gradSten = LeastSquares::getGradSten(face,
                                                                  LeastSquares::FaceLocation::Centroid,
                                                                  LeastSquares::CellLocation::Centroid,
                                                                  ebisbox,
                                                                  m_dx,
                                                                  stencilRadius,
                                                                  stencilWeight,
                                                                  stencilOrder,
                                                                  IntVectSet());

            VoFStencil& projectedSten = m_centroidGradStencil[dir][din](face, m_comp);

            projectedSten.clear();

            if (gradSten.size() > 0) {
              projectedSten = LeastSquares::projectGradSten(gradSten, BASISREALV(dir));
            }
            else {
              MayDay::Warning("EBHelmholtz::defineCutFaceStencils -- could not find centroid stencil. Maybe your "
                              "multigrid runs too deep?");
            }
          }
        }
      };

      BoxLoops::loop(faceIt, kernel);
    }
  }
}

void
EBHelmholtzOp::defineIterators()
{
  CH_TIME("EBHelmholtzOp::defineIterators");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();

  EBCellFactory cellFact(ebisl);

  m_relCoef.define(dbl, m_nComp, IntVect::Zero, cellFact);

  m_vofIterIrreg.define(dbl);
  m_vofIterMulti.define(dbl);
  m_vofIterStenc.define(dbl);
  m_alphaDiagWeight.define(dbl);
  m_betaDiagWeight.define(dbl);
  m_relaxStencils.define(dbl);
  m_domainBndryBoxes.define(dbl);

  for (int dir = 0; dir < SpaceDim; dir++) {
    m_vofIterDomLo[dir].define(dbl);
    m_vofIterDomHi[dir].define(dbl);
    m_centroidFluxStencil[dir].define(dbl);
  }

  // Get the "colors" for multi-colored relaxation.
  EBArith::getMultiColors(m_colors);

  // First strip of cells on the inside of the computational domain. I.e. the "domain wall" cells where we need BCs.
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      Box domainBox = m_eblg.getDomain().domainBox();
      Box sidebox   = adjCellBox(domainBox, dir, sit(), 1);
      sidebox.shift(dir, -sign(sit()));
      m_sideBox.emplace(std::make_pair(dir, sit()), sidebox);
    }
  }

  const DataIterator& dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisbox = ebisl[din];
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    const IntVectSet irregIVS = ebisbox.getIrregIVS(cellBox);
    const IntVectSet multiIVS = ebisbox.getMultiCells(cellBox);

    // Define the cells where we explicitly store stencils. If we use cell-centered data we only
    // need explicit stencils for kappa*L(phi) on the cut-cells. If this is a centroid-based discretization
    // we also need those stencils for cells that share a grid face with a cut-cell. Those cells will have at least one
    // grid face where we can't use centered differencing.
    IntVectSet stencIVS = irregIVS;
    if (m_dataLocation == Location::Cell::Centroid) {

      // Iteration space
      VoFIterator vofit(irregIVS, ebgraph);

      auto kernel = [&](const VolIndex& vof) -> void {
        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            Vector<VolIndex> neighborVoFs = ebisbox.getVoFs(vof, dir, sit(), 1);

            for (const auto& curVoF : neighborVoFs.stdVector()) {
              if (ebisbox.isIrregular(curVoF.gridIndex())) {
                stencIVS |= curVoF.gridIndex();
              }
            }
          }
        }
      };

      BoxLoops::loop(vofit, kernel);

      stencIVS &= cellBox;
    }

    // Define iterators. These iterators run over the irregular cells, multi-valued cells only, and cells where we have
    // explicit stencils for kappa*L(phi). The domain iterators are iterators for cut-cells that neighbor a domain edge
    // (face)
    m_vofIterIrreg[din].define(irregIVS, ebgraph);
    m_vofIterMulti[din].define(multiIVS, ebgraph);
    m_vofIterStenc[din].define(stencIVS, ebgraph);

    for (int dir = 0; dir < SpaceDim; dir++) {
      const IntVectSet loIrreg = irregIVS & m_sideBox.at(std::make_pair(dir, Side::Lo));
      const IntVectSet hiIrreg = irregIVS & m_sideBox.at(std::make_pair(dir, Side::Hi));

      m_vofIterDomLo[dir][din].define(loIrreg, ebgraph);
      m_vofIterDomHi[dir][din].define(hiIrreg, ebgraph);
    }

    // Precompute the domain-boundary boxes for this patch so that applyDomainFlux/fillDomainFlux do
    // not have to recompute EBArith::loHi on every V-cycle. These depend only on the domain and the
    // grid layout, both of which are fixed for the life of the operator.
    DomainBndryBoxes& dbb = m_domainBndryBoxes[din];
    dbb.touchesDomain     = false;
    for (int dir = 0; dir < SpaceDim; dir++) {
      EBArith::loHi(dbb.loBox[dir], dbb.hasLo[dir], dbb.hiBox[dir], dbb.hasHi[dir], m_eblg.getDomain(), cellBox, dir);
      dbb.touchesDomain = dbb.touchesDomain || (dbb.hasLo[dir] == 1) || (dbb.hasHi[dir] == 1);
    }

    // Define data holders.
    m_relaxStencils[din].define(stencIVS, ebgraph, m_nComp);
    m_alphaDiagWeight[din].define(stencIVS, ebgraph, m_nComp);
    m_betaDiagWeight[din].define(stencIVS, ebgraph, m_nComp);

    for (int dir = 0; dir < SpaceDim; dir++) {
      m_centroidFluxStencil[dir][din].define(stencIVS, ebgraph, dir, m_nComp);
    }
  }
}

void
EBHelmholtzOp::defineStencils()
{
  CH_TIME("EBHelmholtzOp::defineStencils");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();

  // This contains the part of the eb flux that contains interior cells.
  const LayoutData<BaseIVFAB<VoFStencil>>& ebFluxStencil = m_ebBc->getGradPhiStencils();

  const DataIterator& dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBISBox& ebisbox = ebisl[din];
    const EBGraph& ebgraph = ebisbox.getEBGraph();

    // The cells with explicit stencils, as defined in defineIterators.
    const IntVectSet& stencIVS = m_relaxStencils[din].getIVS();

    // clang-format off
    // The below code may seem intimidating at first. What happens is that we explicitly store stencils for all cells that is either a cut-cell
    // or shares a face with a cut-cell. Now, we have to compute stencils explicitly for this subset of cells, and we need representations both
    // of centroid fluxes, i.e. b*grad(phi) (because of refluxing), and also kappa*div(F). The latter is obviously found by summing the finite
    // volume contributions.
    //
    //                    EB
    //                   /
    //    |------------|/ ----------|------------|
    //    |A           /           B|           C|
    //    |           /|            |            |
    //    |          / |            |     x      |
    //    |         /  |       x    |            |
    //    |        /  x|            |            |
    //    |-------/----|------------|------------|
    //    |D     /     |           E|           F|
    //    |     /      |            |            |
    //    |    /       |     x      |     x      |
    //    |   /    x   |            |            |
    //    |  /         |            |            |
    //    |-/----------|------------|------------|
    //     /
    //    EB
    //
    // The sketch above represents the principle behind the discretization. All the faces A-B, B-C, D-E, A-D, B-E require
    // explicit stencils for the fluxes through the faces. This is true even though E is a regular cell and B-C is a regular face.
    //
    // The code computes the required stencils using (essentially) the following procedure:
    //
    //   1. Iterate through all faces in cut-cells, and for a regular cell which shares at least one edge (face in 3D) with a cut-cell.
    //   2. Compute an approximation to the flux on the face centroid
    //   3. Store this flux stencil explicitly (it might be needed for refluxing operations).
    //   4. The face obviously connects two vofs, and if one of those vofs is a part of the subset of cells discussed above, add the flux
    //      contribution to that vof. For example, we need to store a flux stencil for
    //   5. Irregular cells have an extra face, the EB face. Add the flux contribution from that face into storage for kappa*div(F).
    //
    // Referring to the sketch above, we iterate through cells A, B, D, E and compute the face centroid fluxes for all these cells. This includes
    // e.g. the face connecting E and F. However, since F only has regular faces we don't store the stencil explicitly for that cell.
    //
    // clang-format on
    BaseIVFAB<VoFStencil>& opStencil  = m_relaxStencils[din];
    VoFIterator&           vofitStenc = m_vofIterStenc[din];
    VoFIterator&           vofitIrreg = m_vofIterIrreg[din];

    BoxLoops::loop(vofitStenc, [&](const VolIndex& vof) -> void {
      opStencil(vof, m_comp).clear();
    });

    for (int dir = 0; dir < SpaceDim; dir++) {
      BaseIFFAB<VoFStencil>& fluxStencils = m_centroidFluxStencil[dir][din];

      // 1.
      FaceIterator faceIt(stencIVS, ebgraph, dir, FaceStop::SurroundingNoBoundary);

      auto kernel = [&](const FaceIndex& face) -> void {
        if (!face.isBoundary()) {
          const VolIndex vofLo = face.getVoF(Side::Lo);
          const VolIndex vofHi = face.getVoF(Side::Hi);

          // 2.
          const VoFStencil fluxSten = this->getFaceCentroidFluxStencil(face, din);

          // 3.
          fluxStencils(face, m_comp) = fluxSten;

          VoFStencil loKappaDivFSten = fluxSten;
          VoFStencil hiKappaDivFSten = fluxSten;

          // Sign explanation. For vofLo, faceIt() is the face on the "high" side and
          // vice versa for vofHi
          // In an axisymmetric build an r-face's flux is also weighted by r_f / r_c, which differs between the two
          // cells; see Measure::faceWeight.
          const Real loWeight = Measure::faceWeight(vofLo.gridIndex(), dir, Side::Hi, m_dx, m_probLo);
          const Real hiWeight = Measure::faceWeight(vofHi.gridIndex(), dir, Side::Lo, m_dx, m_probLo);

          loKappaDivFSten *= ebisbox.areaFrac(face) / m_dx[face.direction()] * loWeight;
          hiKappaDivFSten *= -ebisbox.areaFrac(face) / m_dx[face.direction()] * hiWeight;

          // 4. Note that we prune storage here.
          if (stencIVS.contains(vofLo.gridIndex())) {
            opStencil(vofLo, m_comp) += loKappaDivFSten;
          }
          if (stencIVS.contains(vofHi.gridIndex())) {
            opStencil(vofHi, m_comp) += hiKappaDivFSten;
          }
        }
      };

      BoxLoops::loop(faceIt, kernel);
    }

    // 5. Add contributions to the operator from the EB faces.
    BoxLoops::loop(vofitIrreg, [&](const VolIndex& vof) -> void {
      VoFStencil ebSten = ebFluxStencil[din](vof, m_comp);

      ebSten *= (*m_BcoefIrreg)[din](vof, m_comp);

      opStencil(vof, m_comp) += ebSten;
    });
  }

  // Compute relaxation weights. The spectral radius is computed when the Chebyshev smoother first asks for it.
  this->computeDiagWeight();
  this->computeRelaxationCoefficient();
  this->makeAggStencil();

  m_spectralStale = true;
}

void
EBHelmholtzOp::setAlphaAndBeta(const Real& a_alpha, const Real& a_beta)
{
  CH_TIME("EBHelmholtzOp::setAlphaAndBeta(Real, Real)");

  m_alpha = a_alpha;
  m_beta  = a_beta;

  // The diagonal weights and the aggregate stencil do not depend on alpha and beta, which are passed to the stencil
  // when it is applied. Only the relaxation coefficient does, and the spectral radius through it.
  this->computeRelaxationCoefficient();

  m_spectralStale = true;
}

void
EBHelmholtzOp::residual(LevelData<EBCellFAB>&       a_residual,
                        const LevelData<EBCellFAB>& a_phi,
                        const LevelData<EBCellFAB>& a_rhs,
                        bool                        a_homogeneousPhysBC)
{
  CH_TIME("EBHelmholtzOp::residual(LD<EBCellFAB>, LD<EBCellFAB>, LD<EBCellFAB>, bool)");

  // Compute the residual = rhs - L(phi).
  this->applyOp(a_residual, a_phi, nullptr, a_homogeneousPhysBC, true); // residual = L(phi)
  this->axby(a_residual, a_residual, a_rhs, -1.0, 1.0);                 // residual = rhs - L(phi).
}

void
EBHelmholtzOp::preCond(LevelData<EBCellFAB>& a_corr, const LevelData<EBCellFAB>& a_residual)
{
  CH_TIME("EBHelmholtzOp::preCond");

  this->assignLocal(a_corr, a_residual);
  scaleLocal(a_corr, m_relCoef);

  this->relax(a_corr, a_residual, m_numSmoothPreCond);
}

void
EBHelmholtzOp::create(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::create");

  a_lhs.define(m_eblg.getDBL(), a_rhs.nComp(), a_rhs.ghostVect(), EBCellFactory(m_eblg.getEBISL()));
}

void
EBHelmholtzOp::assign(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::assign");

  a_rhs.copyTo(a_lhs);
}

void
EBHelmholtzOp::assignCopier(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs, const Copier& a_copier)
{
  CH_TIME("EBHelmholtzOp::assignCopier");

  a_rhs.copyTo(a_lhs, a_copier);
}

void
EBHelmholtzOp::assignLocal(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::assignLocal");

  a_rhs.localCopyTo(a_lhs);
}

Real
EBHelmholtzOp::dotProduct(const LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::dotProduct");

  const DisjointBoxLayout& dbl  = a_lhs.disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  Real sumKappaXY = 0.0;
  Real sumVolume  = 0.0;

#pragma omp parallel for schedule(runtime) reduction(+ : sumKappaXY, sumVolume)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const Box        cellBox = dbl[din];

    const EBCellFAB& X = a_lhs[din];
    const EBCellFAB& Y = a_rhs[din];

    const FArrayBox& regX = X.getFArrayBox();
    const FArrayBox& regY = Y.getFArrayBox();

    const EBISBox& ebisbox = X.getEBISBox();
    const EBGraph& ebgraph = ebisbox.getEBGraph();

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

    const bool isCovered   = ebisbox.isAllCovered();
    const bool isRegular   = ebisbox.isAllRegular();
    const bool isIrregular = !isCovered && !isRegular;

    if (isIrregular) {
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(m_vofIterIrreg[din], irregularKernel);
    }
    else if (isRegular) {
      // Fully-regular box: every cell is regular, so the regular kernel sums all of them. (Covered
      // boxes are skipped -- they contribute nothing to the inner product.)
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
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
EBHelmholtzOp::dotProductMaskedLocal(Real&                           a_sumKappaXY,
                                     Real&                           a_sumVolume,
                                     const LevelData<EBCellFAB>&     a_lhs,
                                     const LevelData<EBCellFAB>&     a_rhs,
                                     const LevelData<BaseFab<bool>>& a_mask,
                                     const bool                      a_needVolume) const noexcept
{
  CH_TIME("EBHelmholtzOp::dotProductMaskedLocal");

  // TLDR: Rank-local (un-reduced) partials for the masked AMR inner product. The caller (AMRMultigridKrylovOp)
  //       batches the per-level partials into a single MPI reduction; the volume is geometry-only and is reduced/
  //       cached once, so a_needVolume can be set false on subsequent calls to skip recomputing it.

  const DisjointBoxLayout& dbl  = a_lhs.disjointBoxLayout();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  Real sumKappaXY = 0.0;
  Real sumVolume  = 0.0;

#pragma omp parallel for schedule(runtime) reduction(+ : sumKappaXY, sumVolume)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const Box        cellBox = dbl[din];

    const EBCellFAB&     X    = a_lhs[din];
    const EBCellFAB&     Y    = a_rhs[din];
    const BaseFab<bool>& mask = a_mask[din];

    const FArrayBox& regX = X.getFArrayBox();
    const FArrayBox& regY = Y.getFArrayBox();

    const EBISBox& ebisbox = X.getEBISBox();

    // Cells masked out (covered by a finer level) are kept in the volume normalisation but excluded from the
    // numerator -- this matches Chombo's MultilevelLinearOp, which zeroes covered data before the per-level dot.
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

    const bool isCovered   = ebisbox.isAllCovered();
    const bool isRegular   = ebisbox.isAllRegular();
    const bool isIrregular = !isCovered && !isRegular;

    if (isIrregular) {
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(m_vofIterIrreg[din], irregularKernel);
    }
    else if (isRegular) {
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    }
  }

  a_sumKappaXY = sumKappaXY;
  a_sumVolume  = sumVolume;
}

void
EBHelmholtzOp::incr(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs, const Real a_scale)
{
  CH_TIME("EBHelmholtzOp::incr");

  DataOps::incr(a_lhs, a_rhs, a_scale);
}

void
EBHelmholtzOp::axby(LevelData<EBCellFAB>&       a_lhs,
                    const LevelData<EBCellFAB>& a_x,
                    const LevelData<EBCellFAB>& a_y,
                    const Real                  a_a,
                    const Real                  a_b)
{
  CH_TIME("EBHelmholtzOp::axby");

  DataOps::axby(a_lhs, a_x, a_y, a_a, a_b);
}

void
EBHelmholtzOp::scale(LevelData<EBCellFAB>& a_lhs, const Real& a_scale)
{
  CH_TIME("EBHelmholtzOp::scale");

  DataOps::scale(a_lhs, a_scale);
}

void
EBHelmholtzOp::scaleLocal(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs) noexcept
{
  CH_TIME("EBHelmholtzOp::scaleLocal");

  CH_assert(a_lhs.disjointBoxLayout() == a_rhs.disjointBoxLayout());

  const DataIterator& dit = a_lhs.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    EBCellFAB&       lhs = a_lhs[din];
    const EBCellFAB& rhs = a_rhs[din];

    lhs *= rhs;
  }
}

Real
EBHelmholtzOp::norm(const LevelData<EBCellFAB>& a_rhs, const int /*a_order*/)
{
  CH_TIMERS("EBHelmholtzOp::norm");
  CH_TIMER("EBHelmholtzOp::norm::regular_cells", t1);
  CH_TIMER("EBHelmholtzOp::norm::irregular_cells", t2);
  CH_TIMER("EBHelmholtzOp::norm::barrier", t3);

  // TLDR: This computes the Linf norm.
  Real maxNorm = 0.0;

  const DataIterator& dit = a_rhs.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime) reduction(max : maxNorm)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& rhs     = a_rhs[din];
    const FArrayBox& regRhs  = rhs.getFArrayBox();
    const EBISBox&   ebisbox = rhs.getEBISBox();
    const Box        box     = a_rhs.disjointBoxLayout()[din];

    // Not auto-vectorizable: the per-cell isRegular() guard is one blocker, but even a guard-free
    // rewrite would not vectorize -- this is an FP max-reduction, and GCC will not vectorize it
    // without -ffinite-math-only/-ffast-math, which this project deliberately does not set.
    auto regularKernel = [&](const IntVect& iv) -> void {
      if (ebisbox.isRegular(iv)) {
        maxNorm = std::max(maxNorm, std::abs(regRhs(iv, m_comp)));
      }
    };

    auto irregularKernel = [&](const VolIndex& vof) -> void {
      maxNorm = std::max(maxNorm, std::abs(rhs(vof, m_comp)));
    };

    // Launch the kernels.
    CH_START(t1);
    BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
    CH_STOP(t1);

    CH_START(t2);
    BoxLoops::loop(m_vofIterIrreg[din], irregularKernel);
    CH_STOP(t2);
  }

  // Adding an explicit MPI barrier here because the max routine is a blocking operation anyways, so this lets us spot
  // load imbalance.
  CH_START(t3);
  ParallelOps::barrier();
  CH_STOP(t3);

  maxNorm = ParallelOps::max(maxNorm);

  return maxNorm;
}

void
EBHelmholtzOp::setToZero(LevelData<EBCellFAB>& a_lhs)
{
  CH_TIME("EBHelmholtzOp::setToZero(LD<EBCellFAB>)");

  DataOps::setValue(a_lhs, 0.0);
}

void
EBHelmholtzOp::createCoarser(LevelData<EBCellFAB>& a_coarse, const LevelData<EBCellFAB>& a_fine, bool /*a_ghosted*/)
{
  CH_TIME("EBHelmholtzOp::createCoarser(LD<EBCellFAB>, LD<EBCellFAB>, bool)");

  EBCellFactory factCoar(m_eblgCoarMG.getEBISL());

  a_coarse.define(m_eblgCoarMG.getDBL(), a_fine.nComp(), a_fine.ghostVect(), factCoar);
}

void
EBHelmholtzOp::createCoarsened(LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs, const int& /*a_refRat*/)
{
  CH_TIME("EBHelmholtzOp::createCoarsened(LD<EBCellFAB>, LD<EBCellFAB>, bool)");

  CH_assert(m_hasCoar);

  EBCellFactory factCoFi(m_eblgCoFi.getEBISL());

  a_lhs.define(m_eblgCoFi.getDBL(), a_rhs.nComp(), a_rhs.ghostVect(), factCoFi);
}

void
EBHelmholtzOp::restrictResidual(LevelData<EBCellFAB>&       a_resCoar,
                                LevelData<EBCellFAB>&       a_phi,
                                const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::restrictResidual(LD<EBCellFAB>, LD<EBCellFAB>, LD<EBCellFAB>)");

  // Compute the residual on this level first. Make a temporary for that.
  LevelData<EBCellFAB>& res = this->getZeroedScratch(a_phi);
  this->residual(res, a_phi, a_rhs, true);

  // Restrict it onto the coarse level.
  m_restrictOpMG->restrictResidual(a_resCoar, res, m_interval);
}

void
EBHelmholtzOp::prolongIncrement(LevelData<EBCellFAB>& a_phi, const LevelData<EBCellFAB>& a_correctCoarse)
{
  CH_TIME("EBHelmholtzOp::prolongIncrement(LD<EBCellFAB>, LD<EBCellFAB>)");

  m_prolongOpMG->prolongResidual(a_phi, a_correctCoarse, m_interval);
}

int
EBHelmholtzOp::refToCoarser()
{
  return m_refToCoar;
}

void
EBHelmholtzOp::AMROperator(LevelData<EBCellFAB>&             a_Lphi,
                           const LevelData<EBCellFAB>&       a_phiFine,
                           const LevelData<EBCellFAB>&       a_phi,
                           const LevelData<EBCellFAB>&       a_phiCoar,
                           const bool                        a_homogeneousPhysBC,
                           AMRLevelOp<LevelData<EBCellFAB>>* a_finerOp)
{
  CH_TIME("EBHelmholtzOp::AMROperator(4xLD<EBCellFAB>, bool, AMRLevelOp<LD<EBCellFAB> >*)");

  if (m_profile) {
    m_timer.startEvent("AMROperator");
  }

  if (m_refluxFree) {
    this->refluxFreeAMROperator(a_Lphi, a_phiFine, a_phi, a_phiCoar, a_homogeneousPhysBC, a_finerOp);
  }
  else {
    // Standard approach:
    //
    // If we have a finer level, there is a chance that the stencils from the EB will reach under it, in which case
    // it might fetch potentially bogus data. A clunky way of handling this is to coarsen the data on the fine level
    // first. The best solution would probably be to have the EB flux stencil reach directly into the fine level.
    if (m_hasFine && m_doCoarsen) {
      auto* fineOp = (EBHelmholtzOp*)a_finerOp;
      fineOp->coarsenCell((LevelData<EBCellFAB>&)a_phi, a_phiFine);
    }

    this->applyOp(a_Lphi, a_phi, &a_phiCoar, a_homogeneousPhysBC, false);

    if (m_hasFine) {
      this->reflux(a_Lphi, a_phiFine, a_phi, *a_finerOp);
    }
  }

  if (m_profile) {
    m_timer.stopEvent("AMROperator");
    m_timer.eventReport(pout(), false);
  }
}

void
EBHelmholtzOp::refluxFreeAMROperator(LevelData<EBCellFAB>&             a_Lphi,
                                     const LevelData<EBCellFAB>&       a_phiFine,
                                     const LevelData<EBCellFAB>&       a_phi,
                                     const LevelData<EBCellFAB>&       a_phiCoar,
                                     const bool                        a_homogeneousPhysBC,
                                     AMRLevelOp<LevelData<EBCellFAB>>* a_finerOp)
{
  CH_TIME("EBHelmholtzOp::refluxFreeAMROperator(4xLD<EBCellFAB>, bool, AMRLevelOp<LD<EBCellFAB> >*)");

  // TLDR: This is the "reflux-free" version of the AMROperator which gets rid of the refluxing step and
  //       rather replaces the whole coarse-fine choreopgraphy by conservative flux coarsening. This routine is
  //       a bit more complex and more expensive than the other version.

  // If we have a finer level, there is a chance that the stencils from the EB will reach under it, in which case
  // it might fetch potentially bogus data. A clunky way of handling this is to coarsen the data on the fine level
  // first. The best solution would probably be to have the EB flux stencil reach directly into the fine level.
  if (m_hasFine && m_doCoarsen) {
    auto* fineOp = (EBHelmholtzOp*)a_finerOp;
    fineOp->coarsenCell((LevelData<EBCellFAB>&)a_phi, a_phiFine);
  }

  this->allocateFlux();

  // Make sure this level has updated ghost cells. The guards around these calls
  // are there because MFHelmholtzOp might decide to update ghost cells for us, in
  // which case we won't redo them.
  if (m_doExchange) {
    auto& phi = (LevelData<EBCellFAB>&)a_phi;

    phi.exchange(m_exchangeCopier);
  }
  if (m_hasCoar && m_doInterpCF) {
    this->inhomogeneousCFInterp((LevelData<EBCellFAB>&)a_phi, a_phiCoar);
  }

  // Compute the centroid-centered fluxes on this level.
  this->computeFlux(a_phi);

  // Finer level must compute fluxes and coarsens them onto this level. We also update the ghost cells,
  // although this MIGHT have been done already we have no guarantee of that. Then we coarsen those fluxes
  // onto this level.
  if (m_hasFine) {
    auto* fineOp = (EBHelmholtzOp*)a_finerOp;

    fineOp->allocateFlux();

    auto& phiFine = (LevelData<EBCellFAB>&)a_phiFine;

    phiFine.exchange(m_exchangeCopierFine);
    fineOp->inhomogeneousCFInterp(phiFine, a_phi);

    fineOp->computeFlux(a_phiFine);
    fineOp->coarsenFlux(m_flux, fineOp->getFlux());
  }

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();

  const DataIterator& dit  = dbl.dataIterator();
  const int           nbox = dit.size();

  // Fill the domain fluxes.
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    this->fillDomainFlux(m_flux[din], a_phi[din], dbl[din], din, a_homogeneousPhysBC);
  }

  // The above calls replaced the fluxes on this level by (conservative) averages of the fluxes on
  // the finer level. We can proceed as usual now, ignoring the fine level.
  const RealVect inverseDx = 1.0 / m_dx;
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisbox = ebisl[din];

    EBCellFAB& Lphi    = a_Lphi[din];
    FArrayBox& LphiReg = Lphi.getFArrayBox();

    const EBCellFAB& phi  = a_phi[din];
    const EBCellFAB& Aco  = (*m_Acoef)[din];
    const EBFluxFAB& Bco  = (*m_Bcoef)[din];
    const EBFluxFAB& flux = m_flux[din];

    const BaseIVFAB<Real>&       BcoIrreg      = (*m_BcoefIrreg)[din];
    const BaseIVFAB<VoFStencil>& ebFluxStencil = m_ebBc->getGradPhiStencils()[din];
    const BaseIVFAB<Real>&       alphaDiag     = m_alphaDiagWeight[din];

    // Add alpha-term.
    Lphi.setVal(0.0);
    Lphi += Aco;
    Lphi *= phi;
    Lphi *= m_alpha;

    // Add in the beta-term -- b-coefficient and m_beta is already a part of the flux.
    for (int dir = 0; dir < SpaceDim; dir++) {
      const FArrayBox& fluxReg = flux[dir].getFArrayBox();
      const IntVect    shift   = BASISV(dir); // Hoisted so the offset is loop-invariant.

      auto regularKernel = [&](const IntVect& iv) -> void {
        LphiReg(iv, m_comp) += inverseDx[dir] * (fluxReg(iv + shift, m_comp) - fluxReg(iv, m_comp));
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    }

    // Kernel for cut-cells. This will add everything except the inhomogeneous flux through the EB
    // and the domain fluxes in cut-cells.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      // Stencil that describes the EB flux into the cell. This is the part of the flux due to
      // beta * b * dphi/dn on the EB face.
      const VoFStencil& ebFluxSten = ebFluxStencil(vof, m_comp);

      // Set L(phi) = kappa * alpha * Acoef * phi
      Lphi(vof, m_comp) = alphaDiag(vof, m_comp) * phi(vof, m_comp);

      // Add in the fluxes from the non-EB/non-domain cut-cell faces. When doing this we set
      // L(phi) = kappa * alpha * Acoef * phi + beta * sum_f(b*grad(phi)) where the sum runs
      // over internal faces.
      for (int dir = 0; dir < SpaceDim; dir++) {
        const EBFaceFAB& faceFlux = flux[dir];

        for (SideIterator sit; sit.ok(); ++sit) {
          const Side::LoHiSide side = sit();

          const int               isign = sign(side);
          const Vector<FaceIndex> faces = ebisbox.getFaces(vof, dir, side);

          for (int iface = 0; iface < faces.size(); iface++) {
            const FaceIndex& face     = faces[iface];
            const Real       faceArea = ebisbox.areaFrac(face);

            // Distinguish between domain and internal faces; the domain bc object does not multiply the
            // flux by beta.
            Real curFlux = 0.0;
            if (!face.isBoundary()) {
              curFlux = faceFlux(face, m_comp);
            }
            else {
              curFlux = m_domainBc->getFaceFlux(vof, phi, Bco[dir], dir, sit(), din, a_homogeneousPhysBC);
              curFlux *= m_beta;
            }

            Lphi(vof, m_comp) += isign * inverseDx[dir] * faceArea * curFlux;
          }
        }
      }

      // Add in the flux from the EB face. After this the only term missing the inhomogeneous
      // flux from the EB. I.e. when dphi/dn = w_b * phi_b + sum(w_i * phi(i)) then we are
      // missing only the term w_b * phi_b. This is added by the EBBC object.
      for (int i = 0; i < ebFluxSten.size(); i++) {
        const Real      weight = ebFluxSten.weight(i);
        const VolIndex& ivof   = ebFluxSten.vof(i);

        Lphi(vof, m_comp) += m_beta * BcoIrreg(vof, m_comp) * weight * phi(ivof, m_comp);
      }
    };
    BoxLoops::loop(m_vofIterIrreg[din], irregularKernel);

    // Finally, add in the inhomogeneous EB flux.
    m_ebBc->applyEBFlux(m_vofIterIrreg[din], Lphi, phi, BcoIrreg, din, m_beta, a_homogeneousPhysBC);
  }
}

void
EBHelmholtzOp::AMROperatorNF(LevelData<EBCellFAB>&       a_Lphi,
                             const LevelData<EBCellFAB>& a_phi,
                             const LevelData<EBCellFAB>& a_phiCoar,
                             bool                        a_homogeneousPhysBC)
{
  CH_TIME("EBHelmholtzOp::AMROperatorNF(3xLD<EBCellFAB>, bool)");

  this->applyOp(a_Lphi, a_phi, &a_phiCoar, a_homogeneousPhysBC, false);
}

void
EBHelmholtzOp::AMROperatorNC(LevelData<EBCellFAB>&             a_Lphi,
                             const LevelData<EBCellFAB>&       a_phiFine,
                             const LevelData<EBCellFAB>&       a_phi,
                             bool                              a_homogeneousPhysBC,
                             AMRLevelOp<LevelData<EBCellFAB>>* a_finerOp)
{
  CH_TIME("EBHelmholtzOp::AMROperatorNC(3xLD<EBCellFAB>, bool, AMRLevelOp<LD<EBCellFAB> >)");

  LevelData<EBCellFAB> phiCoar; // Should be safe on the bottom AMR level because only multigrid levels exist below.
  this->AMROperator(a_Lphi, a_phiFine, a_phi, phiCoar, a_homogeneousPhysBC, a_finerOp);
}

void
EBHelmholtzOp::AMRResidual(LevelData<EBCellFAB>&             a_residual,
                           const LevelData<EBCellFAB>&       a_phiFine,
                           const LevelData<EBCellFAB>&       a_phi,
                           const LevelData<EBCellFAB>&       a_phiCoar,
                           const LevelData<EBCellFAB>&       a_rhs,
                           bool                              a_homogeneousPhysBC,
                           AMRLevelOp<LevelData<EBCellFAB>>* a_finerOp)
{
  CH_TIME("EBHelmholtzOp::AMRResidual(5xLD<EBCellFAB>, bool, AMRLevelOp<LD<EBCellFAB> >)");

  // We are computing the residual res = rhs - L(phi). This should include refluxing and all that, and possibly
  // also accounting for EB flux stencils that reach under the fine level (handled in AMROperator).

  this->AMROperator(a_residual, a_phiFine, a_phi, a_phiCoar, a_homogeneousPhysBC, a_finerOp); // a_residual =  L(phi)
  this->axby(a_residual, a_rhs, a_residual, 1., -1.); // a_residual = rhs - -L(phi)
}

void
EBHelmholtzOp::AMRResidualNF(LevelData<EBCellFAB>&       a_residual,
                             const LevelData<EBCellFAB>& a_phi,
                             const LevelData<EBCellFAB>& a_phiCoar,
                             const LevelData<EBCellFAB>& a_rhs,
                             bool                        a_homogeneousPhysBC)
{
  CH_TIME("EBHelmholtzOp::AMRResidualNF(3xLD<EBCellFAB>, bool)");

  // In this case we want to compute the residual on the finest level, knowing that there are no finer levels with which
  // we have to reflux.
  this->AMROperatorNF(a_residual, a_phi, a_phiCoar, a_homogeneousPhysBC); // a_residual = L(phi)
  this->axby(a_residual, a_rhs, a_residual, 1., -1.);                     // a_residual = rhs - L(phi)
}

void
EBHelmholtzOp::AMRResidualNC(LevelData<EBCellFAB>&             a_residual,
                             const LevelData<EBCellFAB>&       a_phiFine,
                             const LevelData<EBCellFAB>&       a_phi,
                             const LevelData<EBCellFAB>&       a_rhs,
                             bool                              a_homogeneousPhysBC,
                             AMRLevelOp<LevelData<EBCellFAB>>* a_finerOp)
{
  CH_TIME("EBHelmholtzOp::AMRResidual(4xLD<EBCellFAB>, bool, AMRLevelOp<LD<EBCellFAB> >)");

  // We are computing the residual res = rhs - L(phi). We know that there are no coarser levels so we don't have to
  // worry about coarse-fine interpolation, but we still have to reflux.

  this->AMROperatorNC(a_residual, a_phiFine, a_phi, a_homogeneousPhysBC, a_finerOp); // a_residual = L(phi)
  this->axby(a_residual, a_rhs, a_residual, 1., -1.);                                // a_residual = rhs - L(phi)
}

void
EBHelmholtzOp::AMRRestrict(LevelData<EBCellFAB>&       a_residualCoarse,
                           const LevelData<EBCellFAB>& a_residual,
                           const LevelData<EBCellFAB>& a_correction,
                           const LevelData<EBCellFAB>& a_coarseCorrection,
                           bool /*a_skip_res*/)
{
  CH_TIME("EBHelmholtzOp::AMRRestrict(4xLD<EBCellFAB>, bool)");

  // TLDR: We want to restrict the residual onto the coarser level. So we just compute it on this level
  //       and have our restriction operator do the rest. Note that we DO have to worry about coarse-fine
  //       interpolation here (done in applyOp).

  LevelData<EBCellFAB>& resThisLevel = this->getZeroedScratch(a_residual);

  constexpr bool homogeneousPhysBC = true;
  constexpr bool homogeneousCFBC   = false;

  // We should average a_residual - L(correction, coarCorrection).
  this->applyOp(resThisLevel, a_correction, &a_coarseCorrection, homogeneousPhysBC, homogeneousCFBC);
  this->incr(resThisLevel, a_residual, -1.0);
  this->scale(resThisLevel, -1.0);

  // Restrict residual.
  m_restrictOp->restrictResidual(a_residualCoarse, resThisLevel, m_interval);
}

void
EBHelmholtzOp::AMRProlong(LevelData<EBCellFAB>& a_correction, const LevelData<EBCellFAB>& a_coarseCorrection)
{
  CH_TIME("EBHelmholtzOp::AMRProlong(LD<EBCellFAB>, LD<EBCellFAB>)");

  m_prolongOp->prolongResidual(a_correction, a_coarseCorrection, m_interval);
}

void
EBHelmholtzOp::AMRUpdateResidual(LevelData<EBCellFAB>&       a_residual,
                                 const LevelData<EBCellFAB>& a_correction,
                                 const LevelData<EBCellFAB>& a_coarseCorrection)
{
  CH_TIME("EBHelmholtzOp::AMRUpdateResidual(LD<EBCellFAB>, LD<EBCellFAB>, LD<EBCellFAB>)");

  constexpr bool homogeneousPhysBC = true;
  constexpr bool homogeneousCFBC   = false;

  LevelData<EBCellFAB>& lcorr = this->getZeroedScratch(a_correction);

  // lcorr = L(phi, phiCoar)
  this->applyOp(lcorr, a_correction, &a_coarseCorrection, homogeneousPhysBC, homogeneousCFBC);

  // a_residual = a_residual - L(phi)
  this->incr(a_residual, lcorr, -1.0);
}

void
EBHelmholtzOp::applyOp(LevelData<EBCellFAB>& a_Lphi, const LevelData<EBCellFAB>& a_phi, bool a_homogeneousPhysBC)
{
  CH_TIME("EBHelmholtzOp::applyOp(level, short)");

  this->applyOp(a_Lphi, a_phi, nullptr, a_homogeneousPhysBC, true);
}

void
EBHelmholtzOp::applyOp(LevelData<EBCellFAB>&             a_Lphi,
                       const LevelData<EBCellFAB>&       a_phi,
                       const LevelData<EBCellFAB>* const a_phiCoar,
                       const bool                        a_homogeneousPhysBC,
                       const bool                        a_homogeneousCFBC)
{
  CH_TIME("EBHelmholtzOp::applyOp(level, full)");

  // TLDR: We are computing L(phi) on a level, and there's possibly a coarser level here as well. If there is,
  //       we need to recompute the ghost cells.

  // Nasty cast, but there's no guarantee that a_phi came in with valid ghost cells. We could
  // do a local copy, but that can end up being expensive since this is called on every relaxation.
  auto& phi = (LevelData<EBCellFAB>&)a_phi;

  if (m_doExchange) {
    phi.exchange(m_exchangeCopier);
  }

  if (m_hasCoar && m_doInterpCF) {
    this->interpolateCF(phi, a_phiCoar, a_homogeneousCFBC);
  }

  // Apply operator in each kernel.
  const DisjointBoxLayout& dbl = a_Lphi.disjointBoxLayout();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    this->applyOp(a_Lphi[din],
                  phi[din],
                  (*m_Acoef)[din],
                  (*m_Bcoef)[din],
                  (*m_BcoefIrreg)[din],
                  dbl[din],
                  din,
                  a_homogeneousPhysBC);
  }
}

void
EBHelmholtzOp::applyOp(EBCellFAB&             a_Lphi,
                       EBCellFAB&             a_phi,
                       const EBCellFAB&       a_Acoef,
                       const EBFluxFAB&       a_Bcoef,
                       const BaseIVFAB<Real>& a_BcoefIrreg,
                       const Box&             a_cellBox,
                       const DataIndex&       a_dit,
                       const bool             a_homogeneousPhysBC) const noexcept
{
  CH_TIME("EBHelmholtzOp::applyOp(patch)");

  // TLDR: This is the kernel version of applyOp. It first applies the operator in the regular cells using the standard
  //       5/7 point stencil. Once those are done we apply the operator in the cut-cells.
  const EBISBox& ebisbox = m_eblg.getEBISL()[a_dit];

  if (!ebisbox.isAllCovered()) {
    this->applyOpRegular(a_Lphi, a_phi, a_Acoef, a_Bcoef, a_BcoefIrreg, a_cellBox, a_dit, a_homogeneousPhysBC);
    this->applyOpIrregular(a_Lphi,
                           a_phi,
                           a_Acoef,
                           a_Bcoef,
                           a_BcoefIrreg,
                           m_alphaDiagWeight[a_dit],
                           a_cellBox,
                           a_dit,
                           a_homogeneousPhysBC);
  }
}

void
EBHelmholtzOp::applyOpRegular(EBCellFAB&       a_Lphi,
                              EBCellFAB&       a_phi,
                              const EBCellFAB& a_Acoef,
                              const EBFluxFAB& a_Bcoef,
                              const BaseIVFAB<Real>& /*a_BcoefIrreg*/,
                              const Box&       a_cellBox,
                              const DataIndex& a_dit,
                              const bool       a_homogeneousPhysBC) const noexcept
{
  CH_TIMERS("EBHelmholtzOp::applyOpRegular");
  CH_TIMER("EBHelmholtzOp::applyOpRegular::domain_flux", t1);
  CH_TIMER("EBHelmholtzOp::applyOpRegular::kernel", t2);

  // clang-format off
  // TLDR: This is the regular kernel which computes L(phi) using the standard 5/7 point stencil. Since we want a simple kernel,
  //       we first fill the ghost cells on the domain boundary so that the flux through the boundary is consistent with the flux
  //       from the BC object.
  // clang-format on

  // Fill a_phi such that centered differences pushes in the domain flux.
  CH_START(t1);
  this->applyDomainFlux(a_phi, a_Bcoef, a_cellBox, a_dit, a_homogeneousPhysBC);
  CH_STOP(t1);

  FArrayBox&       Lphi = a_Lphi.getFArrayBox();
  const FArrayBox& phi  = a_phi.getFArrayBox();
  const FArrayBox& aco  = a_Acoef.getFArrayBox();
  const FArrayBox& bcoX = a_Bcoef[0].getFArrayBox();
  const FArrayBox& bcoY = a_Bcoef[1].getFArrayBox();
#if CH_SPACEDIM == 3
  const FArrayBox& bcoZ = a_Bcoef[2].getFArrayBox();
#endif

  // This is the C++ kernel. It adds the diagonal and the Laplacian part.
  const RealVect factor = m_beta / (m_dx * m_dx);

  // In an axisymmetric build an r-face's flux is weighted by r_f / r_c; the weights are one otherwise. See
  // Measure::faceWeight.
  auto kernel = [&](const IntVect& iv) -> void {
    const Real wHi = Measure::faceWeight(iv, 0, Side::Hi, m_dx, m_probLo);
    const Real wLo = Measure::faceWeight(iv, 0, Side::Lo, m_dx, m_probLo);

    Lphi(iv, m_comp) = m_alpha * aco(iv, m_comp) * phi(iv, m_comp) +
                       factor[0] *
                         (wHi * bcoX(iv + BASISV(0), m_comp) * (phi(iv + BASISV(0), m_comp) - phi(iv, m_comp)) -
                          wLo * bcoX(iv, m_comp) * (phi(iv, m_comp) - phi(iv - BASISV(0), m_comp))) +
                       factor[1] * (bcoY(iv + BASISV(1), m_comp) * (phi(iv + BASISV(1), m_comp) - phi(iv, m_comp)) -
                                    bcoY(iv, m_comp) * (phi(iv, m_comp) - phi(iv - BASISV(1), m_comp)))
#if CH_SPACEDIM == 3
                       + factor[2] * (bcoZ(iv + BASISV(2), m_comp) * (phi(iv + BASISV(2), m_comp) - phi(iv, m_comp)) -
                                      bcoZ(iv, m_comp) * (phi(iv, m_comp) - phi(iv - BASISV(2), m_comp)))
#endif
      ;
  };

  // Launch the kernel.
  CH_START(t2);
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_cellBox, kernel);
  CH_STOP(t2);
}

void
EBHelmholtzOp::applyDomainFlux(EBCellFAB&       a_phi,
                               const EBFluxFAB& a_Bcoef,
                               const Box&       a_cellBox,
                               const DataIndex& a_dit,
                               const bool       a_homogeneousPhysBC) const noexcept
{
  CH_TIME("EBHelmholtzOp::applyDomainFlux(EBCellFAB, Box, DataIndex, bool)");

  // clang-format off
  // TLDR: We compute the flux on the domain edges and store it in a cell-centered box. We then monkey with the ghost cells outside
  //       the domain so that centered differences on the edge cells inject said flux. This is a simple trick for enforcing the flux
  //       on the domain edges when we later compute the finite volume Laplacian.
  // clang-format on

  constexpr Real tol = 1.E-15;

  // The lo/hi domain-boundary boxes are precomputed in defineStencils (they depend only on the domain
  // and grid layout). Patches that touch no domain face have no boundary flux to apply, so skip them.
  const DomainBndryBoxes& dbb = m_domainBndryBoxes[a_dit];
  if (!dbb.touchesDomain) {
    return;
  }

  for (int dir = 0; dir < SpaceDim; dir++) {

    FArrayBox&       phiFAB = a_phi.getFArrayBox();
    const FArrayBox& bco    = a_Bcoef[dir].getFArrayBox();

    const Box& loBox = dbb.loBox[dir];
    const Box& hiBox = dbb.hiBox[dir];

    if (dbb.hasLo[dir] == 1) {

      // Fill the domain flux. This might look weird, and we are actually putting the flux in a cell-centered data
      // holder. By this, we implicitly understand that the flux that is stored in the box is the flux that comes in
      // through the lo side in the coordinate direction we are looking.
      FArrayBox faceFlux(loBox, m_nComp);
      m_domainBc->getFaceFlux(faceFlux, phiFAB, bco, dir, Side::Lo, a_dit, a_homogeneousPhysBC);

      // The EBArith loBox is cell-centered interior box abutting the domain side. We want the box immediately outside
      // the domain.
      Box ghostBox = loBox;
      ghostBox.shift(dir, -1);

      // This kernel might look weird, but we have designed our BC classes in such a weird way -- they fill boundary
      // fluxes but the fluxes are stored in a cell-centered box abutting the domain. So, this is just like a "regular"
      // kernel, with the exception of that pesky flux which physically lives on the face but is computationally stored
      // on the cell. Not auto-vectorizable: the div-by-zero guard (scaledFlux = faceFlux/B only where |B| > tol) keeps
      // a branch -- GCC will not speculate the division into masked-out vector lanes. This is a thin domain-boundary
      // ghost slab, so the cost is small.
      auto kernel = [&](const IntVect& iv) -> void {
        const Real& B = bco(iv + BASISV(dir), m_comp);

        Real scaledFlux;
        if (std::abs(B) > tol) {
          scaledFlux = faceFlux(iv + BASISV(dir), m_comp) / B;
        }
        else {
          scaledFlux = 0.0;
        }
        phiFAB(iv, m_comp) = phiFAB(iv + BASISV(dir), m_comp) - scaledFlux * m_dx[dir];
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(ghostBox, kernel);
    }

    if (dbb.hasHi[dir] == 1) {
      // Fill the domain flux. This might look weird, and we are actually putting the flux in a cell-centered data
      // holder. By this, we implicitly understand that the flux that is stored in the box is the flux that comes in
      // through the hi side in the coordinate direction we are looking.
      FArrayBox faceFlux(hiBox, m_nComp);
      m_domainBc->getFaceFlux(faceFlux, phiFAB, bco, dir, Side::Hi, a_dit, a_homogeneousPhysBC);

      // The EBArith hiBox is cell-centered interior box abutting the domain side. We want the box immediately outside
      // the domain.
      Box ghostBox = hiBox;
      ghostBox.shift(dir, 1);

      // This kernel might look weird, but we have designed our BC classes in such a weird way -- they fill boundary
      // fluxes but the fluxes are stored in a cell-centered box abutting the domain. So, this is just like a "regular"
      // kernel, with the exception of that pesky flux which physically lives on the face but is computationally stored
      // on the cell. Not auto-vectorizable: the div-by-zero guard keeps a branch (see the Lo-side note above).
      auto kernel = [&](const IntVect& iv) -> void {
        const Real& B = bco(iv - BASISV(dir), m_comp);

        Real scaledFlux;
        if (std::abs(B) > tol) {
          scaledFlux = faceFlux(iv - BASISV(dir), m_comp) / B;
        }
        else {
          scaledFlux = 0.0;
        }
        phiFAB(iv, m_comp) = phiFAB(iv - BASISV(dir), m_comp) + scaledFlux * m_dx[dir];
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(ghostBox, kernel);
    }
  }
}

void
EBHelmholtzOp::fillDomainFlux(EBFluxFAB&       a_flux,
                              const EBCellFAB& a_phi,
                              const Box& /*a_cellBox*/,
                              const DataIndex& a_dit,
                              const bool       a_homogeneousPhysBC)
{
  CH_TIME("EBHelmholtzOp::fillDomainFlux(EBFluxFAB, EBCellFAB, Box, DataIndex, bool)");

  // clang-format off
  // TLDR: We compute the flux on the domain edges and store it in a cell-centered box. We then monkey with the ghost cells outside
  //       the domain so that centered differences on the edge cells inject said flux. This is a simple trick for enforcing the flux
  //       on the domain edges when we later compute the finite volume Laplacian.
  // clang-format on

  // The lo/hi domain-boundary boxes are precomputed in defineStencils (they depend only on the domain
  // and grid layout). Patches that touch no domain face have no boundary flux to fill, so skip them.
  const DomainBndryBoxes& dbb = m_domainBndryBoxes[a_dit];
  if (!dbb.touchesDomain) {
    return;
  }

  for (int dir = 0; dir < SpaceDim; dir++) {

    BaseFab<Real>&       fluxReg = a_flux[dir].getSingleValuedFAB();
    const BaseFab<Real>& phiReg  = a_phi.getSingleValuedFAB();
    const BaseFab<Real>& bco     = (*m_Bcoef)[a_dit][dir].getSingleValuedFAB();

    const Box& loBox = dbb.loBox[dir];
    const Box& hiBox = dbb.hiBox[dir];

    if (dbb.hasLo[dir] == 1) {

      // Fill the domain flux. This might look weird because we are putting the flux in a cell-centered box. By this, we
      // implicitly understand that the flux that is stored in the box is the flux that comes in through the lo side in
      // the coordinate direction we are looking.
      FArrayBox faceFlux(loBox, m_nComp);
      m_domainBc->getFaceFlux(faceFlux, phiReg, bco, dir, Side::Lo, a_dit, a_homogeneousPhysBC);

      // Copy flux over to the input data holder and multiply by beta.
      auto kernel = [&](const IntVect& iv) -> void {
        fluxReg(iv, m_comp) = m_beta * faceFlux(iv, m_comp);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(loBox, kernel);
    }

    if (dbb.hasHi[dir] == 1) {
      // Fill the domain flux. This might look weird because we are putting the flux in a cell-centered box. By this, we
      // implicitly understand that the flux that is stored in the box is the flux that comes in through the lo side in
      // the coordinate direction we are looking.
      FArrayBox faceFlux(hiBox, m_nComp);
      m_domainBc->getFaceFlux(faceFlux, phiReg, bco, dir, Side::Hi, a_dit, a_homogeneousPhysBC);

      // Copy flux over to the input data holder and multiply by beta.
      auto kernel = [&](const IntVect& iv) -> void {
        fluxReg(iv + BASISV(dir), m_comp) = m_beta * faceFlux(iv, m_comp);
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(hiBox, kernel);
    }
  }
}

void
EBHelmholtzOp::applyOpIrregular(EBCellFAB&       a_Lphi,
                                const EBCellFAB& a_phi,
                                const EBCellFAB& /*a_Acoef*/,
                                const EBFluxFAB&       a_Bcoef,
                                const BaseIVFAB<Real>& a_BcoefIrreg,
                                const BaseIVFAB<Real>& a_alphaDiagWeight,
                                const Box& /*a_cellBox*/,
                                const DataIndex& a_dit,
                                const bool       a_homogeneousPhysBC) const noexcept
{
  CH_TIMERS("EBHelmholtzOp::applyOpIrregular");
  CH_TIMER("AggStencil", t1);
  CH_TIMER("EB flux", t2);
  CH_TIMER("Boundary flux", t3);

  // This routine computes L(phi) in a grid patch. This includes the cut-cell itself. Note that such cells can include
  // cells that have both an EB face and a domain face. This routine handles both.

  // Apply the operator in all cells where we needed an explicit stencil. Note that the operator stencils do NOT include
  // stencils for fluxes through the domain faces. That is handled below.
#if 0 // Original code that does not use AggStencil. Leaving this in place for backwards compatibility and debugging, in
      // case this should ever break.
  VoFIterator& vofit = m_vofIterStenc[a_dit];
  for (vofit.reset(); vofit.ok(); ++vofit) {
    const VolIndex& vof = vofit();

    // Finite volume stencil representation of Int[B*grad(phi)]dA
    const VoFStencil& stenc = m_relaxStencils[a_dit](vof, m_comp);

    // kappa * alpha * aco (m_alphaDiagWeight holds kappa* aco)
    const Real& alphaDiag = m_alpha * a_alphaDiagWeight(vof, m_comp);

    a_Lphi(vof, m_comp) = alphaDiag * a_phi(vof, m_comp);

    // Add the term corresponding to kappa*div(b*grad(phi)), excluding contributions from domain faces.
    for (int i = 0; i < stenc.size(); i++) {
      const VolIndex& ivof    = stenc.vof(i);
      const Real&     iweight = stenc.weight(i);

      a_Lphi(vof, m_comp) += m_beta * iweight * a_phi(ivof, m_comp); // Note that bco is a part of the stencil weight.
    }
  }
  m_ebBc->applyEBFlux(m_vofIterIrreg[a_dit], a_Lphi, a_phi, a_BcoefIrreg, a_dit, m_beta, a_homogeneousPhysBC);
#else // New code that uses AggStencil.
  CH_START(t1);
  constexpr bool incrementOnly = false;

  m_aggRelaxStencil[a_dit]->apply(a_Lphi, a_phi, a_alphaDiagWeight, m_alpha, m_beta, m_comp, incrementOnly);
  CH_STOP(t1);
  CH_START(t2);
  m_ebBc->applyEBFlux(m_vofIterIrreg[a_dit], a_Lphi, a_phi, a_BcoefIrreg, a_dit, m_beta, a_homogeneousPhysBC);
  CH_STOP(t2);
#endif

  // Do irregular faces on domain sides. This was not included in the stencils above. m_domainBc should give the
  // centroid-centered flux so we don't do interpolations here.
  CH_START(t3);
  for (int dir = 0; dir < SpaceDim; dir++) {

    // Iterators for high and low sides.
    VoFIterator& vofitLo = m_vofIterDomLo[dir][a_dit];
    VoFIterator& vofitHi = m_vofIterDomHi[dir][a_dit];

    const EBFaceFAB& Bcoef = a_Bcoef[dir];

    // Kernels for high and low sides.
    auto kernelLo = [&](const VolIndex& vof) -> void {
      const Real flux   = m_domainBc->getFaceFlux(vof, a_phi, Bcoef, dir, Side::Lo, a_dit, a_homogeneousPhysBC);
      const Real weight = Measure::faceWeight(vof.gridIndex(), dir, Side::Lo, m_dx, m_probLo);

      a_Lphi(vof, m_comp) -= flux * m_beta / m_dx[dir] * weight;
    };

    auto kernelHi = [&](const VolIndex& vof) -> void {
      const Real flux   = m_domainBc->getFaceFlux(vof, a_phi, Bcoef, dir, Side::Hi, a_dit, a_homogeneousPhysBC);
      const Real weight = Measure::faceWeight(vof.gridIndex(), dir, Side::Hi, m_dx, m_probLo);

      a_Lphi(vof, m_comp) += flux * m_beta / m_dx[dir] * weight;
    };

    // Execute kernels on lo and hi side
    BoxLoops::loop(vofitLo, kernelLo);
    BoxLoops::loop(vofitHi, kernelHi);
  }
  CH_STOP(t3);
}

void
EBHelmholtzOp::diagonalScale(LevelData<EBCellFAB>& a_rhs, bool a_kappaWeighted)
{
  CH_TIME("EBHelmholtzOp::diagonalScale(LD<EBCellFAB>, bool)");

  // Scale by volume fraction if asked.
  if (a_kappaWeighted) {
    DataOps::kappaScale(a_rhs, m_vofIterIrreg);
  }

  // Scale by a-coefficient and alpha, too.
  const DataIterator& dit  = a_rhs.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_rhs[din] *= (*m_Acoef)[din];
  }
}

void
EBHelmholtzOp::divideByIdentityCoef(LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::divideByIdentityCoef(LD<EBCellFAB>)");

  const DataIterator& dit  = a_rhs.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_rhs[din] /= (*m_Acoef)[din];
  }
}

void
EBHelmholtzOp::applyOpNoBoundary(LevelData<EBCellFAB>& a_Lphi, const LevelData<EBCellFAB>& a_phi)
{
  CH_TIME("EBHelmholtzOp::applyOpNoBoundary(LD<EBCellFAB>, LD<EBCellFAB>)");

  m_doInterpCF = false;
  this->applyOp(a_Lphi, a_phi, true);
  m_doInterpCF = true;
}

void
EBHelmholtzOp::fillGrad(const LevelData<EBCellFAB>& /*a_phi*/)
{
  CH_TIME("EBHelmholtzOp::fillGrad(LD<EBCellFAB>, LD)");

  MayDay::Warning("EBHelmholtzOp::fillGrad - not implemented (yet)");
}

void
EBHelmholtzOp::getFlux(EBFluxFAB& /*a_flux*/,
                       const LevelData<EBCellFAB>& /*a_data*/,
                       const Box& /*a_grid*/,
                       const DataIndex& /*a_dit*/,
                       Real /*a_scale*/)
{
  CH_TIME("EBHelmholtzOp::getFlux(EBFluxFAB, LD<EBCellFAB>, Box, DataIndex, Real)");

  MayDay::Warning("EBHelmholtzOp::getFlux - not implemented (yet)");
}

void
EBHelmholtzOp::homogeneousCFInterp(LevelData<EBCellFAB>& a_phi)
{
  CH_TIME("EBHelmholtzOp::homogeneousCFInterp(LD<EBCellFAB>)");

  // This routine interpolates ghost cells in a_phi, assuming that the coarse-level data is zero.

  if (m_hasCoar) {
    m_interpolator->coarseFineInterpH(a_phi, m_interval);
  }
}

void
EBHelmholtzOp::inhomogeneousCFInterp(LevelData<EBCellFAB>& a_phiFine, const LevelData<EBCellFAB>& a_phiCoar)
{
  CH_TIME("EBHelmholtzOp::inhomogeneousCFInterp(LD<EBCellFAB>, LD<EBCellFAB>)");

  // This routine interpolates ghost cells in a_phi. Responsibility for this is passed to the input interpolator.

  if (m_hasCoar && m_doInterpCF) {
    m_interpolator->coarseFineInterp(a_phiFine, a_phiCoar, m_interval);
  }
}

void
EBHelmholtzOp::interpolateCF(LevelData<EBCellFAB>&       a_phiFine,
                             const LevelData<EBCellFAB>* a_phiCoar,
                             const bool                  a_homogeneousCFBC)
{
  CH_TIME("EBHelmholtzOp::interpolateCF(LD<EBCellFAB>, LD<EBCellFAB>, bool)");

  // This routine is just a wrapper for the two types of ghost cell interpolation. If a_phiCoar is nullptr then we are
  // always doing homogeneous interpolation. The flag a_homogeneousCFBC should specify this.

  if (m_hasCoar) {
    if (a_homogeneousCFBC) {
      this->homogeneousCFInterp(a_phiFine);
    }
    else {

      // I will call this an error because the user has probably unintentionally called for inhomogeneous interpolation
      // when he/she meant homogeneous interpolation.
      if (a_phiCoar == nullptr) {
        MayDay::Error("EBHelmholtzOp::interpolateCF -- calling inhomogeneousCFInterp with nullptr coarse is an error.");
      }

      this->inhomogeneousCFInterp(a_phiFine, *a_phiCoar);
    }
  }
}

void
EBHelmholtzOp::relax(LevelData<EBCellFAB>& a_correction, const LevelData<EBCellFAB>& a_residual, int a_iterations)
{
  CH_TIME("EBHelmholtzOp::relax(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // This function performs relaxation steps on the correction. User can switch between different kernels.

  switch (m_smoother) {
  case Smoother::NoRelax: {
    break;
  }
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
    MayDay::Error("EBHelmholtzOp::relax - bogus relaxation method requested");

    break;
  }
  }
}

void
EBHelmholtzOp::relaxPointJacobi(LevelData<EBCellFAB>&       a_correction,
                                const LevelData<EBCellFAB>& a_residual,
                                const int                   a_iterations)
{
  CH_TIME("EBHelmholtzOp::relaxPointJacobi(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // clang-format off
  // TLDR: This function performs point Jacobi relaxation in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)|. Here, diag(L) is captured
  //       in m_relCoef. For performance integration with MFHelmholtzOp this routine passed that routine to a separate kernel call.
  // clang-format on

  LevelData<EBCellFAB>& Lcorr = this->getZeroedScratch(a_residual);

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  for (int iter = 0; iter < a_iterations; iter++) {
    if (m_doExchange) {
      a_correction.exchange(m_exchangeCopier);
    }

    this->homogeneousCFInterp(a_correction);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      this->pointJacobiKernel(Lcorr[din],
                              a_correction[din],
                              a_residual[din],
                              (*m_Acoef)[din],
                              (*m_Bcoef)[din],
                              (*m_BcoefIrreg)[din],
                              dbl[din],
                              din);
    }
  }
}

void
EBHelmholtzOp::pointJacobiKernel(EBCellFAB&             a_Lcorr,
                                 EBCellFAB&             a_correction,
                                 const EBCellFAB&       a_residual,
                                 const EBCellFAB&       a_Acoef,
                                 const EBFluxFAB&       a_Bcoef,
                                 const BaseIVFAB<Real>& a_BcoefIrreg,
                                 const Box&             a_cellBox,
                                 const DataIndex&       a_dit) const noexcept
{
  CH_TIME("EBHelmholtzOp::pointJacobiKernel(EBCellFAB, EBCellFAB, EBCellFAB, Box, DataIndex)");

  // TLDR: This just computes correction = correction - (res - L(phi))/diag(L). Note that we use under-relaxation (with
  // a factor of 0.5) for stability.

  const EBISBox& ebisbox = m_eblg.getEBISL()[a_dit];

  if (!ebisbox.isAllCovered()) {
    this->applyOp(a_Lcorr, a_correction, a_Acoef, a_Bcoef, a_BcoefIrreg, a_cellBox, a_dit, true);

    a_Lcorr -= a_residual;
    a_Lcorr *= m_relCoef[a_dit];
    a_correction -= a_Lcorr;
  }
}

void
EBHelmholtzOp::chebyshevKernel(EBCellFAB&             a_Lcorr,
                               EBCellFAB&             a_corr,
                               const EBCellFAB&       a_resid,
                               const EBCellFAB&       a_Acoef,
                               const EBFluxFAB&       a_Bcoef,
                               const BaseIVFAB<Real>& a_BcoefIrreg,
                               const Box&             a_cellBox,
                               const DataIndex&       a_dit,
                               const Real             a_omega) const noexcept
{
  CH_TIME("EBHelmholtzOp::chebyshevKernel");

  const EBISBox& ebisbox = m_eblg.getEBISL()[a_dit];

  if (!ebisbox.isAllCovered()) {
    this->applyOp(a_Lcorr, a_corr, a_Acoef, a_Bcoef, a_BcoefIrreg, a_cellBox, a_dit, true);

    a_Lcorr -= a_resid;
    a_Lcorr *= m_relCoef[a_dit];
    a_Lcorr *= a_omega;
    a_corr -= a_Lcorr;
  }
}

void
EBHelmholtzOp::relaxChebyshev(LevelData<EBCellFAB>&       a_correction,
                              const LevelData<EBCellFAB>& a_residual,
                              const int                   a_iterations)
{
  CH_TIME("EBHelmholtzOp::relaxChebyshev(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // Chebyshev-Richardson polynomial smoother. Each outer iteration applies m_chebyOrder
  // steps with step sizes omega_i chosen as the reciprocal Chebyshev nodes on
  // [m_spectralRadius/m_chebyEigRatio, m_spectralRadius].
  // The spectral radius is the Gershgorin upper bound on rho(D^{-1}A).

  const Real lambdaMax = this->getSpectralRadius();
  const Real lambdaMin = lambdaMax / m_chebyEigRatio;
  const Real theta     = 0.5 * (lambdaMax + lambdaMin);
  const Real delta     = 0.5 * (lambdaMax - lambdaMin);

  // Precompute Chebyshev step sizes: omega_i = 1 / (theta - delta*cos((2i+1)*pi/(2k))).
  std::vector<Real> omega(m_chebyOrder);

  for (int i = 0; i < m_chebyOrder; i++) {
    const Real sigma = theta - delta * std::cos((2 * i + 1) * M_PI / (2 * m_chebyOrder));
    omega[i]         = 1.0 / sigma;
  }

  LevelData<EBCellFAB>& Lcorr = this->getZeroedScratch(a_residual);

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  for (int iter = 0; iter < a_iterations; iter++) {
    for (int i = 0; i < m_chebyOrder; i++) {
      if (m_doExchange) {
        a_correction.exchange(m_exchangeCopier);
      }

      this->homogeneousCFInterp(a_correction);

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        this->chebyshevKernel(Lcorr[din],
                              a_correction[din],
                              a_residual[din],
                              (*m_Acoef)[din],
                              (*m_Bcoef)[din],
                              (*m_BcoefIrreg)[din],
                              dbl[din],
                              din,
                              omega[i]);
      }
    }
  }
}

void
EBHelmholtzOp::relaxGSRedBlack(LevelData<EBCellFAB>&       a_correction,
                               const LevelData<EBCellFAB>& a_residual,
                               const int                   a_iterations)
{
  CH_TIME("EBHelmholtzOp::relaxGSRedBlack(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // clang-format off
  // TLDR: This function performs red-black Gauss-Seidel relaxation. As always, this occurs in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| but
  //       for a red-black update pattern:
  //
  //       For performance integration with MFHelmholtzOp this routine passed that routine to a separate kernel call.
  // clang-format on

  LevelData<EBCellFAB>& Lcorr = this->getZeroedScratch(a_residual);

  const DisjointBoxLayout& dbl = m_eblg.getDBL();
  const DataIterator&      dit = dbl.dataIterator();

  for (int iter = 0; iter < a_iterations; iter++) {

    // First do "red" cells, then "black" cells. Note that ghost cell interpolation and exchanges are required between
    // the colors.
    for (int redBlack = 0; redBlack <= 1; redBlack++) {
      if (m_doExchange) {
        a_correction.exchange(m_exchangeCopier);
      }

      this->homogeneousCFInterp(a_correction);

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        this->gauSaiRedBlackKernel(Lcorr[din],
                                   a_correction[din],
                                   a_residual[din],
                                   (*m_Acoef)[din],
                                   (*m_Bcoef)[din],
                                   (*m_BcoefIrreg)[din],
                                   dbl[din],
                                   din,
                                   redBlack);
      }
    }
  }
}

void
EBHelmholtzOp::relaxRestrictedAdditiveSchwarz(LevelData<EBCellFAB>&       a_correction,
                                              const LevelData<EBCellFAB>& a_residual,
                                              const int                   a_iterations)
{
  CH_TIME("EBHelmholtzOp::relaxRestrictedAdditiveSchwarz(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // TLDR: Restricted additive Schwarz (block) smoother. The blocks are the disjoint patches, each solved inexactly
  //       with m_rasInnerSweeps frozen-ghost red-black sweeps. Ghost cells are filled ONCE per outer iteration and
  //       all patches use the same frozen data (block Jacobi across patches). The update is automatically restricted
  //       to the valid region. Amortising the halo exchange over the inner sweeps is what makes this cheaper per
  //       multigrid cycle than point relaxation.

  LevelData<EBCellFAB>& Lcorr = this->getZeroedScratch(a_residual);

  const DisjointBoxLayout& dbl  = m_eblg.getDBL();
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  for (int iter = 0; iter < a_iterations; iter++) {

    // Fill ghost cells once per outer iteration -- they are then frozen during the inner block sweeps.
    if (m_doExchange) {
      a_correction.exchange(m_exchangeCopier);
    }
    this->homogeneousCFInterp(a_correction);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // Inexact local solve: m_rasInnerSweeps red-black sweeps with frozen ghosts.
      for (int sweep = 0; sweep < m_rasInnerSweeps; sweep++) {
        for (int redBlack = 0; redBlack <= 1; redBlack++) {
          this->gauSaiRedBlackKernel(Lcorr[din],
                                     a_correction[din],
                                     a_residual[din],
                                     (*m_Acoef)[din],
                                     (*m_Bcoef)[din],
                                     (*m_BcoefIrreg)[din],
                                     dbl[din],
                                     din,
                                     redBlack);
        }
      }
    }
  }
}

void
EBHelmholtzOp::gauSaiRedBlackKernel(EBCellFAB&             a_Lcorr,
                                    EBCellFAB&             a_corr,
                                    const EBCellFAB&       a_resid,
                                    const EBCellFAB&       a_Acoef,
                                    const EBFluxFAB&       a_Bcoef,
                                    const BaseIVFAB<Real>& a_BcoefIrreg,
                                    const Box&             a_cellBox,
                                    const DataIndex&       a_dit,
                                    const int&             a_redBlack) const noexcept
{
  CH_TIMERS("EBHelmholtzOp::gauSaiRedBlackKernel");
  CH_TIMER("EBHelmholtzOp::regular_cells", t1);
  CH_TIMER("EBHelmholtzOp::irregular_cells", t2);

  // This is the kernel for computing phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| with a red-black pattern. Here, "red"
  // cells are encoded by a_redBlack=0.

  const EBISBox&   ebisbox = m_eblg.getEBISL()[a_dit];
  const EBCellFAB& relCoef = m_relCoef[a_dit];

  if (!ebisbox.isAllCovered()) {
    this->applyOp(a_Lcorr, a_corr, a_Acoef, a_Bcoef, a_BcoefIrreg, a_cellBox, a_dit, true);

    BaseFab<Real>&       phiReg  = a_corr.getSingleValuedFAB();
    const BaseFab<Real>& LphiReg = a_Lcorr.getSingleValuedFAB();
    const BaseFab<Real>& rhsReg  = a_resid.getSingleValuedFAB();
    const BaseFab<Real>& relReg  = relCoef.getSingleValuedFAB();

    // Regular cells: per-row i-start offset eliminates the red/black branch so the inner
    // i-loop is branch-free and auto-vectorizes (stride-2 AVX2 with load-permute-store).
    CH_START(t1);
    {
      const int* lo = a_cellBox.loVect();
      const int* hi = a_cellBox.hiVect();
#if CH_SPACEDIM == 3
      for (int k = lo[2]; k <= hi[2]; ++k) {
#endif
        for (int j = lo[1]; j <= hi[1]; ++j) {
          const int i_start = lo[0] + ((D_TERM(lo[0], +j, +k) + a_redBlack) & 1);
          CD_PRAGMA_SIMD
          for (int i = i_start; i <= hi[0]; i += 2) {
            const IntVect iv = IntVect(D_DECL(i, j, k));
            phiReg(iv, m_comp) += relReg(iv, m_comp) * (rhsReg(iv, m_comp) - LphiReg(iv, m_comp));
          }
        }
#if CH_SPACEDIM == 3
      }
#endif
    }
    CH_STOP(t1);

    // Irregular red-black kernel -- multi-valued cells only; singly-cut cells are covered above.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect& iv = vof.gridIndex();

      const bool doThisCell = std::abs((iv.sum() + a_redBlack) % 2) == 0;

      if (doThisCell) {
        a_corr(vof, m_comp) += relCoef(vof, m_comp) * (a_resid(vof, m_comp) - a_Lcorr(vof, m_comp));
      }
    };

    CH_START(t2);
    BoxLoops::loop(m_vofIterMulti[a_dit], irregularKernel);
    CH_STOP(t2);
  }
}

void
EBHelmholtzOp::relaxGSMultiColor(LevelData<EBCellFAB>&       a_correction,
                                 const LevelData<EBCellFAB>& a_residual,
                                 const int                   a_iterations)
{
  CH_TIME("EBHelmholtzOp::relaxGSMultiColor(LD<EBCellFAB>, LD<EBCellFAB>, int)");

  // clang-format off
  // TLDR: This function performs multi-colored Gauss-Seidel relaxation. As always, this occurs in the form phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| but
  //       using more colors than just red-black. The update pattern here cycles through quadrants/octants in 2D/3D. This is just like red-black except that
  //       we have four/eight colors in 2D/3D.
  //
  //       For performance integration with MFHelmholtzOp this routine passed that routine to a separate kernel call.
  // clang-format on

  LevelData<EBCellFAB>& Lcorr = this->getZeroedScratch(a_residual);

  const DisjointBoxLayout& dbl = m_eblg.getDBL();
  const DataIterator&      dit = dbl.dataIterator();

  for (int iter = 0; iter < a_iterations; iter++) {
    for (int icolor = 0; icolor < m_colors.size(); icolor++) {
      if (m_doExchange) {
        a_correction.exchange(m_exchangeCopier);
      }

      this->homogeneousCFInterp(a_correction);

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        this->gauSaiMultiColorKernel(Lcorr[din],
                                     a_correction[din],
                                     a_residual[din],
                                     (*m_Acoef)[din],
                                     (*m_Bcoef)[din],
                                     (*m_BcoefIrreg)[din],
                                     dbl[din],
                                     din,
                                     m_colors[icolor]);
      }
    }
  }
}

void
EBHelmholtzOp::gauSaiMultiColorKernel(EBCellFAB&             a_Lcorr,
                                      EBCellFAB&             a_corr,
                                      const EBCellFAB&       a_resid,
                                      const EBCellFAB&       a_Acoef,
                                      const EBFluxFAB&       a_Bcoef,
                                      const BaseIVFAB<Real>& a_BcoefIrreg,
                                      const Box&             a_cellBox,
                                      const DataIndex&       a_dit,
                                      const IntVect&         a_color) const noexcept
{
  CH_TIME("EBHelmholtzOp::gauSaiMultiColorKernel(EBCellFAB, EBCellFAB, EBCellFAB, Box, DataIndex, int)");

  // This is the kernel for computing phi^(k+1) = phi^k - (res - L(phi))/|diag(L)| with a "multi-colored" pattern. As
  // with red-black, we follow a pattern, but the pattern in this case uses more "colors".

  const EBISBox&   ebisbox = m_eblg.getEBISL()[a_dit];
  const EBCellFAB& relCoef = m_relCoef[a_dit];

  if (!ebisbox.isAllCovered()) {
    this->applyOp(a_Lcorr, a_corr, a_Acoef, a_Bcoef, a_BcoefIrreg, a_cellBox, a_dit, true);

    BaseFab<Real>&       phiReg  = a_corr.getSingleValuedFAB();
    const BaseFab<Real>& LphiReg = a_Lcorr.getSingleValuedFAB();
    const BaseFab<Real>& rhsReg  = a_resid.getSingleValuedFAB();
    const BaseFab<Real>& relReg  = relCoef.getSingleValuedFAB();

    // Regular cells (well, plus whatever is not multi-valued)
    IntVect loIV = a_cellBox.smallEnd();
    IntVect hiIV = a_cellBox.bigEnd();
    for (int dir = 0; dir < SpaceDim; dir++) {
      if (loIV[dir] % 2 != a_color[dir]) {
        loIV[dir]++;
      }
    }

    if (loIV <= hiIV) {
      const Box colorBox(loIV, hiIV);

      // Regular kernel. This is just the point Jacobi -- the magic happens in the striding below.
      auto regularKernel = [&](const IntVect& iv) -> void {
        phiReg(iv, m_comp) += relReg(iv, m_comp) * (rhsReg(iv, m_comp) - LphiReg(iv, m_comp));
      };

      // Irregular kernel Does the same as above -- a stride of two.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect& iv = vof.gridIndex();

        // Do stride check.
        bool doThisCell = true;
        for (int dir = 0; dir < SpaceDim; dir++) {
          if (iv[dir] % 2 != a_color[dir]) {
            doThisCell = false;
          }
        }

        if (doThisCell) {
          a_corr(vof, m_comp) += relCoef(vof, m_comp) * (a_resid(vof, m_comp) - a_Lcorr(vof, m_comp));
        }
      };

      // Launch the kernels.
      BoxLoops::loop<D_DECL(2, 2, 2)>(colorBox, regularKernel);
      BoxLoops::loop(m_vofIterMulti[a_dit], irregularKernel);
    }
  }
}

void
EBHelmholtzOp::computeDiagWeight()
{
  CH_TIME("EBHelmholtzOp::computeDiagWeight()");

  // TLDR: Compute the diagonal term in the kappa-weighted operator. We put the result into m_alphaDiagWeight = kappa *
  // A;
  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const EBISBox&   ebisbox = ebisl[din];

    VoFIterator& vofit = m_vofIterStenc[din];

    auto alphaKernel = [&](const VolIndex& vof) -> void {
      const Real volFrac = m_eblg.getEBISL()[din].volFrac(vof);
      const Real Aco     = (*m_Acoef)[din](vof, m_comp);

      m_alphaDiagWeight[din](vof, m_comp) = volFrac * Aco;
    };

    // Compute relaxation factor. Adjust the weight with domain boundary faces.
    auto betaKernel = [&](const VolIndex& vof) -> void {
      const IntVect iv = vof.gridIndex();

      VoFStencil curStencil = m_relaxStencils[din](vof, m_comp);

      Real betaWeight = EBArith::getDiagWeight(curStencil, vof);
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          const Box sidebox = m_sideBox.at(std::make_pair(dir, sit()));

          if (sidebox.contains(iv)) {
            const Real bcWeight = m_domainBc->getDiagWeight(dir, sit());

            Real              weightedAreaFrac = 0.0;
            Vector<FaceIndex> faces            = ebisbox.getFaces(vof, dir, sit());
            for (auto& f : faces.stdVector()) {
              weightedAreaFrac += ebisbox.areaFrac(f) * (*m_Bcoef)[din][dir](f, m_comp) / (m_dx[dir] * m_dx[dir]) *
                                  Measure::faceWeight(iv, dir, sit(), m_dx, m_probLo);
            }
            betaWeight += -bcWeight * weightedAreaFrac;
          }
        }
      }

      m_betaDiagWeight[din](vof, m_comp) = betaWeight;
    };

    BoxLoops::loop(vofit, alphaKernel);
    BoxLoops::loop(vofit, betaKernel);
  }
}

void
EBHelmholtzOp::computeRelaxationCoefficient()
{
  CH_TIME("EBHelmholtzOp::computeRelaxationCoefficient()");

  // clang-format off
  // TLDR: Compute the relaxation coefficient in the operator. This is just the inverted diagonal of kappa*L(phi). It is inverted
  //       for performance reasons (because we divide by the diagonal in the relaxation steps).
  // clang-format on

  const DisjointBoxLayout& dbl = m_eblg.getDBL();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box cellBox = m_eblg.getDBL()[din];

    // Add the diagonal term alpha * A
    m_relCoef[din].setVal(0.0);
    m_relCoef[din] += (*m_Acoef)[din];
    m_relCoef[din] *= m_alpha;

    // Add in the diagonal term for the variable-coefficient Laplacian
    BaseFab<Real>& regRel = m_relCoef[din].getSingleValuedFAB();
    for (int dir = 0; dir < SpaceDim; dir++) {

      // Regular kernel for adding -beta*(bcoef(loFace) + bcoef(hiFace))/dx^2 to the relaxation term.
      BaseFab<Real>& regBcoDir = (*m_Bcoef)[din][dir].getSingleValuedFAB();

      const Real    factor = m_beta / (m_dx[dir] * m_dx[dir]);
      const IntVect shift  = BASISV(dir); // Hoisted so the offset is loop-invariant (a runtime
                                          // BASISV(dir) inside the kernel blocks vectorization).
      auto regularKernel = [&](const IntVect& iv) -> void {
        const Real wHi = Measure::faceWeight(iv, dir, Side::Hi, m_dx, m_probLo);
        const Real wLo = Measure::faceWeight(iv, dir, Side::Lo, m_dx, m_probLo);

        regRel(iv, m_comp) -= factor * (wHi * regBcoDir(iv + shift, m_comp) + wLo * regBcoDir(iv, m_comp));
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    }

    // At this point we have computed kappa*diag(L), but we need to invert it.
    auto inversionKernel = [&](const IntVect& iv) -> void {
      regRel(iv, m_comp) = m_relaxFactor / regRel(iv, m_comp);
    };
    BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, inversionKernel);

    // Do the same for the irregular cells
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      // m_alphaDiagWeight holds kappa * A
      const Real alphaWeight = m_alpha * m_alphaDiagWeight[din](vof, m_comp);

      // m_betaWeight holds the diagonal part of V^-1 * sum_faces(b*grad(phi)*dA_f) in the cut-cells. This includes
      // the face fractions and the b-coefficient.
      const Real betaWeight = m_beta * m_betaDiagWeight[din](vof, m_comp);

      m_relCoef[din](vof, m_comp) = 1.0 / (alphaWeight + betaWeight);
    };

    BoxLoops::loop(m_vofIterStenc[din], irregularKernel);
  }
}

void
EBHelmholtzOp::computeSpectralRadius()
{
  CH_TIME("EBHelmholtzOp::computeSpectralRadius()");

  // Gershgorin bound on rho(D^{-1}A) for cell i:
  //   rho_i = 1 + sum_{j!=i}|A_{ij}| / A_{ii}
  //         = 2 - alpha * A_i / diag_i
  //         = 2 - alpha * A_i * relCoef_i
  // This equals 2 for pure Laplacian (alpha=0) and < 2 for Helmholtz (alpha>0).
  // For irregular cells, alphaDiagWeight = kappa*A already accounts for the volume fraction.

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  Real localMax = 0.0;

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime) reduction(max : localMax)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const EBISBox&   ebisbox = ebisl[din];
    const Box&       cellBox = dbl[din];

    const BaseFab<Real>& Aco = (*m_Acoef)[din].getSingleValuedFAB();
    const BaseFab<Real>& rel = m_relCoef[din].getSingleValuedFAB();

    // Regular cells: rho_i = 2 - alpha * Acoef_i * relCoef_i
    auto regularKernel = [&](const IntVect& iv) {
      if (ebisbox.isRegular(iv)) {
        localMax = std::max(localMax, 2.0 - m_alpha * Aco(iv, m_comp) * rel(iv, m_comp));
      }
    };

    // Irregular cells: alphaDiagWeight = kappa*A already absorbed in relCoef denominator
    auto irregularKernel = [&](const VolIndex& vof) {
      const Real rho = 2.0 - m_alpha * m_alphaDiagWeight[din](vof, m_comp) * m_relCoef[din](vof, m_comp);

      localMax = std::max(localMax, rho);
    };

    BoxLoops::loop(cellBox, regularKernel);
    BoxLoops::loop(m_vofIterStenc[din], irregularKernel);
  }

  m_spectralRadius = ParallelOps::max(localMax);
}

void
EBHelmholtzOp::makeAggStencil()
{
  CH_TIME("EBHelmholtzOp::makeAggStencil()");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  // These are proxies for when we compute L(phi). VCAggStencil only reads the offsets into the data from them, so the
  // scratch buffers of getZeroedScratch serve, as long as they have the ghost cells of phi and of the right-hand side.
  if (!m_scratchPhi.isDefined() || m_scratchPhi.ghostVect() != m_ghostPhi) {
    m_scratchPhi.define(dbl, m_nComp, m_ghostPhi, EBCellFactory(ebisl));
  }

  LevelData<EBCellFAB>& rhsProxy = (m_ghostRhs == m_ghostPhi) ? m_scratchPhi : m_scratchRhs;

  if (!rhsProxy.isDefined() || rhsProxy.ghostVect() != m_ghostRhs) {
    rhsProxy.define(dbl, m_nComp, m_ghostRhs, EBCellFactory(ebisl));
  }

  const LevelData<EBCellFAB>& phiProxy = m_scratchPhi;

  m_aggRelaxStencil.define(dbl);

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    Vector<RefCountedPtr<BaseIndex>>   dstBaseIndex;
    Vector<RefCountedPtr<BaseStencil>> dstBaseStencil;

    VoFIterator& vofit = m_vofIterStenc[din];

    auto kernel = [&](const VolIndex& vof) -> void {
      const VoFStencil opSten = m_relaxStencils[din](vof, m_comp);

      dstBaseIndex.push_back(RefCountedPtr<BaseIndex>(new VolIndex(vof)));
      dstBaseStencil.push_back(RefCountedPtr<BaseStencil>(new VoFStencil(opSten)));
    };

    BoxLoops::loop(vofit, kernel);

    m_aggRelaxStencil[din] = RefCountedPtr<VCAggStencil>(new VCAggStencil(dstBaseIndex,
                                                                          dstBaseStencil,
                                                                          phiProxy[din],
                                                                          rhsProxy[din],
                                                                          m_relCoef[din],
                                                                          m_alphaDiagWeight[din],
                                                                          m_nComp));
  }
}

VoFStencil
EBHelmholtzOp::getFaceCenterFluxStencil(const FaceIndex& a_face, const DataIndex& a_dit) const
{
  // clang-format off
  // TLDR: This routine computes a regular finite difference stencil for getting a second-order accurate approximation to the face-centered flux (presuming
  //       that the data is cell-centered).
  // clang-format on
  VoFStencil fluxStencil;

  // BC handles the boundary fluxes.
  if (!a_face.isBoundary()) {
    fluxStencil.add(a_face.getVoF(Side::Hi), 1.0 / m_dx[a_face.direction()]);
    fluxStencil.add(a_face.getVoF(Side::Lo), -1.0 / m_dx[a_face.direction()]);
    fluxStencil *= (*m_Bcoef)[a_dit][a_face.direction()](a_face, m_comp);
  }

  return fluxStencil;
}

VoFStencil
EBHelmholtzOp::getFaceCentroidFluxStencil(const FaceIndex& a_face, const DataIndex& a_dit) const
{
  // clang-format off
  // TLDR: This routine computes a second order accurate approximation to the flux on a cut-cell centroid. How this is done differs between discretizations. For
  //       cell-centered discretizations we get the face-centered fluxes and interpolate them to the face centroid. For centroid-based discretizations we have to
  //       compute the stencil directly, using least squares reconstruction. This is much more involved.
  // clang-format on

  VoFStencil fluxStencil;

  if (!a_face.isBoundary()) { // Domain BC classes handle domain faces.
    const EBISBox& ebisbox = m_eblg.getEBISL()[a_dit];

    const VolIndex loVoF = a_face.getVoF(Side::Lo);
    const VolIndex hiVoF = a_face.getVoF(Side::Hi);

    const bool irregFace = ebisbox.isIrregular(loVoF.gridIndex()) || ebisbox.isIrregular(hiVoF.gridIndex());

    // Centered differencing for regular faces.
    if (!irregFace) {
      fluxStencil = this->getFaceCenterFluxStencil(a_face, a_dit);
    }
    else {

      const int dir = a_face.direction();

      // Irregular face, but using cell-centered data. Interpolate the face-centered stencils to the centroid, using the
      // interpolation stencil from defineCutFaceStencils.
      if (m_dataLocation == Location::Cell::Center) {
        const FaceStencil& interpolationStencil = m_interpStencil[dir][a_dit](a_face, m_comp);

        for (int i = 0; i < interpolationStencil.size(); i++) {
          const FaceIndex& iface   = interpolationStencil.face(i);
          const Real&      iweight = interpolationStencil.weight(i);

          // Get the face-centered stencil.
          VoFStencil fluxCenterStencil = this->getFaceCenterFluxStencil(iface, a_dit);

          fluxCenterStencil *= iweight;

          fluxStencil += fluxCenterStencil;
        }
      }

      // Irregular face, but with centroid-centered data. Use the least squares gradient from defineCutFaceStencils,
      // which is empty if no stencil could be found.
      if (m_dataLocation == Location::Cell::Centroid) {
        fluxStencil = m_centroidGradStencil[dir][a_dit](a_face, m_comp);
        fluxStencil *= (*m_Bcoef)[a_dit][dir](a_face, m_comp);
      }
    }
  }

  return fluxStencil;
}

void
EBHelmholtzOp::computeFlux(EBFaceFAB&       a_fluxCentroid,
                           const EBCellFAB& a_phi,
                           const Box&       a_cellBox,
                           const DataIndex& a_dit,
                           const int        a_dir)
{
  CH_TIME("EBHelmholtzOp::computeFlux(EBFaceFAB, EBCellFAB, Box, DataIndex, int)");

  // TLDR: This routine computes the face centroid flux on all regular and irregular faces in the input box.

  // First do the regular faces and then the irregular faces. Not that when a centroid discretization is used, some
  // faces can be irregular but nonetheless require an explicit stencil.
  this->computeFaceCenteredFlux(a_fluxCentroid, a_phi, a_cellBox, a_dit, a_dir);
  this->computeFaceCentroidFlux(a_fluxCentroid, a_phi, a_cellBox, a_dit, a_dir);
}

void
EBHelmholtzOp::computeFaceCenteredFlux(EBFaceFAB&       a_fluxCenter,
                                       const EBCellFAB& a_phi,
                                       const Box&       a_cellBox,
                                       const DataIndex& a_dit,
                                       const int        a_dir)
{
  CH_TIME("EBHelmholtzOp::computeFaceCenteredFlux(EBFaceFAB, EBCellFAB, Box, DataIndex, int)");

  BaseFab<Real>&       regFlux = a_fluxCenter.getSingleValuedFAB();
  const BaseFab<Real>& regPhi  = a_phi.getSingleValuedFAB();
  const BaseFab<Real>& regBco  = (*m_Bcoef)[a_dit][a_dir].getSingleValuedFAB();

  // This kernel does centered differencing, setting the face flux to flux = beta*B*(phi(high) - phi(lo))/dx. Recall
  // that regFlux is face centered but phi lives on in the cell.
  const Real    inverseDx = 1. / m_dx[a_dir];
  const IntVect shift     = BASISV(a_dir); // Hoisted so the offset is loop-invariant (a runtime
                                           // BASISV(a_dir) inside the kernel blocks vectorization).

  auto regularKernel = [&](const IntVect& iv) -> void {
    regFlux(iv, m_comp) = m_beta * (regBco(iv, m_comp) * inverseDx * (regPhi(iv, m_comp) - regPhi(iv - shift, m_comp)));
  };

  // Kernel region. All interior faces in compCellBox
  const Box faceBox = surroundingNodes(a_cellBox, a_dir);

  // Launch kernel.
  BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, regularKernel);
}

void
EBHelmholtzOp::computeFaceCentroidFlux(EBFaceFAB&       a_flux,
                                       const EBCellFAB& a_phi,
                                       const Box&       a_cellBox,
                                       const DataIndex& a_dit,
                                       const int        a_dir)
{
  CH_TIME("EBHelmholtzOp::computeFaceCentroidFlux(EBFaceFAB, EBCellFAB, Box, DataIndex, int)");

  // This routine computes the face centroid fluxes using precomputed stencils (in defineStencils). This is needed
  // because cut-cell faces require more than centered differencing.

  const BaseIFFAB<VoFStencil>& fluxStencils = m_centroidFluxStencil[a_dir][a_dit];
  const EBGraph&               ebgraph      = fluxStencils.getEBGraph();
  IntVectSet                   ivs          = fluxStencils.getIVS();

  ivs &= a_cellBox;

  FaceIterator faceIt(ivs, ebgraph, a_dir, FaceStop::SurroundingNoBoundary);

  auto kernel = [&](const FaceIndex& face) -> void {
    const VoFStencil& sten = fluxStencils(face, m_comp);

    Real flux = 0.0;

    for (int i = 0; i < sten.size(); i++) {
      const VolIndex& ivof    = sten.vof(i);
      const Real&     iweight = sten.weight(i);

      flux += iweight * a_phi(ivof, m_comp);
    }

    a_flux(face, m_comp) = m_beta * flux;
  };

  BoxLoops::loop(faceIt, kernel);
}

void
EBHelmholtzOp::computeFlux(const LevelData<EBCellFAB>& a_phi)
{
  CH_TIME("EBHelmholtzOp::computeFlux(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl = m_eblg.getDBL();
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    for (int dir = 0; dir < SpaceDim; dir++) {
      this->computeFlux(m_flux[din][dir], a_phi[din], dbl[din], din, dir);
    }
  }
}

void
EBHelmholtzOp::computeCoarseFineFlux(const LevelData<EBCellFAB>& a_phi)
{
  CH_TIME("EBHelmholtzOp::computeCoarseFineFlux(LD<EBCellFAB>)");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  const auto& regularRegions   = m_fluxReg->getRegularCoarseFineRegions();
  auto&       irregularRegions = m_fluxReg->getIrregularCoarseFineRegions();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisBox = ebisl[din];

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB& flux = m_flux[din][dir];

      for (SideIterator sit; sit.ok(); ++sit) {
        const std::pair<int, Side::LoHiSide> dirSide = std::make_pair(dir, sit());

        // These are the coarse cells just outside the fine patch on side sit(). The refluxed faces are the faces of
        // these cells that point towards the fine patch.
        auto kernel = [&](const VolIndex& vof) -> void {
          const Vector<FaceIndex> faces = ebisBox.getFaces(vof, dir, flip(sit()));

          for (int iface = 0; iface < faces.size(); iface++) {
            this->computeFaceFlux(flux, a_phi[din], faces[iface], cellBox, din, dir);
          }
        };

        BoxLoops::loop(regularRegions[din].at(dirSide), [&](const IntVect& iv) -> void {
          kernel(VolIndex(iv, 0));
        });

        BoxLoops::loop(irregularRegions[din].at(dirSide), kernel);
      }
    }
  }
}

void
EBHelmholtzOp::computeFineCoarseFlux(const LevelData<EBCellFAB>& a_phi, const EBReflux& a_coarFluxReg)
{
  CH_TIME("EBHelmholtzOp::computeFineCoarseFlux(LD<EBCellFAB>, EBReflux)");

  const DisjointBoxLayout& dbl   = m_eblg.getDBL();
  const EBISLayout&        ebisl = m_eblg.getEBISL();
  const DataIterator&      dit   = dbl.dataIterator();

  const auto& fineBoxes = a_coarFluxReg.getFineCoarseFineBoxes();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisBox = ebisl[din];

    for (int dir = 0; dir < SpaceDim; dir++) {
      EBFaceFAB& flux = m_flux[din][dir];

      for (SideIterator sit; sit.ok(); ++sit) {
        Box boundaryCells = fineBoxes[din].at(std::make_pair(dir, sit()));

        boundaryCells &= cellBox;

        // The bounding box of the cells just inside the patch whose faces on side sit() lie on the refinement boundary.
        auto kernel = [&](const IntVect& iv) -> void {
          const Vector<VolIndex> vofs = ebisBox.getVoFs(iv);

          for (int ivof = 0; ivof < vofs.size(); ivof++) {
            const Vector<FaceIndex> faces = ebisBox.getFaces(vofs[ivof], dir, sit());

            for (int iface = 0; iface < faces.size(); iface++) {
              this->computeFaceFlux(flux, a_phi[din], faces[iface], cellBox, din, dir);
            }
          }
        };

        BoxLoops::loop<D_DECL(1, 1, 1)>(boundaryCells, kernel);
      }
    }
  }
}

void
EBHelmholtzOp::computeFaceFlux(EBFaceFAB&       a_flux,
                               const EBCellFAB& a_phi,
                               const FaceIndex& a_face,
                               const Box&       a_cellBox,
                               const DataIndex& a_dit,
                               const int        a_dir) const noexcept
{
  // computeFaceCenteredFlux sets every face by centered differencing, and computeFaceCentroidFlux then overwrites the
  // faces of the cells in a_cellBox that have centroid stencils. Do the same, for one face: the single-valued data
  // always receives the centered value, and the centroid value, where there is one, is then written through the
  // EBFaceFAB accessor.
  BaseFab<Real>&       regFlux = a_flux.getSingleValuedFAB();
  const BaseFab<Real>& regPhi  = a_phi.getSingleValuedFAB();
  const BaseFab<Real>& regBco  = (*m_Bcoef)[a_dit][a_dir].getSingleValuedFAB();

  const Real inverseDx = 1. / m_dx[a_dir];

  const IntVect ivLo = a_face.gridIndex(Side::Lo);
  const IntVect ivHi = a_face.gridIndex(Side::Hi);

  regFlux(ivHi, m_comp) = m_beta * (regBco(ivHi, m_comp) * inverseDx * (regPhi(ivHi, m_comp) - regPhi(ivLo, m_comp)));

  const BaseIFFAB<VoFStencil>& fluxStencils = m_centroidFluxStencil[a_dir][a_dit];
  const IntVectSet&            stencilCells = fluxStencils.getIVS();

  const bool useStencil = !a_face.isBoundary() && ((a_cellBox.contains(ivLo) && stencilCells.contains(ivLo)) ||
                                                   (a_cellBox.contains(ivHi) && stencilCells.contains(ivHi)));

  if (useStencil) {
    const VoFStencil& sten = fluxStencils(a_face, m_comp);

    Real flux = 0.0;

    for (int i = 0; i < sten.size(); i++) {
      const VolIndex& ivof    = sten.vof(i);
      const Real&     iweight = sten.weight(i);

      flux += iweight * a_phi(ivof, m_comp);
    }

    a_flux(a_face, m_comp) = m_beta * flux;
  }
}

void
EBHelmholtzOp::reflux(LevelData<EBCellFAB>&             a_Lphi,
                      const LevelData<EBCellFAB>&       a_phiFine,
                      const LevelData<EBCellFAB>&       a_phi,
                      AMRLevelOp<LevelData<EBCellFAB>>& a_finerOp)
{
  CH_TIMERS("EBHelmholtzOp::reflux");
  CH_TIMER("EBHelmholtzOp::reflux::flux_this_level", t1);
  CH_TIMER("EBHelmholtzOp::reflux::flux_finer_level", t2);
  // This routine computes the fluxes on the coarse and fine-side of the boundary and does a refluxing operation where
  // we subtract the contribution from the coarse grid fluxes in a_Lphi and add in the contribution from the fine grid
  // fluxes.
  //

  auto& finerOp = (EBHelmholtzOp&)(a_finerOp);
  auto& phiFine = (LevelData<EBCellFAB>&)a_phiFine;
  phiFine.exchange(m_exchangeCopierFine);
  finerOp.inhomogeneousCFInterp(phiFine, a_phi);

  this->allocateFlux();
  finerOp.allocateFlux();

  // Compute the fluxes through the refinement boundary on both levels and then reflux into this level.
  CH_START(t1);
  this->computeCoarseFineFlux(a_phi);
  CH_STOP(t1);

  CH_START(t2);
  finerOp.computeFineCoarseFlux(a_phiFine, *m_fluxReg);
  CH_STOP(t2);

  const RealVect scale = 1.0 / m_dx;

  m_fluxReg->reflux(a_Lphi, m_flux, finerOp.getFlux(), Interval(0, 0), scale, scale);
}

void
EBHelmholtzOp::coarsenCell(LevelData<EBCellFAB>& a_phi, const LevelData<EBCellFAB>& a_phiFine)
{
  CH_TIME("EBHelmholtzOp::coarsenCell");

  m_coarAve->averageData(a_phi, a_phiFine, m_interval, Average::Conservative);
}

void
EBHelmholtzOp::coarsenFlux(LevelData<EBFluxFAB>& a_flux, const LevelData<EBFluxFAB>& a_fineFlux)
{
  CH_TIME("EBHelmholtzOp::coarsenFlux");

  m_coarAve->averageData(a_flux, a_fineFlux, m_interval, Average::Conservative);
}

void
EBHelmholtzOp::buildCopier(Copier& a_copier, const LevelData<EBCellFAB>& a_lhs, const LevelData<EBCellFAB>& a_rhs)
{
  CH_TIME("EBHelmholtzOp::buildCopier");

  a_copier.define(a_rhs.disjointBoxLayout(), a_lhs.disjointBoxLayout(), a_lhs.ghostVect());
}

LevelData<EBCellFAB>&
EBHelmholtzOp::getZeroedScratch(const LevelData<EBCellFAB>& a_like)
{
  CH_TIME("EBHelmholtzOp::getZeroedScratch");

  // Temporaries that have the ghost cells of phi and of the right-hand side each get their own buffer, so that the
  // buffers are not redefined back and forth.
  LevelData<EBCellFAB>& scratch = (a_like.ghostVect() == m_ghostPhi) ? m_scratchPhi : m_scratchRhs;

  if (!scratch.isDefined() || scratch.ghostVect() != a_like.ghostVect() || scratch.nComp() != a_like.nComp()) {
    this->create(scratch, a_like);
  }

  this->setToZero(scratch);

  return scratch;
}

#include <CD_NamespaceFooter.H>
