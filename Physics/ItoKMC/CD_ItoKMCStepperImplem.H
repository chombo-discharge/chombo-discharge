/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMCStepperImplem.H
 * @brief  Implementation of CD_ItoKMCStepper.H
 * @author Robert Marskar
 */

#ifndef CD_ITOKMCSTEPPERIMPLEM_H
#define CD_ITOKMCSTEPPERIMPLEM_H

// Std includes
#include <limits>

// Chombo includes
#include <ParmParse.H>
#include <BinFab.H>
#include <BoxIterator.H>

// Our includes
#include <CD_EBCoarseToFineInterp.H>
#include <CD_ItoKMCStepper.H>
#include <CD_ParticleOps.H>
#include <CD_ParticleLoops.H>
#include <CD_DataOps.H>
#include <CD_ParallelOps.H>
#include <CD_Units.H>
#include <CD_MultifluidAlias.H>
#include <CD_DischargeIO.H>
#include <CD_Timer.H>
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::ItoKMC;

namespace {
// SoA per-cell extract/rebuild bridge for the ItoKMC reaction kernels. The reaction interface operates on
// per-cell SoA scratch containers (one small ParticleSoA<P> per grid cell) extracted from the leaves; the
// mutated scratches are concatenated back into the leaf. Mirrors ItoSolver::makeSuperparticles. The per-cell
// vector is indexed by the box's Fortran cell offset (Box::index), which matches ParticleSoA::sortByCell.

// Cell-sort a_leaf and extract each cell into a_cells[Box::index(iv)] (one ParticleSoA<P> per cell).
template <typename P, typename Traits>
inline void
binLeafToCells(std::vector<ParticleSoA<P, Traits>>& a_cells,
               ParticleSoA<P, Traits>&              a_leaf,
               const Box&                           a_box,
               const Real                           a_dx,
               const RealVect&                      a_probLo) noexcept
{
  a_leaf.sortByCell(a_box, a_dx * RealVect::Unit, a_probLo);

  a_cells.clear();
  a_cells.resize(a_box.numPts());
  for (std::size_t c = 0; c < a_leaf.numCells(); c++) {
    a_leaf.extractCell(c, a_cells[c]);
  }
}

// Rebuild a_leaf from the per-cell scratch vector (concatenate all cells, then swap into the leaf).
// The cells are written back in Fortran cell order, so the rebuilt leaf is cell-sorted by construction
// and adopts the CSR mapping rather than letting the next sortByCell() rediscover it.
template <typename P, typename Traits>
inline void
rebuildLeafFromCells(ParticleSoA<P, Traits>&                    a_leaf,
                     const std::vector<ParticleSoA<P, Traits>>& a_cells,
                     const Box&                                 a_box,
                     const Real                                 a_dx,
                     const RealVect&                            a_probLo) noexcept
{
  CH_assert(a_cells.size() == static_cast<std::size_t>(a_box.numPts()));

  // Prefix-sum the per-cell counts into the CSR start offsets. This also gives the known total, so the
  // append loop below allocates once instead of growing geometrically (O(log N) reallocations) on every
  // reaction-kernel step.
  std::vector<std::size_t> cellStart(a_cells.size() + 1, 0);
  for (std::size_t c = 0; c < a_cells.size(); c++) {
    cellStart[c + 1] = cellStart[c] + a_cells[c].size();
  }

  ParticleSoA<P, Traits> rebuilt;
  rebuilt.reserve(cellStart.back());

  for (const ParticleSoA<P, Traits>& cell : a_cells) {
    rebuilt.append(cell);
  }

  a_leaf.swap(rebuilt);
  a_leaf.adoptCellSort(a_box, a_dx * RealVect::Unit, a_probLo, std::move(cellStart));
}

} // namespace

template <typename I, typename C, typename R, typename F>
ItoKMCStepper<I, C, R, F>::ItoKMCStepper() noexcept
{
  CH_TIME("ItoKMCStepper::ItoKMCStepper");

  m_verbosity                        = -1;
  m_profile                          = false;
  m_name                             = "ItoKMCStepper";
  m_plasmaPhase                      = phase::gas;
  m_dt                               = 0.0;
  m_prevDt                           = -1.0;
  m_maxGrowthDt                      = 1.E99;
  m_maxShrinkDt                      = 1.E99;
  m_time                             = 0.0;
  m_timeStep                         = 0;
  m_loadPerCell                      = 1.0;
  m_redistributeCDR                  = true;
  m_cdrProductInjection              = CdrProductInjection::Particle;
  m_fluidRealm                       = Realm::Primal;
  m_particleRealm                    = Realm::Primal;
  m_minParticleAdvectionCFL          = 0.0;
  m_maxParticleAdvectionCFL          = 1.0;
  m_minParticleDiffusionCFL          = 0.0;
  m_physicsDtFactor                  = 1.0;
  m_maxParticleDiffusionCFL          = std::numeric_limits<Real>::max();
  m_minParticleAdvectionDiffusionCFL = std::numeric_limits<Real>::max();
  m_maxParticleAdvectionDiffusionCFL = std::numeric_limits<Real>::max();
  m_fluidAdvectionDiffusionCFL       = 0.5;
  m_relaxTimeFactor                  = std::numeric_limits<Real>::max();
  m_minDt                            = std::numeric_limits<Real>::min();
  m_maxDt                            = std::numeric_limits<Real>::max();
  m_physicsDt                        = std::numeric_limits<Real>::max();
  m_maxReducedField                  = 0.0;
  m_checkpointSurfaceSpecies         = 0;
  m_checkpointSolidSpecies           = 0;
}

template <typename I, typename C, typename R, typename F>
ItoKMCStepper<I, C, R, F>::ItoKMCStepper(RefCountedPtr<ItoKMCPhysics>& a_physics) noexcept : ItoKMCStepper<I, C, R, F>()
{
  CH_TIME("ItoKMCStepper::ItoKMCStepper(RefCountrPtr<ItoKMCPhysics>)");

  m_physics = a_physics;

  if (m_physics->getNumPlasmaSpecies() == 0) {
    MayDay::Abort("ItoKMCStepper::ItoKMCStepper -- numPlasmaSpecies = 0, there's no problem to solve here!");
  }
}

template <typename I, typename C, typename R, typename F>
ItoKMCStepper<I, C, R, F>::~ItoKMCStepper() noexcept
{
  CH_TIME("ItoKMCStepper::~ItoKMCStepper");
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseOptions() noexcept
{
  CH_TIME("ItoKMCStepper::parseOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions" << endl;
  }

  this->parseVerbosity();
  this->parseExitOnFailure();
  this->parseRedistributeCDR();
  this->parseCdrProducts();
  this->parsePlotVariables();
  this->parseSuperParticles();
  this->parseDualGrid();
  this->parseLoadBalance();
  this->parseTimeStepRestrictions();
  this->parseParametersEB();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseRuntimeOptions() noexcept
{
  CH_TIME("ItoKMCStepper::parseRuntimeOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions" << endl;
  }

  this->parseVerbosity();
  this->parseExitOnFailure();
  this->parseRedistributeCDR();
  this->parseCdrProducts();
  this->parsePlotVariables();
  this->parseSuperParticles();
  this->parseLoadBalance();
  this->parseTimeStepRestrictions();
  this->parseParametersEB();

  m_ito->parseRuntimeOptions();
  m_cdr->parseRuntimeOptions();
  m_fieldSolver->parseRuntimeOptions();
  m_rte->parseRuntimeOptions();
  m_sigmaSolver->parseRuntimeOptions();

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->parseRuntimeOptions();
  }

  // The CDR solvers re-read their domain boundary conditions from the input options, which the solid species do not
  // use.
  m_cdrSolid->parseRuntimeOptions();
  this->setSolidDomainBcs();

  m_physics->parseRuntimeOptions();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseVerbosity() noexcept
{
  CH_TIME("ItoKMCStepper::parseVerbosity");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseVerbosity" << endl;
  }

  ParmParse pp(m_name.c_str());

  pp.get("verbosity", m_verbosity);
  pp.get("profile", m_profile);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseExitOnFailure() noexcept
{
  CH_TIME("ItoKMCStepper::parseExitOnFailure");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseExitOnFailure" << endl;
  }

  ParmParse pp(m_name.c_str());

  pp.get("abort_on_failure", m_abortOnFailure);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseRedistributeCDR() noexcept
{
  CH_TIME("ItoKMCStepper::parseRedistributeCDR");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRedistributeCDR" << endl;
  }

  ParmParse pp(m_name.c_str());

  pp.get("redistribute_cdr", m_redistributeCDR);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseCdrProducts() noexcept
{
  CH_TIME("ItoKMCStepper::parseCdrProducts");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseCdrProducts" << endl;
  }

  ParmParse pp(m_name.c_str());

  std::string str;

  pp.get("cdr_products", str);

  if (str == "mesh") {
    m_cdrProductInjection = CdrProductInjection::Mesh;
  }
  else if (str == "particle") {
    m_cdrProductInjection = CdrProductInjection::Particle;
  }
  else {
    MayDay::Error(("ItoKMCStepper::parseCdrProducts - unknown '" + m_name + ".cdr_products = " + str +
                   "', must be 'mesh' or 'particle'")
                    .c_str());
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parsePlotVariables() noexcept
{
  CH_TIME("ItoKMCStepper::parsePlotVariables");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePlotVariables" << endl;
  }

  m_plotConductivity      = false;
  m_plotCurrentDensity    = false;
  m_plotParticlesPerPatch = false;

  // Read in plot variables.
  ParmParse pp(m_name.c_str());
  const int num = pp.countval("plt_vars");

  if (num > 0) {
    Vector<std::string> str(num);
    pp.getarr("plt_vars", str, 0, num);

    // Set plot variables
    for (int i = 0; i < num; i++) {
      if (str[i] == "conductivity") {
        m_plotConductivity = true;
      }
      else if (str[i] == "current_density") {
        m_plotCurrentDensity = true;
      }
      else if (str[i] == "particles_per_patch") {
        m_plotParticlesPerPatch = true;
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseSuperParticles() noexcept
{
  CH_TIME("ItoKMCStepper::parseSuperParticles");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseSuperParticles" << endl;
  }

  ParmParse pp(m_name.c_str());

  // Cadence only. What to merge to, and whether to merge at a regrid, are properties of the solver and
  // live there (ItoSolver.particles_per_cell / ItoSolver.regrid_superparticles). This is a property of
  // the advance, which the solver has no notion of, so it stays here.
  pp.get("merge_interval", m_mergeInterval);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseDualGrid() noexcept
{
  CH_TIME("ItoKMCStepper::parseDualGrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDualGrid" << endl;
  }

  ParmParse pp(m_name.c_str());

  pp.get("dual_grid", m_dualGrid);

  if (m_dualGrid) {
    m_particleRealm = "ParticleRealm";

    CH_assert(m_particleRealm != m_fluidRealm);
  }
  else {
    m_particleRealm = m_fluidRealm;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseLoadBalance() noexcept
{
  CH_TIME("ItoKMCStepper::parseLoadBalance");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseLoadBalance" << endl;
  }

  ParmParse pp(m_name.c_str());

  std::string str;

  pp.get("load_balance_particles", m_loadBalanceParticles);
  pp.get("load_balance_fluid", m_loadBalanceFluid);
  pp.get("load_per_cell", m_loadPerCell);

  // Box sorting for load balancing
  pp.get("box_sorting", str);
  if (str == "none") {
    m_boxSort = BoxSorting::None;
  }
  else if (str == "std") {
    m_boxSort = BoxSorting::Std;
  }
  else if (str == "shuffle") {
    m_boxSort = BoxSorting::Shuffle;
  }
  else if (str == "morton") {
    m_boxSort = BoxSorting::Morton;
  }
  else if (str == "hilbert") {
    m_boxSort = BoxSorting::Hilbert;
  }
  else {
    const std::string err = "ItoKMCStepper::parseLoadBalance - 'box_sorting = " + str + "' not recognized";

    MayDay::Error(err.c_str());
  }

  // Get the load balancing index.
  const int numIndices = pp.countval("load_indices");

  if (numIndices > 0) {
    pp.getarr("load_indices", m_loadBalanceIndices, 0, numIndices);
  }
  else {
    const std::string err = "ItoKMCStepper::parseLoadBalance - 'load_indices' argument has zero entries";

    MayDay::Error(err.c_str());
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseTimeStepRestrictions() noexcept
{
  CH_TIME("ItoKMCStepper::parseTimeStepRestrictions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseTimeStepRestrictions" << endl;
  }

  ParmParse pp(m_name.c_str());

  pp.get("min_particle_advection_cfl", m_minParticleAdvectionCFL);
  pp.get("max_particle_advection_cfl", m_maxParticleAdvectionCFL);
  pp.get("min_particle_diffusion_cfl", m_minParticleDiffusionCFL);
  pp.get("max_particle_diffusion_cfl", m_maxParticleDiffusionCFL);
  pp.get("min_particle_advection_diffusion_cfl", m_minParticleAdvectionDiffusionCFL);
  pp.get("max_particle_advection_diffusion_cfl", m_maxParticleAdvectionDiffusionCFL);
  pp.get("fluid_advection_diffusion_cfl", m_fluidAdvectionDiffusionCFL);
  pp.get("relax_dt_factor", m_relaxTimeFactor);
  pp.get("min_dt", m_minDt);
  pp.get("max_dt", m_maxDt);
  pp.get("max_growth_dt", m_maxGrowthDt);
  pp.get("max_shrink_dt", m_maxShrinkDt);
  pp.get("physics_dt_factor", m_physicsDtFactor);

  if (m_maxGrowthDt <= 1.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have max_growth_dt > 1.0");
  }

  if (m_maxShrinkDt <= 1.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have max_shrink_dt > 1.0");
  }

  if (m_relaxTimeFactor <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have relax_dt > 0.0");
  }

  if (m_minDt < 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have min_dt >= 0.0");
  }

  if (m_maxDt < 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have max_dt >= 0.0");
  }

  if (m_maxParticleAdvectionCFL <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have max_particle_advection_cfl > 0.0");
  }

  if (m_minParticleAdvectionCFL < 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have min_particle_advection_cfl >= 0.0");
  }

  if (m_maxParticleDiffusionCFL <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have particle_diffusion_cfl > 0.0");
  }

  if (m_minParticleDiffusionCFL < 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have particle_diffusion_cfl >= 0.0");
  }

  if (m_maxParticleAdvectionDiffusionCFL <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have particle_advection_diffusion_cfl > 0.0");
  }

  if (m_minParticleAdvectionDiffusionCFL < 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have particle_advection_diffusion_cfl >= 0.0");
  }

  if (m_fluidAdvectionDiffusionCFL <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have fluid_advection_diffusion_cfl > 0.0");
  }

  if (m_physicsDtFactor <= 0.0) {
    MayDay::Error("ItoKMCStepper::parseTimeStepRestrictions() - must have physics_dft_factor > 0.0");
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::parseParametersEB() noexcept
{
  CH_TIME("ItoKMCStepper::parseTimeStepRestrictions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseTimeStepRestrictions" << endl;
  }

  ParmParse pp(m_name.c_str());

  std::string str;

  pp.get("eb_tolerance", m_toleranceEB);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupSolvers() noexcept
{
  CH_TIME("ItoKMCStepper::setupSolver");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupSolvers" << endl;
  }

  this->setupIto();
  this->setupCdr();
  this->setupPoisson();
  this->setupRadiativeTransfer();
  this->setupSigma();
  this->setupSurfaceSpecies();
  this->setupSolidCdr();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupIto() noexcept
{
  CH_TIME("ItoKMCStepper::setupIto");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupIto" << endl;
  }

  ItoFactory<ItoSolver, I> factory;
  m_ito = factory.newLayout(m_physics->getItoSpecies());

  m_ito->parseOptions();
  m_ito->setAmr(m_amr);
  m_ito->setPhase(m_plasmaPhase);
  m_ito->setComputationalGeometry(m_computationalGeometry);
  m_ito->setRealm(m_particleRealm);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupCdr() noexcept
{
  CH_TIME("ItoKMCStepper::setupCdr");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupCdr" << endl;
  }

  CdrFactory<CdrSolver, C> factory;
  m_cdr = factory.newLayout(m_physics->getCdrSpecies());

  m_cdr->parseOptions();
  m_cdr->setAmr(m_amr);
  m_cdr->setPhase(m_plasmaPhase);
  m_cdr->setComputationalGeometry(m_computationalGeometry);
  m_cdr->setRealm(m_fluidRealm);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupRadiativeTransfer() noexcept
{
  CH_TIME("ItoKMCStepper::setupRadiativeTransfer");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupRadiativeTransfer" << endl;
  }

  RtFactory<McPhoto, R> factory;
  m_rte = factory.newLayout(m_physics->getRtSpecies());

  m_rte->parseOptions();
  m_rte->setPhase(m_plasmaPhase);
  m_rte->setAmr(m_amr);
  m_rte->setComputationalGeometry(m_computationalGeometry);
  m_rte->setRealm(m_particleRealm);
  m_rte->sanityCheck();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupPoisson() noexcept
{
  CH_TIME("ItoKMCStepper::setupPoisson");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupPoisson" << endl;
  }

  m_fieldSolver = RefCountedPtr<FieldSolver>(new F());
  m_fieldSolver->parseOptions();
  m_fieldSolver->setAmr(m_amr);
  m_fieldSolver->setComputationalGeometry(m_computationalGeometry);
  m_fieldSolver->setVoltage(m_voltage);
  m_fieldSolver->setRealm(m_fluidRealm);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupSigma() noexcept
{
  CH_TIME("ItoKMCStepper::setupSigma");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupSigma" << endl;
  }

  m_sigmaSolver = RefCountedPtr<SurfaceODESolver<1>>(new SurfaceODESolver<1>(m_amr));
  m_sigmaSolver->parseOptions();
  m_sigmaSolver->setRealm(m_fluidRealm);
  m_sigmaSolver->setPhase(m_plasmaPhase);
  m_sigmaSolver->setName("Surface charge");
  m_sigmaSolver->setTime(0, 0.0, 0.0);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupSurfaceSpecies() noexcept
{
  CH_TIME("ItoKMCStepper::setupSurfaceSpecies");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupSurfaceSpecies" << endl;
  }

  const Vector<RefCountedPtr<CdrSpecies>>& surfaceSpecies = m_physics->getSurfaceSpecies();

  m_surfaceSolvers.resize(surfaceSpecies.size());

  for (int i = 0; i < surfaceSpecies.size(); i++) {
    m_surfaceSolvers[i] = RefCountedPtr<SurfaceODESolver<1>>(new SurfaceODESolver<1>(m_amr));
    m_surfaceSolvers[i]->parseOptions();
    m_surfaceSolvers[i]->setRealm(m_fluidRealm);
    m_surfaceSolvers[i]->setPhase(m_plasmaPhase);
    m_surfaceSolvers[i]->setName("Surface density " + surfaceSpecies[i]->getName());
    m_surfaceSolvers[i]->setTime(0, 0.0, 0.0);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::allocate() noexcept
{
  CH_TIME("ItoKMCStepper::allocate");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate" << endl;
  }

  m_ito->allocate();
  m_cdr->allocate();
  m_rte->allocate();
  m_fieldSolver->allocate();
  m_sigmaSolver->allocate();

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->allocate();
  }

  m_cdrSolid->allocate();

  this->allocateInternals();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::allocateInternals() noexcept
{
  CH_TIME("ItoKMCStepper::allocateInternals");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocateInternals" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(numPlasmaSpecies > 0);

  // Surface species scratch, one component per species.
  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  if (numSurfaceSpecies > 0) {
    m_amr->allocate(m_particleSurfaceScratch, m_particleRealm, m_plasmaPhase, numSurfaceSpecies);
  }

  // Storage for neutral density
  m_amr->allocate(m_neutralDensity, m_fluidRealm, m_plasmaPhase, 1);

  // Electric field data on both realms.
  m_amr->allocate(m_electricFieldParticle, m_particleRealm, m_plasmaPhase, SpaceDim);
  m_amr->allocate(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase, SpaceDim);

  // Data for CDR-based solver mobilities
  m_cdrMobilities.resize(numCdrSpecies);
  m_cdrProducts.resize(numCdrSpecies);
  for (int i = 0; i < numCdrSpecies; i++) {
    m_amr->allocate(m_cdrMobilities[i], m_fluidRealm, m_plasmaPhase, 1);

    m_cdrProducts[i] = RefCountedPtr<ParticleContainer<NoPayload>>(new ParticleContainer<NoPayload>());
    m_amr->allocate(*m_cdrProducts[i], m_particleRealm);
  }

  // Storage for secondary particle and photon emission
  m_secondaryParticles.resize(numItoSpecies);
  m_secondaryPhotons.resize(numPhotonSpecies);

  for (int i = 0; i < numItoSpecies; i++) {
    m_secondaryParticles[i] = RefCountedPtr<ParticleContainer<ItoParticle>>(new ParticleContainer<ItoParticle>());
    m_amr->allocate(*m_secondaryParticles[i], m_particleRealm);
  }

  for (int i = 0; i < numPhotonSpecies; i++) {
    m_secondaryPhotons[i] = RefCountedPtr<ParticleContainer<Photon>>(new ParticleContainer<Photon>());
    m_amr->allocate(*m_secondaryPhotons[i], m_particleRealm);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::postInitialize() noexcept
{
  CH_TIME("ItoKMCStepper::postInitialize");
  if (m_verbosity > 5) {
    pout() << m_name + "::postInitialize" << endl;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::initialData() noexcept
{
  CH_TIME("ItoKMCStepper::initialData");
  if (m_verbosity > 5) {
    pout() << m_name + "::initialData" << endl;
  }

  CH_assert(!(m_cdr.isNull()));
  CH_assert(!(m_ito.isNull()));
  CH_assert(!(m_rte.isNull()));
  CH_assert(!(m_sigmaSolver.isNull()));
  CH_assert(!(m_fieldSolver.isNull()));

  m_ito->initialData();
  m_cdr->initialData();
  m_cdrSolid->initialData();
  m_rte->initialData();
  this->initialSigma();
  this->initialSurfaceSpecies();

  // Make superparticles (makeSuperparticles() cell-sorts internally as needed and returns the containers
  // patch-organized).
  m_ito->makeSuperparticles(ItoSolver::WhichContainer::Bulk);

  // Solve Poisson equation and compute the E-field
  m_fieldSolver->setPermittivities();
  this->computeSpaceChargeDensity();
  this->solvePoisson();

  // Fill solvers with velocities and diffusion coefficients
  this->computeDriftVelocities();
  this->computeDiffusionCoefficients();

  // Fill the internal neutral density
  this->fillNeutralDensity();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::initialSigma() noexcept
{
  CH_TIME("ItoKMCStepper::initialSigma");
  if (m_verbosity > 5) {
    pout() << m_name + "::initialSigma" << endl;
  }

  const RealVect probLo = m_amr->getProbLo();

  EBAMRIVData& sigma = m_sigmaSolver->getPhi();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_sigmaSolver->getRealm())[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_sigmaSolver->getRealm(), m_sigmaSolver->getPhase())[lvl];
    const Real               dx    = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      BaseIVFAB<Real>& phi     = (*sigma[lvl])[din];
      const EBISBox&   ebisbox = ebisl[din];

      CH_assert(phi.nComp() == 1);

      auto kernel = [&](const VolIndex& vof) -> void {
        const RealVect pos = probLo + Location::position(Location::Cell::Boundary, vof, ebisbox, dx);

        phi(vof, 0) = m_physics->initialSigma(m_time, pos);
      };

      VoFIterator& vofit = (*m_amr->getVofIterator(m_sigmaSolver->getRealm(), m_sigmaSolver->getPhase())[lvl])[din];

      BoxLoops::loop(vofit, kernel);
    }
  }

  // Coarsen throughout the AMR hierarchy.
  m_amr->conservativeAverage(sigma, m_fluidRealm, m_sigmaSolver->getPhase());

  // Set surface charge to zero on electrode cut-cells.
  m_sigmaSolver->resetElectrodes(sigma, 0.0);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::initialSurfaceSpecies() noexcept
{
  CH_TIME("ItoKMCStepper::initialSurfaceSpecies");
  if (m_verbosity > 5) {
    pout() << m_name + "::initialSurfaceSpecies" << endl;
  }

  const Vector<RefCountedPtr<CdrSpecies>>& surfaceSpecies = m_physics->getSurfaceSpecies();

  CH_assert(m_surfaceSolvers.size() == surfaceSpecies.size());

  const RealVect probLo = m_amr->getProbLo();

  EBAMRIVData& sigma = m_sigmaSolver->getPhi();

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    const RefCountedPtr<CdrSpecies>& species = surfaceSpecies[i];

    EBAMRIVData& density = m_surfaceSolvers[i]->getPhi();

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[lvl];
      const DataIterator&      dit   = dbl.dataIterator();
      const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
      const Real               dx    = m_amr->getDx()[lvl];

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        BaseIVFAB<Real>& phi     = (*density[lvl])[din];
        const EBISBox&   ebisbox = ebisl[din];

        auto kernel = [&](const VolIndex& vof) -> void {
          const RealVect pos = probLo + Location::position(Location::Cell::Boundary, vof, ebisbox, dx);

          phi(vof, 0) = species->initialData(pos, m_time);
        };

        VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[lvl])[din];

        BoxLoops::loop(vofit, kernel);
      }
    }

    // Same coarsening and electrode treatment as the surface charge.
    m_amr->conservativeAverage(density, m_fluidRealm, m_plasmaPhase);

    m_surfaceSolvers[i]->resetElectrodes(density, 0.0);

    // The surface charge is the total, so it includes the charge of the surface species.
    DataOps::incr(sigma, density, species->getChargeNumber() * Units::Qe);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setupSolidCdr() noexcept
{
  CH_TIME("ItoKMCStepper::setupSolidCdr");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupSolidCdr" << endl;
  }

  const RefCountedPtr<MultiFluidIndexSpace>& mfis        = m_computationalGeometry->getMfIndexSpace();
  const Vector<Dielectric>&                  dielectrics = m_computationalGeometry->getDielectrics();

  const bool hasDielectrics = (mfis->numPhases() > 1) && (dielectrics.size() > 0);

  // Solid species live inside dielectrics. Without dielectrics the layout holds no solvers.
  Vector<RefCountedPtr<CdrSpecies>> solidSpecies;

  if (m_physics->getNumSolidSpecies() > 0) {
    if (hasDielectrics) {
      solidSpecies = m_physics->getSolidSpecies();
    }
    else {
      MayDay::Warning("ItoKMCStepper::setupSolidCdr -- the physics model has solid species but the geometry has no "
                      "dielectrics, so the solid species are not solved for");
    }
  }

  CdrFactory<CdrSolver, C> factory;
  m_cdrSolid = factory.newLayout(solidSpecies);

  m_cdrSolid->parseOptions();
  m_cdrSolid->setAmr(m_amr);
  m_cdrSolid->setPhase(phase::solid);
  m_cdrSolid->setComputationalGeometry(m_computationalGeometry);
  m_cdrSolid->setRealm(m_fluidRealm);

  this->setSolidDomainBcs();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setSolidDomainBcs() noexcept
{
  CH_TIME("ItoKMCStepper::setSolidDomainBcs");
  if (m_verbosity > 5) {
    pout() << m_name + "::setSolidDomainBcs" << endl;
  }

  for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const CdrDomainBC::DomainSide domainSide = std::make_pair(dir, sit());

        solverIt()->setDomainBcType(domainSide, m_physics->getSolidDomainBc(idx, dir, sit()));
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeSolidTransportCoefficients() noexcept
{
  CH_TIME("ItoKMCStepper::computeSolidTransportCoefficients");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeSolidTransportCoefficients" << endl;
  }

  const int numSolidSpecies = m_cdrSolid->getSolvers().size();

  if (numSolidSpecies > 0) {
    const RealVect probLo = m_amr->getProbLo();

    // The drift direction of each species.
    Vector<Real> chargeSign(numSolidSpecies, 0.0);

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      const int Z = solverIt()->getSpecies()->getChargeNumber();

      chargeSign[solverIt.index()] = (Z > 0) ? 1.0 : ((Z < 0) ? -1.0 : 0.0);
    }

    // Electric field inside the dielectrics.
    const EBAMRCellData electricField = m_amr->alias(phase::solid, m_fieldSolver->getElectricField());

    // Cell-centered diffusion coefficients of the diffusive species, averaged to faces below. Null for the other
    // species. Zeroed because the coefficients are only computed on the valid cells.
    std::vector<Scratch<EBAMRCellData>> solidDiffusionScratch;
    solidDiffusionScratch.reserve(numSolidSpecies);

    Vector<EBAMRCellData*> solidDiffusionCoefficients(numSolidSpecies, nullptr);

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      if (solverIt()->isDiffusive()) {
        solidDiffusionScratch.emplace_back(
          m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, phase::solid, 1, m_amr->getNumberOfGhostCells()));

        DataOps::setValue(*solidDiffusionScratch.back(), 0.0);

        solidDiffusionCoefficients[solverIt.index()] = &(*solidDiffusionScratch.back());
      }
    }

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[lvl];
      const DataIterator&      dit   = dbl.dataIterator();
      const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, phase::solid)[lvl];
      const Real               dx    = m_amr->getDx()[lvl];

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box        cellBox = dbl[din];
        const EBISBox&   ebisbox = ebisl[din];
        const EBCellFAB& E       = (*electricField[lvl])[din];
        const FArrayBox& EReg    = E.getFArrayBox();

        // Velocity and diffusion coefficient of each species on this patch. Null where the species is not mobile or
        // not diffusive.
        Vector<EBCellFAB*> velocities(numSolidSpecies, nullptr);
        Vector<EBCellFAB*> diffusionCoefficients(numSolidSpecies, nullptr);

        for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
          const RefCountedPtr<CdrSolver>& solver = solverIt();

          if (solver->isMobile()) {
            velocities[solverIt.index()] = &((*solver->getCellCenteredVelocity()[lvl])[din]);
          }
          if (solver->isDiffusive()) {
            diffusionCoefficients[solverIt.index()] = &((*(*solidDiffusionCoefficients[solverIt.index()])[lvl])[din]);
          }
        }

        // One buffer of each for the whole patch, filled by the physics in every cell.
        Vector<Real> mu;
        Vector<Real> D;

        auto regularKernel = [&](const IntVect& iv) -> void {
          RealVect e = RealVect::Zero;

          if (!(ebisbox.isCovered(iv))) {
            for (int dir = 0; dir < SpaceDim; dir++) {
              e[dir] = EReg(iv, dir);
            }
          }

          const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

          m_physics->computeSolidMobilities(mu, m_time, pos, e);
          m_physics->computeSolidDiffusionCoefficients(D, m_time, pos, e);

          for (int i = 0; i < numSolidSpecies; i++) {
            if (velocities[i] != nullptr) {
              FArrayBox& vel = velocities[i]->getFArrayBox();

              for (int dir = 0; dir < SpaceDim; dir++) {
                vel(iv, dir) = chargeSign[i] * mu[i] * e[dir];
              }
            }
            if (diffusionCoefficients[i] != nullptr) {
              diffusionCoefficients[i]->getFArrayBox()(iv, 0) = D[i];
            }
          }
        };

        auto irregularKernel = [&](const VolIndex& vof) -> void {
          RealVect e;

          for (int dir = 0; dir < SpaceDim; dir++) {
            e[dir] = E(vof, dir);
          }

          const RealVect pos = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);

          m_physics->computeSolidMobilities(mu, m_time, pos, e);
          m_physics->computeSolidDiffusionCoefficients(D, m_time, pos, e);

          for (int i = 0; i < numSolidSpecies; i++) {
            if (velocities[i] != nullptr) {
              for (int dir = 0; dir < SpaceDim; dir++) {
                (*velocities[i])(vof, dir) = chargeSign[i] * mu[i] * e[dir];
              }
            }
            if (diffusionCoefficients[i] != nullptr) {
              (*diffusionCoefficients[i])(vof, 0) = D[i];
            }
          }
        };

        VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, phase::solid)[lvl])[din];

        BoxLoops::loop(cellBox, regularKernel);
        BoxLoops::loop(vofit, irregularKernel);
      }
    }

    // Coarsen, fill ghost cells, and put the diffusion coefficients on faces.
    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<CdrSolver>& solver = solverIt();

      if (solver->isMobile()) {
        EBAMRCellData& velocity = solver->getCellCenteredVelocity();

        m_amr->conservativeAverage(velocity, m_fluidRealm, phase::solid);
        m_amr->interpGhostPwl(velocity, m_fluidRealm, phase::solid);
      }

      if (solver->isDiffusive()) {
        EBAMRCellData& cellCenteredDiffusionCoefficient = *solidDiffusionCoefficients[solverIt.index()];
        EBAMRFluxData& faceCenteredDiffusionCoefficient = solver->getFaceCenteredDiffusionCoefficient();

        DataOps::setValue(faceCenteredDiffusionCoefficient, std::numeric_limits<Real>::max());

        m_amr->arithmeticAverage(cellCenteredDiffusionCoefficient, m_fluidRealm, phase::solid);
        m_amr->interpGhostPwl(cellCenteredDiffusionCoefficient, m_fluidRealm, phase::solid);

        // Average to cell faces, including one ghost face as for the gas-phase CDR solvers.
        const int      tanGhost = 1;
        const Interval interv   = Interval(0, 0);
        const Average  average  = Average::Arithmetic;

        DataOps::averageCellToFace(
          faceCenteredDiffusionCoefficient,
          cellCenteredDiffusionCoefficient,
          m_amr->getDomains(),
          tanGhost,
          interv,
          interv,
          average,
          m_amr->getFaceIteratorWithTangentialGhosts(m_fluidRealm, phase::solid),
          m_amr->getDomainFaceIteratorWithTangentialGhosts(m_fluidRealm, phase::solid, Side::Lo),
          m_amr->getDomainFaceIteratorWithTangentialGhosts(m_fluidRealm, phase::solid, Side::Hi));
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::advanceSolidSpecies(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::advanceSolidSpecies");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceSolidSpecies" << endl;
  }

  if (m_cdrSolid->getSolvers().size() > 0) {
    const int ghost = m_amr->getNumberOfGhostCells();

    Scratch<EBAMRCellData> solidScratchDivF = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, phase::solid, 1, ghost);
    Scratch<EBAMRCellData> solidScratchDivD = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, phase::solid, 1, ghost);

    this->computeSolidTransportCoefficients();

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      RefCountedPtr<CdrSolver>& solver = solverIt();

      EBAMRCellData& phi    = solver->getPhi();
      EBAMRIVData&   ebFlux = solver->getEbFlux();

      // exchangeSurfaceSolid() reads the EB flux of every solver, so a stationary species must leave it at zero.
      DataOps::setValue(ebFlux, 0.0);

      if (solver->isMobile() || solver->isDiffusive()) {
        m_amr->conservativeAverage(phi, m_fluidRealm, phase::solid);
        m_amr->interpGhostPwl(phi, m_fluidRealm, phase::solid);

        DataOps::setValue(*solidScratchDivF, 0.0);

        if (solver->isMobile()) {

          // The drift flux through the EB, positive when it leaves the dielectric. Only outflow is kept: carriers
          // enter the dielectric through exchangeSurfaceSolid().
          solver->extrapolateAdvectiveFluxToEB(ebFlux);

          for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
            const DisjointBoxLayout& dbl        = m_amr->getGrids(m_fluidRealm)[lvl];
            const DataIterator&      dit        = dbl.dataIterator();
            const EBISLayout&        ebislGas   = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
            const EBISLayout&        ebislSolid = m_amr->getEBISLayout(m_fluidRealm, phase::solid)[lvl];

            const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
            for (int mybox = 0; mybox < nbox; mybox++) {
              const DataIndex& din = dit[mybox];

              const EBISBox&   ebisboxGas   = ebislGas[din];
              const EBISBox&   ebisboxSolid = ebislSolid[din];
              BaseIVFAB<Real>& flux         = (*ebFlux[lvl])[din];

              auto kernel = [&](const VolIndex& vof) -> void {
                const IntVect iv = vof.gridIndex();

                Real outflow = std::max(0.0, flux(vof, 0));

                // A cut cell that is also cut on the gas side lies on the gas-dielectric interface. When its first
                // gas VoF has no boundary area there is no surface to put the carriers on, and none leave.
                if (ebisboxGas.isIrregular(iv)) {
                  const Vector<VolIndex> gasVoFs = ebisboxGas.getVoFs(iv);

                  if (gasVoFs.size() == 0 || ebisboxGas.bndryArea(gasVoFs[0]) <= 0.0) {
                    outflow = 0.0;
                  }
                }

                flux(vof, 0) = outflow;
              };

              VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, phase::solid)[lvl])[din];

              BoxLoops::loop(vofit, kernel);
            }
          }

          solver->computeDivF(*solidScratchDivF, phi, a_dt, a_dt, true, true, true);
        }

        // The diffusion flux is zero through the EB and the domain boundaries.
        if (solver->isDiffusive()) {
          solver->computeDivD(*solidScratchDivD, phi, a_dt, true, false, false);

          DataOps::incr(*solidScratchDivF, *solidScratchDivD, -1.0);
        }

        // Stabilize the sum of the divergences once, then update. The density is not floored, which would break the
        // charge conservation of the exchange with the surface.
        solver->redistributeDivergence(*solidScratchDivF, phi, a_dt);

        DataOps::incr(phi, *solidScratchDivF, -a_dt);

        m_amr->conservativeAverage(phi, m_fluidRealm, phase::solid);
        m_amr->interpGhostPwl(phi, m_fluidRealm, phase::solid);
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::exchangeSurfaceSolid(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::exchangeSurfaceSolid");
  if (m_verbosity > 5) {
    pout() << m_name + "::exchangeSurfaceSolid" << endl;
  }

  const int numSolidSpecies = m_cdrSolid->getSolvers().size();

  if (numSolidSpecies > 0) {
    const int      numSurfaceSpecies = m_physics->getNumSurfaceSpecies();
    const RealVect probLo            = m_amr->getProbLo();

    // Mass change on the solid side of the EB, one holder per solid species.
    std::vector<Scratch<EBAMRIVData>> solidScratchEB;
    solidScratchEB.reserve(numSolidSpecies);

    for (int i = 0; i < numSolidSpecies; i++) {
      solidScratchEB.emplace_back(
        m_amr->fetchScratch<EBAMRIVData>(m_fluidRealm, phase::solid, 1, m_amr->getNumberOfGhostCells()));
    }

    Vector<int> chargeNumbers(numSolidSpecies, 0);

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      chargeNumbers[solverIt.index()] = solverIt()->getSpecies()->getChargeNumber();
    }

    EBAMRIVData& sigma = m_sigmaSolver->getPhi();

    for (int i = 0; i < numSolidSpecies; i++) {
      DataOps::setValue(*solidScratchEB[i], 0.0);
    }

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl        = m_amr->getGrids(m_fluidRealm)[lvl];
      const DataIterator&      dit        = dbl.dataIterator();
      const EBISLayout&        ebislGas   = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
      const EBISLayout&        ebislSolid = m_amr->getEBISLayout(m_fluidRealm, phase::solid)[lvl];
      const Real               dx         = m_amr->getDx()[lvl];
      const Real               dxArea     = std::pow(dx, SpaceDim - 1);
      const Real               dxVol      = std::pow(dx, SpaceDim);

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const EBISBox&       ebisboxGas   = ebislGas[din];
        const EBISBox&       ebisboxSolid = ebislSolid[din];
        const BaseFab<bool>& validCells   = (*m_amr->getValidCells(m_fluidRealm)[lvl])[din];
        const EBCellFAB&     E            = (*m_electricFieldFluid[lvl])[din];

        BaseIVFAB<Real>& sigmaFAB = (*sigma[lvl])[din];

        Vector<BaseIVFAB<Real>*> surfaceDensityFABs(numSurfaceSpecies, nullptr);

        for (int i = 0; i < numSurfaceSpecies; i++) {
          surfaceDensityFABs[i] = &((*(m_surfaceSolvers[i]->getPhi())[lvl])[din]);
        }

        Vector<const BaseIVFAB<Real>*> outflowFABs(numSolidSpecies, nullptr);
        Vector<EBCellFAB*>             phiFABs(numSolidSpecies, nullptr);
        Vector<BaseIVFAB<Real>*>       deltaMassFABs(numSolidSpecies, nullptr);

        for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
          const int idx = solverIt.index();

          outflowFABs[idx]   = &((*(solverIt()->getEbFlux())[lvl])[din]);
          phiFABs[idx]       = &((*(solverIt()->getPhi())[lvl])[din]);
          deltaMassFABs[idx] = &((*(*solidScratchEB[idx])[lvl])[din]);
        }

        Vector<Real> surfaceDensities(numSurfaceSpecies, 0.0);
        Vector<Real> surfaceDensityChange(numSurfaceSpecies, 0.0);
        Vector<Real> solidArrival(numSolidSpecies, 0.0);
        Vector<Real> solidInjection(numSolidSpecies, 0.0);

        auto kernel = [&](const VolIndex& gasVoF) -> void {
          const IntVect iv = gasVoF.gridIndex();

          // Cells covered by a finer level are not exchanged; their data follows from coarsening.
          if (!validCells(iv)) {
            return;
          }

          // The first VoF of each phase is the pair that exchanges. The other gas VoFs of a multi-valued cell do not
          // take part, and the carriers that left through every solid VoF of the cell arrive at the first gas VoF.
          const Vector<VolIndex> gasVoFs   = ebisboxGas.getVoFs(iv);
          const Vector<VolIndex> solidVoFs = ebisboxSolid.getVoFs(iv);

          const Real gasArea = ebisboxGas.bndryArea(gasVoF);

          if (gasVoF != gasVoFs[0] || solidVoFs.size() == 0 || gasArea <= 0.0) {
            return;
          }

          // Carriers that left the dielectric during the time step, per unit gas-side boundary area.
          for (int i = 0; i < numSolidSpecies; i++) {
            Real numPerDxArea = 0.0;

            for (int j = 0; j < solidVoFs.size(); j++) {
              numPerDxArea += (*outflowFABs[i])(solidVoFs[j], 0) * ebisboxSolid.bndryArea(solidVoFs[j]);
            }

            solidArrival[i] = numPerDxArea * a_dt / gasArea;
          }

          for (int i = 0; i < numSurfaceSpecies; i++) {
            surfaceDensities[i] = (*surfaceDensityFABs[i])(gasVoF, 0);
          }

          RealVect e;

          for (int dir = 0; dir < SpaceDim; dir++) {
            e[dir] = E(gasVoF, dir);
          }

          const RealVect pos = probLo + Location::position(Location::Cell::Center, gasVoF, ebisboxGas, dx);

          m_physics->surfaceSolidExchangeEB(surfaceDensityChange,
                                            solidInjection,
                                            surfaceDensities,
                                            solidArrival,
                                            e,
                                            pos,
                                            ebisboxGas.normal(gasVoF),
                                            gasArea,
                                            dx,
                                            a_dt);

          // The surface charge gains what arrived and loses what was injected.
          Real chargeChange = 0.0;

          for (int i = 0; i < numSolidSpecies; i++) {
            chargeChange += chargeNumbers[i] * (solidArrival[i] - solidInjection[i]);
          }

          sigmaFAB(gasVoF, 0) += chargeChange * Units::Qe;

          for (int i = 0; i < numSurfaceSpecies; i++) {
            (*surfaceDensityFABs[i])(gasVoF, 0) += surfaceDensityChange[i];
          }

          // The injected carriers go into the first solid VoF. The part of their mass that does not fit in the cut
          // cell is redistributed to its neighbors below.
          const VolIndex& solidVoF = solidVoFs[0];
          const Real      kappa    = ebisboxSolid.volFrac(solidVoF);

          for (int i = 0; i < numSolidSpecies; i++) {
            const Real numInjected = solidInjection[i] * gasArea * dxArea;

            (*phiFABs[i])(solidVoF, 0) += numInjected / dxVol;
            (*deltaMassFABs[i])(solidVoF, 0) = numInjected * (1.0 - kappa) / dxVol;
          }
        };

        // Every gas cut cell is visited; the kernel passes over those that hold no solid VoF.
        VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[lvl])[din];

        BoxLoops::loop(vofit, kernel);
      }
    }

    // Surface charge and surface species follow the same coarsening as in resolveSecondaryEmissionEB().
    m_amr->conservativeAverage(sigma, m_fluidRealm, m_plasmaPhase);
    m_sigmaSolver->resetElectrodes(0.0);
    m_amr->arithmeticAverage(sigma, m_fluidRealm, m_plasmaPhase);

    for (int i = 0; i < numSurfaceSpecies; i++) {
      EBAMRIVData& density = m_surfaceSolvers[i]->getPhi();

      m_amr->conservativeAverage(density, m_fluidRealm, m_plasmaPhase);
      m_surfaceSolvers[i]->resetElectrodes(0.0);
      m_amr->arithmeticAverage(density, m_fluidRealm, m_plasmaPhase);
    }

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      EBAMRCellData& phi = solverIt()->getPhi();

      solverIt()->redistribute(phi, *solidScratchEB[solverIt.index()]);

      m_amr->conservativeAverage(phi, m_fluidRealm, phase::solid);
      m_amr->interpGhostPwl(phi, m_fluidRealm, phase::solid);
    }
  }
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeSolidRelaxationTime() noexcept
{
  CH_TIME("ItoKMCStepper::computeSolidRelaxationTime");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeSolidRelaxationTime" << endl;
  }

  Real minRelaxationTime = std::numeric_limits<Real>::max();

  const int numSolidSpecies = m_cdrSolid->getSolvers().size();

  if (numSolidSpecies > 0) {
    const RealVect probLo = m_amr->getProbLo();

    Vector<Real> chargeMagnitudes(numSolidSpecies, 0.0);

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      chargeMagnitudes[solverIt.index()] = std::abs(solverIt()->getSpecies()->getChargeNumber()) * Units::Qe;
    }

    const EBAMRCellData electricField = m_amr->alias(phase::solid, m_fieldSolver->getElectricField());

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[lvl];
      const DataIterator&      dit   = dbl.dataIterator();
      const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, phase::solid)[lvl];
      const Real               dx    = m_amr->getDx()[lvl];

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(min : minRelaxationTime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box            cellBox    = dbl[din];
        const EBISBox&       ebisbox    = ebisl[din];
        const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_fluidRealm)[lvl])[din];
        const EBCellFAB&     E          = (*electricField[lvl])[din];

        Vector<const EBCellFAB*> phis(numSolidSpecies, nullptr);

        for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
          phis[solverIt.index()] = &((*(solverIt()->getPhi())[lvl])[din]);
        }

        Vector<Real> mu;

        // Conductivity in one VoF, from the mobilities at its field.
        auto relaxationTime = [&](const VolIndex& vof) -> Real {
          RealVect e;

          for (int dir = 0; dir < SpaceDim; dir++) {
            e[dir] = E(vof, dir);
          }

          const RealVect pos = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);

          m_physics->computeSolidMobilities(mu, m_time, pos, e);

          Real conductivity = 0.0;

          for (int i = 0; i < numSolidSpecies; i++) {
            conductivity += chargeMagnitudes[i] * mu[i] * std::max(0.0, (*phis[i])(vof, 0));
          }

          return (conductivity > 0.0) ? Units::eps0 / conductivity : std::numeric_limits<Real>::max();
        };

        auto regularKernel = [&](const IntVect& iv) -> void {
          if (validCells(iv) && ebisbox.isRegular(iv)) {
            minRelaxationTime = std::min(minRelaxationTime, relaxationTime(VolIndex(iv, 0)));
          }
        };

        auto irregularKernel = [&](const VolIndex& vof) -> void {
          if (validCells(vof.gridIndex())) {
            minRelaxationTime = std::min(minRelaxationTime, relaxationTime(vof));
          }
        };

        VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, phase::solid)[lvl])[din];

        BoxLoops::loop(cellBox, regularKernel);
        BoxLoops::loop(vofit, irregularKernel);
      }
    }

    minRelaxationTime = ParallelOps::min(minRelaxationTime);
  }

  return minRelaxationTime;
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeQsolid(const int a_species) const noexcept
{
  CH_TIME("ItoKMCStepper::computeQsolid()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeQsolid()" << endl;
  }

  CH_assert(a_species >= 0 && a_species < m_cdrSolid->getSolvers().size());

  const RefCountedPtr<CdrSolver>& solver = m_cdrSolid->getSolvers()[a_species];

  const bool kappaScale = true;
  const int  Z          = solver->getSpecies()->getChargeNumber();

  return Z * Units::Qe * solver->computeMass(solver->getPhi(), kappaScale);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writeSolidPlotData(LevelData<EBCellFAB>& a_output,
                                              int&                  a_icomp,
                                              const std::string&    a_outputRealm,
                                              const int             a_level) const noexcept
{
  CH_TIME("ItoKMCStepper::writeSolidPlotData");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeSolidPlotData" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  const DisjointBoxLayout& dbl        = m_amr->getGrids(m_fluidRealm)[a_level];
  const DataIterator&      dit        = dbl.dataIterator();
  const EBISLayout&        ebislSolid = m_amr->getEBISLayout(m_fluidRealm, phase::solid)[a_level];

  // The solid density is moved onto the gas-phase scratch cell by cell, and the scratch is copied to the output.
  for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
    const EBAMRCellData& phi = solverIt()->getPhi();

    DataOps::setValue(*(*fluidScratch1)[a_level], 0.0);

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box        cellBox      = dbl[din];
      const EBISBox&   ebisboxSolid = ebislSolid[din];
      const EBCellFAB& phiSolid     = (*phi[a_level])[din];

      FArrayBox& output = (*(*fluidScratch1)[a_level])[din].getFArrayBox();

      auto kernel = [&](const IntVect& iv) -> void {
        if (!(ebisboxSolid.isCovered(iv))) {
          output(iv, 0) = phiSolid(ebisboxSolid.getVoFs(iv)[0], 0);
        }
      };

      BoxLoops::loop(cellBox, kernel);
    }

    m_amr->copyData(a_output,
                    *(*fluidScratch1)[a_level],
                    a_level,
                    a_outputRealm,
                    m_fluidRealm,
                    Interval(a_icomp, a_icomp),
                    Interval(0, 0));

    a_icomp += 1;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::postCheckpointSetup() noexcept
{
  CH_TIME("ItoKMCStepper::postCheckpointSetup");
  if (m_verbosity > 5) {
    pout() << m_name + "::postCheckpointSetup" << endl;
  }

  m_ito->remap();

  // Recompute the electric field.
  this->postCheckpointPoisson();

  // Compute velocities and diffusion coefficients so we're prepared for the next time step.
  this->computeDriftVelocities();
  this->computeDiffusionCoefficients();

  // Fill the neutral density on the mesh. It is used for he reduced-field diagnostics (Emax, n/N)
  // and for the abort_max_field check, and is otherwise onlyfilled in initialData() and regrid()
  this->fillNeutralDensity();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::postCheckpointPoisson() noexcept
{
  CH_TIME("ItoKMCStepper::postCheckpointPoisson");
  if (m_verbosity > 5) {
    pout() << m_name + "::postCheckpointPoisson" << endl;
  }

  // Do some post checkpointing stuff.
  m_fieldSolver->postCheckpoint();

  // Update ghost cells and re-compute the electric field from the HDF5 data.
  MFAMRCellData& potential = m_fieldSolver->getPotential();

  m_amr->conservativeAverage(potential, m_fluidRealm);
  m_amr->interpGhostMG(potential, m_fluidRealm);

  m_fieldSolver->computeElectricField();

  // Fetch the electric field data on the plasma phase.
  const EBAMRCellData E = m_amr->alias(m_plasmaPhase, m_fieldSolver->getElectricField());

  // Copy onto the storage holding the electric field on the fluid realm. Then interpolate to centroids.
  m_amr->copyData(m_electricFieldFluid, E);
  m_amr->conservativeAverage(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);
  m_amr->interpToCentroids(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);

  // Copy onto the storage holding the electric field on the particle realm.
  m_amr->copyData(m_electricFieldParticle, E);
  m_amr->conservativeAverage(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);
  m_amr->interpToCentroids(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);

  // Set up the Poisson solver
  m_fieldSolver->setupSolver();
}

#ifdef CH_USE_HDF5
template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writeCheckpointHeader(HDF5HeaderData& a_header) const noexcept
{
  CH_TIME("ItoKMCStepper::writeCheckpointHeader");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointHeader" << endl;
  }

  // The count is only written when there are surface species, so a checkpoint without them is unchanged.
  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  if (numSurfaceSpecies > 0) {
    a_header.m_int["num_surface_species"] = numSurfaceSpecies;
  }

  // Same for the solid species.
  const int numSolidSpecies = m_cdrSolid->getSolvers().size();

  if (numSolidSpecies > 0) {
    a_header.m_int["num_solid_species"] = numSolidSpecies;
  }
}
#endif

#ifdef CH_USE_HDF5
template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::readCheckpointHeader(HDF5HeaderData& a_header) noexcept
{
  CH_TIME("ItoKMCStepper::readCheckpointHeader");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointHeader" << endl;
  }

  const auto it = a_header.m_int.find("num_surface_species");

  m_checkpointSurfaceSpecies = (it != a_header.m_int.end()) ? it->second : 0;

  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  if (m_checkpointSurfaceSpecies != numSurfaceSpecies) {
    if (m_checkpointSurfaceSpecies == 0) {
      MayDay::Warning("ItoKMCStepper::readCheckpointHeader -- checkpoint file has no surface species, setting the "
                      "surface species densities to zero. The surface charge is kept but is not assigned to any "
                      "surface species.");
    }
    else {
      MayDay::Error("ItoKMCStepper::readCheckpointHeader -- checkpoint file has a different number of surface species "
                    "than the physics model");
    }
  }

  // The solid species solvers do not exist yet, so readCheckpointData() checks the count.
  const auto solidIt = a_header.m_int.find("num_solid_species");

  m_checkpointSolidSpecies = (solidIt != a_header.m_int.end()) ? solidIt->second : 0;
}
#endif

#ifdef CH_USE_HDF5
template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writeCheckpointData(HDF5Handle& a_handle, const int a_lvl) const noexcept
{
  CH_TIME("ItoKMCStepper::writeCheckpointData");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointData" << endl;
  }

  // The mesh variables of the level are written as one data set per realm and phase, and the particles as one data
  // set per particle type. Each variable is named as the data set its solver writes on its own. Ito solvers that
  // checkpoint particle numbers instead of particles write their data themselves.
  std::string itoCheckpointing;

  ParmParse ppIto("ItoSolver");
  ppIto.get("checkpointing", itoCheckpointing);

  const bool itoParticles = itoCheckpointing == "particles";
  const bool hasSolid     = !(m_amr->getEBIndexSpace(phase::solid).isNull());

  // Storage for variables that are not held as EB mesh data by their solvers: the field solver's potential is aliased
  // per phase, and the surface solvers' data is copied onto EB mesh data.
  Vector<RefCountedPtr<LevelData<EBCellFAB>>> scratch;

  // Particle realm, plasma phase: the Ito and RTE densities.
  {
    std::vector<const LevelData<EBCellFAB>*> data;
    std::vector<std::string>                 names;

    if (itoParticles) {
      for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
        names.push_back(solverIt()->getName());
      }
    }

    for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
      names.push_back(solverIt()->getName());
    }

    if (data.size() > 0) {
      DischargeIO::writeCheckpointVariables(a_handle,
                                            "ItoKMC::particle_realm_gas",
                                            data,
                                            names,
                                            m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[a_lvl]);
    }
  }

  // Fluid realm, plasma phase: the CDR densities and sources, the gas-phase potential, and the surface data.
  {
    std::vector<const LevelData<EBCellFAB>*> data;
    std::vector<std::string>                 names;

    for (CdrIterator<CdrSolver> solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
      names.push_back(solverIt()->getName());

      data.push_back(&(*(solverIt()->getSource()[a_lvl])));
      names.push_back(solverIt()->getName() + "_src");
    }

    scratch.push_back(RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>()));
    MultifluidAlias::aliasMF(*scratch.back(), phase::gas, *(m_fieldSolver->getPotential()[a_lvl]));

    data.push_back(&(*scratch.back()));
    names.push_back("FieldSolver::m_potential(gas)");

    // The surface solvers and the names they were given in setupSigma() and setupSurfaceSpecies().
    Vector<RefCountedPtr<SurfaceODESolver<1>>> surfaceSolvers;
    Vector<std::string>                        surfaceNames;

    surfaceSolvers.push_back(m_sigmaSolver);
    surfaceNames.push_back("Surface charge");

    for (int i = 0; i < m_surfaceSolvers.size(); i++) {
      surfaceSolvers.push_back(m_surfaceSolvers[i]);
      surfaceNames.push_back("Surface density " + m_physics->getSurfaceSpecies()[i]->getName());
    }

    for (int i = 0; i < surfaceSolvers.size(); i++) {
      const RefCountedPtr<SurfaceODESolver<1>>& solver = surfaceSolvers[i];

      scratch.push_back(RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>()));
      m_amr->allocate(*scratch.back(), m_fluidRealm, m_plasmaPhase, a_lvl, 1, 0);

      DataOps::setValue(*scratch.back(), 0.0);
      DataOps::incr(*scratch.back(),
                    *(solver->getPhi()[a_lvl]),
                    1.0,
                    *m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_lvl]);

      data.push_back(&(*scratch.back()));
      names.push_back("SurfaceODESolver::" + surfaceNames[i] + "::phi");
    }

    DischargeIO::writeCheckpointVariables(a_handle,
                                          "ItoKMC::fluid_realm_gas",
                                          data,
                                          names,
                                          m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_lvl]);
  }

  // Fluid realm, solid phase: the solid-phase potential and the solid species densities and sources.
  if (hasSolid) {
    std::vector<const LevelData<EBCellFAB>*> data;
    std::vector<std::string>                 names;

    scratch.push_back(RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>()));
    MultifluidAlias::aliasMF(*scratch.back(), phase::solid, *(m_fieldSolver->getPotential()[a_lvl]));

    data.push_back(&(*scratch.back()));
    names.push_back("FieldSolver::m_potential(solid)");

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
      names.push_back(solverIt()->getName());

      data.push_back(&(*(solverIt()->getSource()[a_lvl])));
      names.push_back(solverIt()->getName() + "_src");
    }

    DischargeIO::writeCheckpointVariables(a_handle,
                                          "ItoKMC::fluid_realm_solid",
                                          data,
                                          names,
                                          m_amr->getEBISLayout(m_fluidRealm, phase::solid)[a_lvl]);
  }

  // Ito particles.
  if (itoParticles) {
    std::vector<const LayoutData<ParticleSoA<ItoParticle>>*> particles;
    std::vector<std::string>                                 names;

    for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      particles.push_back(&(solverIt()->getParticles(ItoSolver::WhichContainer::Bulk)[a_lvl]));
      names.push_back(solverIt()->getName());
    }

    if (particles.size() > 0) {
      DischargeIO::writeCheckpointParticles(a_handle, "ItoKMC::ito_particles", particles, names);
    }
  }
  else {
    for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      solverIt()->writeCheckpointLevel(a_handle, a_lvl);
    }
  }

  // Photons.
  {
    std::vector<const LayoutData<ParticleSoA<Photon>>*> particles;
    std::vector<std::string>                            names;

    for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      particles.push_back(&(solverIt()->getBulkPhotons()[a_lvl]));
      names.push_back(solverIt()->getName());
    }

    if (particles.size() > 0) {
      DischargeIO::writeCheckpointParticles(a_handle, "ItoKMC::rte_particles", particles, names);
    }
  }
}
#endif

#ifdef CH_USE_HDF5
template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::readCheckpointData(HDF5Handle& a_handle, const int a_lvl) noexcept
{
  CH_TIME("ItoKMCStepper::readCheckpointData");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointData" << endl;
  }

  // Checkpoint files hold the data either in the data sets written by writeCheckpointData, one per realm and phase and
  // one per particle type, or, in older files, in one data set per variable written by the solvers themselves. Each
  // data set is looked up by name, and the solvers read their own data sets when it is missing.
  auto hasDataSet = [&](const std::string& a_name) -> bool {
    return H5Lexists(a_handle.groupID(), a_name.c_str(), H5P_DEFAULT) > 0;
  };

  std::string itoCheckpointing;

  ParmParse ppIto("ItoSolver");
  ppIto.get("checkpointing", itoCheckpointing);

  const bool itoParticles = itoCheckpointing == "particles";
  const bool hasSolid     = !(m_amr->getEBIndexSpace(phase::solid).isNull());

  // A checkpoint written without surface species has no data for them; readCheckpointHeader() has already
  // warned about it. Likewise for the solid species.
  const bool readSurfaceSpecies = m_checkpointSurfaceSpecies == m_surfaceSolvers.size();
  const int  numSolidSpecies    = m_cdrSolid->getSolvers().size();
  const bool readSolidSpecies   = m_checkpointSolidSpecies == numSolidSpecies;

  if (!readSolidSpecies) {
    if (m_checkpointSolidSpecies != 0) {
      MayDay::Error("ItoKMCStepper::readCheckpointData -- checkpoint file has a different number of solid species "
                    "than the physics model");
    }
    else if (a_lvl == 0) {
      MayDay::Warning("ItoKMCStepper::readCheckpointData -- checkpoint file has no solid species, setting the solid "
                      "species densities to zero.");
    }
  }

  if (!readSurfaceSpecies) {
    for (int i = 0; i < m_surfaceSolvers.size(); i++) {
      DataOps::setValue(*(m_surfaceSolvers[i]->getPhi())[a_lvl], 0.0);
    }
  }

  if (!readSolidSpecies) {
    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      DataOps::setValue(*(solverIt()->getPhi())[a_lvl], 0.0);
      DataOps::setValue(*(solverIt()->getSource())[a_lvl], 0.0);
    }
  }

  // Particle realm, plasma phase.
  if (hasDataSet("ItoKMC::particle_realm_gas:datatype=0")) {
    std::vector<LevelData<EBCellFAB>*> data;
    std::vector<std::string>           names;

    if (itoParticles) {
      for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
        names.push_back(solverIt()->getName());
      }
    }

    for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
      names.push_back(solverIt()->getName());
    }

    if (data.size() > 0) {
      DischargeIO::readCheckpointVariables(a_handle,
                                           "ItoKMC::particle_realm_gas",
                                           data,
                                           names,
                                           m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[a_lvl]);
    }

    if (itoParticles) {
      std::vector<LayoutData<ParticleSoA<ItoParticle>>*> particles;
      std::vector<std::string>                           particleNames;

      for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        particles.push_back(&(solverIt()->getParticles(ItoSolver::WhichContainer::Bulk)[a_lvl]));
        particleNames.push_back(solverIt()->getName());
      }

      if (particles.size() > 0) {
        DischargeIO::readCheckpointParticles(a_handle, "ItoKMC::ito_particles", particles, particleNames);
      }
    }
    else {
      for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        solverIt()->readCheckpointLevel(a_handle, a_lvl);
      }
    }

    std::vector<LayoutData<ParticleSoA<Photon>>*> photons;
    std::vector<std::string>                      photonNames;

    for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      photons.push_back(&(solverIt()->getBulkPhotons()[a_lvl]));
      photonNames.push_back(solverIt()->getName());
    }

    if (photons.size() > 0) {
      DischargeIO::readCheckpointParticles(a_handle, "ItoKMC::rte_particles", photons, photonNames);
    }
  }
  else {
    for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      solverIt()->readCheckpointLevel(a_handle, a_lvl);
    }

    for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      solverIt()->readCheckpointLevel(a_handle, a_lvl);
    }
  }

  // Fluid realm, plasma phase.
  if (hasDataSet("ItoKMC::fluid_realm_gas:datatype=0")) {
    std::vector<LevelData<EBCellFAB>*> data;
    std::vector<std::string>           names;

    for (CdrIterator<CdrSolver> solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
      names.push_back(solverIt()->getName());

      data.push_back(&(*(solverIt()->getSource()[a_lvl])));
      names.push_back(solverIt()->getName() + "_src");
    }

    LevelData<EBCellFAB> potentialGas;
    MultifluidAlias::aliasMF(potentialGas, phase::gas, *(m_fieldSolver->getPotential()[a_lvl]));

    data.push_back(&potentialGas);
    names.push_back("FieldSolver::m_potential(gas)");

    // The surface solvers and the names they were given in setupSigma() and setupSurfaceSpecies().
    Vector<RefCountedPtr<SurfaceODESolver<1>>> surfaceSolvers;
    Vector<std::string>                        surfaceNames;

    surfaceSolvers.push_back(m_sigmaSolver);
    surfaceNames.push_back("Surface charge");

    if (readSurfaceSpecies) {
      for (int i = 0; i < m_surfaceSolvers.size(); i++) {
        surfaceSolvers.push_back(m_surfaceSolvers[i]);
        surfaceNames.push_back("Surface density " + m_physics->getSurfaceSpecies()[i]->getName());
      }
    }

    Vector<RefCountedPtr<LevelData<EBCellFAB>>> scratch;

    for (int i = 0; i < surfaceSolvers.size(); i++) {
      scratch.push_back(RefCountedPtr<LevelData<EBCellFAB>>(new LevelData<EBCellFAB>()));
      m_amr->allocate(*scratch.back(), m_fluidRealm, m_plasmaPhase, a_lvl, 1, 0);

      data.push_back(&(*scratch.back()));
      names.push_back("SurfaceODESolver::" + surfaceNames[i] + "::phi");
    }

    DischargeIO::readCheckpointVariables(a_handle,
                                         "ItoKMC::fluid_realm_gas",
                                         data,
                                         names,
                                         m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_lvl]);

    for (int i = 0; i < surfaceSolvers.size(); i++) {
      EBAMRIVData& phi = surfaceSolvers[i]->getPhi();

      DataOps::setValue(*phi[a_lvl], 0.0);
      DataOps::incr(*phi[a_lvl], *scratch[i], 1.0, *m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_lvl]);
    }
  }
  else {
    for (CdrIterator<CdrSolver> solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      solverIt()->readCheckpointLevel(a_handle, a_lvl);
    }

    m_fieldSolver->readCheckpointLevel(a_handle, a_lvl);
    m_sigmaSolver->readCheckpointLevel(a_handle, a_lvl);

    if (readSurfaceSpecies) {
      for (int i = 0; i < m_surfaceSolvers.size(); i++) {
        m_surfaceSolvers[i]->readCheckpointLevel(a_handle, a_lvl);
      }
    }
  }

  // Fluid realm, solid phase. The solid-phase potential of older files was read by the field solver above.
  if (hasSolid && hasDataSet("ItoKMC::fluid_realm_solid:datatype=0")) {
    std::vector<LevelData<EBCellFAB>*> data;
    std::vector<std::string>           names;

    LevelData<EBCellFAB> potentialSolid;
    MultifluidAlias::aliasMF(potentialSolid, phase::solid, *(m_fieldSolver->getPotential()[a_lvl]));

    data.push_back(&potentialSolid);
    names.push_back("FieldSolver::m_potential(solid)");

    if (readSolidSpecies) {
      for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
        data.push_back(&(*(solverIt()->getPhi()[a_lvl])));
        names.push_back(solverIt()->getName());

        data.push_back(&(*(solverIt()->getSource()[a_lvl])));
        names.push_back(solverIt()->getName() + "_src");
      }
    }

    DischargeIO::readCheckpointVariables(a_handle,
                                         "ItoKMC::fluid_realm_solid",
                                         data,
                                         names,
                                         m_amr->getEBISLayout(m_fluidRealm, phase::solid)[a_lvl]);
  }
  else if (readSolidSpecies) {
    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      solverIt()->readCheckpointLevel(a_handle, a_lvl);
    }
  }
}
#endif

template <typename I, typename C, typename R, typename F>
int
ItoKMCStepper<I, C, R, F>::getNumberOfPlotVariables() const noexcept
{
  CH_TIME("ItoKMCStepper::getNumberOfPlotVariables");
  if (m_verbosity > 5) {
    pout() << m_name + "::getNumberOfPlotVariables" << endl;
  }

  int numComp = 0;

  // Ito solver variables.
  for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    numComp += solverIt()->getNumberOfPlotVariables();
  }

  // Cdr solver variables
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    numComp += solverIt()->getNumberOfPlotVariables();
  }

  // Solid species densities.
  numComp += m_cdrSolid->getSolvers().size();

  // RTE solver variables.
  for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    numComp += solverIt()->getNumberOfPlotVariables();
  }

  // Field solver variables.
  numComp += m_fieldSolver->getNumberOfPlotVariables();

  // Surface charge solver variables.
  numComp += m_sigmaSolver->getNumberOfPlotVariables();

  // Surface species variables.
  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    numComp += m_surfaceSolvers[i]->getNumberOfPlotVariables();
  }

  // Conductivity
  if (m_plotConductivity) {
    numComp += 1;
  }

  // Current density.
  if (m_plotCurrentDensity) {
    numComp += SpaceDim;
  }

  // Number of particles per patch
  if (m_plotParticlesPerPatch) {
    numComp += 1;
  }

  // Physics plot variables
  numComp += m_physics->getNumberOfPlotVariables();

  return numComp;
}

template <typename I, typename C, typename R, typename F>
Vector<std::string>
ItoKMCStepper<I, C, R, F>::getPlotVariableNames() const noexcept
{
  CH_TIME("ItoKMCStepper::getPlotVariableNames");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPlotVariableNames" << endl;
  }

  Vector<std::string> plotVarNames;

  plotVarNames.append(m_fieldSolver->getPlotVariableNames());
  plotVarNames.append(m_sigmaSolver->getPlotVariableNames());

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    plotVarNames.append(m_surfaceSolvers[i]->getPlotVariableNames());
  }

  for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    plotVarNames.append(solverIt()->getPlotVariableNames());
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    plotVarNames.append(solverIt()->getPlotVariableNames());
  }

  for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
    plotVarNames.push_back(solverIt()->getName() + " phi");
  }

  for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    plotVarNames.append(solverIt()->getPlotVariableNames());
  }

  // Write the conductivity to the output
  if (m_plotConductivity) {
    plotVarNames.push_back("Conductivity");
  }

  // Write the current to the output
  if (m_plotCurrentDensity) {
    plotVarNames.push_back("x-J");
    plotVarNames.push_back("y-J");
    if (SpaceDim == 3) {
      plotVarNames.push_back("z-J");
    }
  }

  // Write the number of particles per patch
  if (m_plotParticlesPerPatch) {
    plotVarNames.push_back("Particles per patch");
  }

  // Physics plot variable names
  plotVarNames.append(m_physics->getPlotVariableNames());

  return plotVarNames;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writePlotData(LevelData<EBCellFAB>& a_output,
                                         int&                  a_icomp,
                                         const std::string&    a_outputRealm,
                                         const int             a_level) const noexcept
{
  CH_TIME("ItoKMCStepper::writePlotData");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotData" << endl;
  }

  // Poisson solver copies over its output data
  m_fieldSolver->writePlotData(a_output, a_icomp, a_outputRealm, a_level);

  // Surface charge solver writes
  m_sigmaSolver->writePlotData(a_output, a_icomp, a_outputRealm, a_level);

  // Surface species solvers write
  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->writePlotData(a_output, a_icomp, a_outputRealm, a_level);
  }

  // Ito solvers copy their output data
  for (ItoIterator<ItoSolver> solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->writePlotData(a_output, a_icomp, a_outputRealm, a_level);
  }

  // Cdr solvers output their data
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->writePlotData(a_output, a_icomp, a_outputRealm, a_level);
  }

  // Solid species densities. Without solid species there may be no solid phase at all, so its layouts are not read.
  if (m_cdrSolid->getSolvers().size() > 0) {
    this->writeSolidPlotData(a_output, a_icomp, a_outputRealm, a_level);
  }

  // RTE solvers copy their output data
  for (RtIterator<McPhoto> solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->writePlotData(a_output, a_icomp, a_outputRealm, a_level);
  }

  // Write the conductivity to the output
  if (m_plotConductivity) {
    this->writeData(a_output, a_icomp, m_conductivityCell, a_outputRealm, a_level, false, true);
  }

  // Write the current to the output
  if (m_plotCurrentDensity) {
    this->writeData(a_output, a_icomp, m_currentDensity, a_outputRealm, a_level, false, true);
  }

  // Write the number of particles per patch
  if (m_plotParticlesPerPatch) {
    this->writeNumberOfParticlesPerPatch(a_output, a_icomp, a_outputRealm, a_level);
  }

  // Write physics plot variables
  if (m_physics->getNumberOfPlotVariables() > 0) {
    this->writeData(a_output, a_icomp, m_physicsPlotVariables, a_outputRealm, a_level, false, true);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writeData(LevelData<EBCellFAB>& a_output,
                                     int&                  a_comp,
                                     const EBAMRCellData&  a_data,
                                     const std::string     a_outputRealm,
                                     const int             a_level,
                                     const bool            a_interpToCentroids,
                                     const bool            a_interpGhost) const noexcept

{
  CH_TIMERS("ItoKMCStepper::writeData");
  CH_TIMER("ItoKMCStepper::writeData::allocate", t1);
  CH_TIMER("ItoKMCStepper::writeData::local_copy", t2);
  CH_TIMER("ItoKMCStepper::writeData::interp_ghost", t3);
  CH_TIMER("ItoKMCStepper::writeData::interp_centroid", t4);
  CH_TIMER("ItoKMCStepper::writeData::final_copy", t5);
  if (m_verbosity > 5) {
    pout() << m_name + "::writeData" << endl;
  }

  // Number of components we are working with.
  const int numComp = a_data[a_level]->nComp();

  // Component ranges that we copy to/from.
  const Interval srcInterv(0, numComp - 1);
  const Interval dstInterv(a_comp, a_comp + numComp - 1);

  CH_START(t1);
  Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(a_data.getRealm(),
                                                                   m_plasmaPhase,
                                                                   a_level,
                                                                   numComp,
                                                                   m_amr->getNumberOfGhostCells());
  CH_STOP(t1);

  CH_START(t2);
  m_amr->copyData(*scratch, *a_data[a_level], a_level, a_data.getRealm(), a_data.getRealm());
  CH_STOP(t2);

  // Interpolate ghost cells
  CH_START(t3);
  if (a_level > 0 && a_interpGhost) {
    m_amr->interpGhost(scratch, *a_data[a_level - 1], a_level, a_data.getRealm(), m_plasmaPhase);
  }
  CH_STOP(t3);

  CH_START(t4);
  if (a_interpToCentroids) {
    m_amr->interpToCentroids(scratch, a_data.getRealm(), m_plasmaPhase, a_level);
  }
  CH_STOP(t4);

  DataOps::setCoveredValue(scratch, *m_amr->getCoveredCells(a_data.getRealm(), m_plasmaPhase)[a_level], 0.0);

  CH_START(t5);
  m_amr->copyData(a_output,
                  *scratch,
                  a_level,
                  a_outputRealm,
                  a_data.getRealm(),
                  dstInterv,
                  srcInterv,
                  CopyStrategy::ValidGhost,
                  CopyStrategy::ValidGhost);
  CH_STOP(t5);

  a_comp += numComp;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::writeNumberOfParticlesPerPatch(LevelData<EBCellFAB>& a_output,
                                                          int&                  a_icomp,
                                                          const std::string     a_outputRealm,
                                                          const int             a_level) const noexcept
{
  CH_TIME("ItoKMCStepper::writeNumberOfParticlesPerPatch");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeNumberOfParticlesPerPatch" << endl;
  }

  Scratch<EBAMRCellData> particleScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                               m_plasmaPhase,
                                                                               1,
                                                                               m_amr->getNumberOfGhostCells());

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  // The scratch has one component, and only this level is written out.
  DataOps::setValue(*(*particleScratch1)[a_level], 0.0);

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const ParticleContainer<ItoParticle>& particles = solverIt()->getParticles(ItoSolver::WhichContainer::Bulk);

    const DisjointBoxLayout& dbl = m_amr->getGrids(m_particleRealm)[a_level];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      (*(*particleScratch1)[a_level])[din] += particles[a_level][din].size();
    }
  }

  m_amr->copyData(a_output,
                  *(*particleScratch1)[a_level],
                  a_level,
                  a_outputRealm,
                  m_particleRealm,
                  Interval(a_icomp, a_icomp),
                  Interval(0, 0));

  a_icomp += 1;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::synchronizeSolverTimes");
  if (m_verbosity > 5) {
    pout() << m_name + "::synchronizeSolverTimes" << endl;
  }

  m_timeStep = a_step;
  m_time     = a_time;
  m_dt       = a_dt;

  m_ito->setTime(a_step, a_time, a_dt);
  m_fieldSolver->setTime(a_step, a_time, a_dt);
  m_rte->setTime(a_step, a_time, a_dt);
  m_sigmaSolver->setTime(a_step, a_time, a_dt);

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->setTime(a_step, a_time, a_dt);
  }

  m_cdrSolid->setTime(a_step, a_time, a_dt);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::printStepReport() noexcept
{
  CH_TIME("ItoKMCStepper::printStepReport");
  if (m_verbosity > 5) {
    pout() << m_name + "::printStepReport" << endl;
  }

  const unsigned long long localParticlesBulk    = m_ito->getNumParticles(ItoSolver::WhichContainer::Bulk, true);
  const unsigned long long globalParticlesBulk   = m_ito->getNumParticles(ItoSolver::WhichContainer::Bulk, false);
  const unsigned long long localParticlesEB      = m_ito->getNumParticles(ItoSolver::WhichContainer::EB, true);
  const unsigned long long globalParticlesEB     = m_ito->getNumParticles(ItoSolver::WhichContainer::EB, false);
  const unsigned long long localParticlesDomain  = m_ito->getNumParticles(ItoSolver::WhichContainer::Domain, true);
  const unsigned long long globalParticlesDomain = m_ito->getNumParticles(ItoSolver::WhichContainer::Domain, false);
  const unsigned long long localParticlesSource  = m_ito->getNumParticles(ItoSolver::WhichContainer::Source, true);
  const unsigned long long globalParticlesSource = m_ito->getNumParticles(ItoSolver::WhichContainer::Source, false);

  Real avgParticles = 0.0;
  Real stdDev       = 0.0;

  Real minParticles = 0.0;
  Real maxParticles = 0.0;

  int minRank = 0;
  int maxRank = 0;

  this->getParticleStatistics(avgParticles, stdDev, minParticles, maxParticles, minRank, maxRank);

  Real maxDensity = -std::numeric_limits<Real>::max();
  Real minDensity = +std::numeric_limits<Real>::max();

  std::string maxSolver = "invalid solver";
  std::string minSolver = "invalid solver";

  this->getMaxMinRelativeItoDensity(maxDensity, minDensity, maxSolver, minSolver);
  this->getMaxMinRelativeCDRDensity(maxDensity, minDensity, maxSolver, minSolver);

  std::string str;
  switch (m_timeCode) {
  case TimeCode::Physics: {
    str = "dt restricted by 'Physics'";

    break;
  }
  case TimeCode::AdvectionIto: {
    str = "dt restricted by 'Advection (Ito)'";

    break;
  }
  case TimeCode::DiffusionIto: {
    str = "dt restricted by 'Diffusion (Ito)'";

    break;
  }
  case TimeCode::AdvectionDiffusionIto: {
    str = "dt restricted by 'AdvectionDiffusion (Ito)'";

    break;
  }
  case TimeCode::AdvectionDiffusionCDR: {
    str = "dt restricted by 'AdvectionDiffusion (CDR)'";

    break;
  }
  case TimeCode::RelaxationTime: {
    str = "dt restricted by 'Relaxation time'";

    break;
  }
  case TimeCode::Hardcap: {
    str = "dt restricted by 'Hardcap'";

    break;
  }
  default: {
    str = "dt restricted by 'Unspecified'";

    break;
  }
  }

  // Calculate the charge
  const Real Qplus = this->computeQplus();
  const Real Qminu = this->computeQminu();
  const Real Qsurf = this->computeQsurf();

  Real Qsolid = 0.0;

  for (int i = 0; i < m_cdrSolid->getSolvers().size(); i++) {
    Qsolid += this->computeQsolid(i);
  }

  const Real Qtot = Qplus + Qminu + Qsurf + Qsolid;

  // Print the step report.

  //clang-format off
  const std::string whitespace = "                                   ";
  pout() << "                                   " + str << endl;
  pout() << whitespace + "Emax        = " << m_maxReducedField << " (Td)" << endl
         << whitespace + "Max n/N     = " << maxDensity << " (" << maxSolver << ")" << endl
         << whitespace + "Qplus       = " << Qplus << endl
         << whitespace + "Qminu       = " << Qminu << endl
         << whitespace + "Qsurf       = " << Qsurf << endl
         << whitespace + "Qtot        = " << Qtot << endl
         << whitespace + "CFL (Ito)   = " << m_dt / m_particleAdvectionDiffusionDt << endl
         << whitespace + "CFL (CDR)   = " << m_dt / m_fluidAdvectionDiffusionDt << endl
         << whitespace + "dt/dt_relax = " << m_dt / m_relaxationTime << endl
         << whitespace + "#Particles  = " << DischargeIO::numberFmt(localParticlesBulk) << " ("
         << DischargeIO::numberFmt(globalParticlesBulk) << ")" << endl
         << whitespace + "#EB part.   = " << DischargeIO::numberFmt(localParticlesEB) << " ("
         << DischargeIO::numberFmt(globalParticlesEB) << ")" << endl
         << whitespace + "#Dom. part. = " << DischargeIO::numberFmt(localParticlesDomain) << " ("
         << DischargeIO::numberFmt(globalParticlesDomain) << ")" << endl
         << whitespace + "#Src. part. = " << DischargeIO::numberFmt(localParticlesSource) << " ("
         << DischargeIO::numberFmt(globalParticlesSource) << ")" << endl
         << whitespace + "#Min part.  = " << minParticles << " (on rank = " << minRank << ")" << endl
         << whitespace + "#Max part.  = " << maxParticles << " (on rank = " << maxRank << ")" << endl
         << whitespace + "#Avg. part. = " << avgParticles << endl
         << whitespace + "#Dev. part. = " << stdDev << " (" << 100. * stdDev / avgParticles << "%)" << endl;
  //clang-format on

  // Breakdown of the surface charge into the surface species, and the part that no surface species accounts for.
  if (m_surfaceSolvers.size() > 0) {
    const Vector<RefCountedPtr<CdrSpecies>>& surfaceSpecies = m_physics->getSurfaceSpecies();

    Real Qassigned = 0.0;

    for (int i = 0; i < m_surfaceSolvers.size(); i++) {
      const Real Qspecies = this->computeQsurfSpecies(i);

      pout() << whitespace + "Qsurf(" + surfaceSpecies[i]->getName() + ") = " << Qspecies << endl;

      Qassigned += Qspecies;
    }

    pout() << whitespace + "Qsurf(unassigned) = " << Qsurf - Qassigned << endl;
  }

  // Charge held by the solid species. It is part of Qtot.
  if (m_cdrSolid->getSolvers().size() > 0) {
    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      pout() << whitespace + "Qsolid(" + solverIt()->getName() + ") = " << this->computeQsolid(solverIt.index())
             << endl;
    }

    pout() << whitespace + "Qsolid      = " << Qsolid << endl;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::getMaxMinRelativeItoDensity(Real&        a_maxDensity,
                                                       Real&        a_minDensity,
                                                       std::string& a_maxSolver,
                                                       std::string& a_minSolver) const noexcept
{
  CH_TIME("ItoKMCStepper::getMaxMinDensity(Realx2, std::string2x)");
  if (m_verbosity > 5) {
    pout() << m_name + "::getMaxMinDensity(Realx2, std::string2x)" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  EBAMRCellData& tmp = *fluidScratch1;

  // Go through each solver and find the max/min values.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<ItoSolver>&  solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();
    const int                        Z       = species->getChargeNumber();

    if (Z != 0) {
      Real curMin = std::numeric_limits<Real>::max();
      Real curMax = -std::numeric_limits<Real>::max();

      // Ito solvers might be defined on a separate realm, so we have to copy the data over
      // before dividing by the neutral density
      const Interval dstInterv = Interval(0, 0);
      const Interval srcInterv = Interval(0, 0);

      m_amr->copyData(tmp, solverIt()->getPhi(), dstInterv, srcInterv);

      DataOps::divideFallback(tmp, m_neutralDensity, 0.0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));
      DataOps::getMaxMin(curMax, curMin, tmp, 0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

      if (curMax > a_maxDensity) {
        a_maxDensity = curMax;
        a_maxSolver  = solver->getName();
      }

      if (curMin < a_minDensity) {
        a_minDensity = curMin;
        a_minSolver  = solver->getName();
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::getMaxMinRelativeCDRDensity(Real&        a_maxDensity,
                                                       Real&        a_minDensity,
                                                       std::string& a_maxSolver,
                                                       std::string& a_minSolver) const noexcept
{
  CH_TIME("ItoKMCStepper::getMaxMinRelativeCDRDensity(Realx2, std::string2x)");
  if (m_verbosity > 5) {
    pout() << m_name + "::getMaxMinRelativeCDRDensity(Realx2, std::string2x)" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  EBAMRCellData& tmp = *fluidScratch1;

  // Go through each solver and find the max/min values.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();
    const int                        Z       = species->getChargeNumber();

    if (Z != 0) {
      Real curMin = std::numeric_limits<Real>::max();
      Real curMax = -std::numeric_limits<Real>::max();

      // Copy the data over to a temporary holder before dividing by the neutral density
      const Interval dstInterv = Interval(0, 0);
      const Interval srcInterv = Interval(0, 0);

      m_amr->copyData(tmp, solverIt()->getPhi(), dstInterv, srcInterv);

      DataOps::divideFallback(tmp, m_neutralDensity, 0.0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));
      DataOps::getMaxMin(curMax, curMin, tmp, 0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

      if (curMax > a_maxDensity) {
        a_maxDensity = curMax;
        a_maxSolver  = solver->getName();
      }

      if (curMin < a_minDensity) {
        a_minDensity = curMin;
        a_minSolver  = solver->getName();
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::getParticleStatistics(Real& a_avgParticles,
                                                 Real& a_sigma,
                                                 Real& a_minParticles,
                                                 Real& a_maxParticles,
                                                 int&  a_minRank,
                                                 int&  a_maxRank)
{
  CH_TIME("ItoKMCStepper::getParticleStatistics");
  if (m_verbosity > 5) {
    pout() << m_name + "::getParticleStatistics" << endl;
  }

  // TLDR: We compute the number of particles, the standard deviation of the number of particles, as well
  //       as the ranks having the smallest/largest number of particles.

  const Real numParticles = 1.0 * m_ito->getNumParticles(ItoSolver::WhichContainer::Bulk, true);

  const std::pair<Real, int> minParticles = ParallelOps::minRank(numParticles);
  const std::pair<Real, int> maxParticles = ParallelOps::maxRank(numParticles);

  a_avgParticles = ParallelOps::average(numParticles);
  a_sigma        = ParallelOps::standardDeviation(numParticles);

  a_minParticles = minParticles.first;
  a_maxParticles = maxParticles.first;

  a_minRank = minParticles.second;
  a_maxRank = maxParticles.second;
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeDt()
{
  CH_TIME("ItoKMCStepper::computeDt");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDt" << endl;
  }

  Timer timer(m_name + "::computeDt");

  Real dt = std::numeric_limits<Real>::max();

  const Real maxGrowthDt = m_prevDt > 0.0 ? m_prevDt * m_maxGrowthDt : dt;
  const Real minShrinkDt = m_prevDt > 0.0 ? m_prevDt / m_maxShrinkDt : 0.0;

  if (m_timeStep == 0) {
    this->computeDummyPhysicsDt();
  }

  // Compute various time steps.
  timer.startEvent("Advection (Ito)");
  m_particleAdvectionDt = m_ito->computeAdvectiveDt();
  timer.stopEvent("Advection (Ito)");

  timer.startEvent("Diffusion (Ito)");
  m_particleDiffusionDt = m_ito->computeDiffusiveDt();
  timer.stopEvent("Diffusion (Ito)");

  timer.startEvent("AdvectionDiffusion (Ito)");
  m_particleAdvectionDiffusionDt = m_ito->computeDt();
  timer.stopEvent("AdvectionDiffusion (Ito)");

  timer.startEvent("AdvectionDiffusion (CDR)");
  m_fluidAdvectionDiffusionDt = m_cdr->computeAdvectionDiffusionDt();

  // The solid species are advanced explicitly, so they also restrict the time step.
  if (m_cdrSolid->getSolvers().size() > 0) {
    this->computeSolidTransportCoefficients();

    m_fluidAdvectionDiffusionDt = std::min(m_fluidAdvectionDiffusionDt, m_cdrSolid->computeAdvectionDiffusionDt());
  }
  timer.stopEvent("AdvectionDiffusion (CDR)");

  timer.startEvent("Relaxation");
  m_relaxationTime = this->computeRelaxationTime();
  timer.stopEvent("Relaxation");

  const bool hasParticleAdvectionDt          = m_particleAdvectionDt < std::numeric_limits<Real>::max();
  const bool hasParticleDiffusionDt          = m_particleDiffusionDt < std::numeric_limits<Real>::max();
  const bool hasParticleAdvectionDiffusionDt = m_particleAdvectionDiffusionDt < std::numeric_limits<Real>::max();

  if (m_maxParticleAdvectionCFL * m_particleAdvectionDt < dt) {
    dt         = m_maxParticleAdvectionCFL * m_particleAdvectionDt;
    m_timeCode = TimeCode::AdvectionIto;
  }

  if (m_maxParticleDiffusionCFL * m_particleDiffusionDt < dt) {
    dt         = m_maxParticleDiffusionCFL * m_particleDiffusionDt;
    m_timeCode = TimeCode::DiffusionIto;
  }

  if (m_maxParticleAdvectionDiffusionCFL * m_particleAdvectionDiffusionDt < dt) {
    dt         = m_maxParticleAdvectionDiffusionCFL * m_particleAdvectionDiffusionDt;
    m_timeCode = TimeCode::AdvectionDiffusionIto;
  }

  if (std::min(m_fluidAdvectionDiffusionCFL, 0.9) * m_fluidAdvectionDiffusionDt < dt) {
    dt         = std::min(m_fluidAdvectionDiffusionCFL, 0.9) * m_fluidAdvectionDiffusionDt;
    m_timeCode = TimeCode::AdvectionDiffusionCDR;
  }

  if (m_relaxTimeFactor * m_relaxationTime < dt) {
    dt         = m_relaxTimeFactor * m_relaxationTime;
    m_timeCode = TimeCode::RelaxationTime;
  }

  if (m_physicsDtFactor * m_physicsDt < dt) {
    dt         = m_physicsDtFactor * m_physicsDt;
    m_timeCode = TimeCode::Physics;
  }

  if ((dt < m_minParticleAdvectionCFL * m_particleAdvectionDt) && hasParticleAdvectionDt) {
    dt         = m_minParticleAdvectionCFL * m_particleAdvectionDt;
    m_timeCode = TimeCode::AdvectionIto;
  }

  if ((dt < m_minParticleDiffusionCFL * m_particleDiffusionDt) && hasParticleDiffusionDt) {
    dt         = m_minParticleDiffusionCFL * m_particleDiffusionDt;
    m_timeCode = TimeCode::DiffusionIto;
  }

  if ((dt < m_minParticleAdvectionDiffusionCFL * m_particleAdvectionDiffusionDt) && hasParticleAdvectionDiffusionDt) {
    dt         = m_minParticleAdvectionDiffusionCFL * m_particleAdvectionDiffusionDt;
    m_timeCode = TimeCode::AdvectionDiffusionIto;
  }

  if (dt > maxGrowthDt) {
    dt = maxGrowthDt;
  }

  if (dt < minShrinkDt) {
    dt = minShrinkDt;
  }

  if (m_minDt > dt) {
    dt         = m_minDt;
    m_timeCode = TimeCode::Hardcap;
  }

  if (m_maxDt < dt) {
    dt         = m_maxDt;
    m_timeCode = TimeCode::Hardcap;
  }

  if (m_profile) {
    timer.eventReport(pout(), false);
  }

  return dt;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::registerRealms() noexcept
{
  CH_TIME("ItoKMCStepper::registerRealms");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerRealms" << endl;
  }

  // TLDR: If using dual grid then m_particleRealm != m_fluidRealm and we'll have two realms.
  m_amr->registerRealm(m_fluidRealm);
  m_amr->registerRealm(m_particleRealm);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::registerOperators() noexcept
{
  CH_TIME("ItoKMCStepper::registerOperators");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators" << endl;
  }

  m_ito->registerOperators();
  m_cdr->registerOperators();
  m_fieldSolver->registerOperators();
  m_rte->registerOperators();
  m_sigmaSolver->registerOperators();

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->registerOperators();
  }

  m_cdrSolid->registerOperators();

  // Required for non-cell-based particle mergers.
  m_amr->registerParticleGhostMask(m_particleRealm, 1);

  // The stepper's own solid-phase charge deposits use CIC with Halo.
  m_amr->registerParticleDeposition(m_particleRealm, DepositionType::CIC, CoarseFineDeposition::Halo);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::prePlot() noexcept
{
  CH_TIME("ItoKMCStepper::prePlot");
  if (m_verbosity > 5) {
    pout() << m_name + "::prePlot" << endl;
  }

  const int numPhysicsPlotVars = m_physics->getNumberOfPlotVariables();

  if (numPhysicsPlotVars > 0) {
    m_amr->allocate(m_physicsPlotVariables, m_fluidRealm, m_plasmaPhase, numPhysicsPlotVars);

    this->computePhysicsPlotVariables(m_physicsPlotVariables);
  }

  if (m_plotCurrentDensity) {
    m_amr->allocate(m_currentDensity, m_fluidRealm, m_plasmaPhase, SpaceDim);

    this->computeCurrentDensity(m_currentDensity);
  }

  // Filled by the time stepper, which knows the conductivity of its field solve.
  if (m_plotConductivity) {
    m_amr->allocate(m_conductivityCell, m_fluidRealm, m_plasmaPhase, 1);
  }

  m_ito->depositParticles();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::postPlot() noexcept
{
  CH_TIME("ItoKMCStepper::postPlot");
  if (m_verbosity > 5) {
    pout() << m_name + "::postPlot" << endl;
  }

  m_physicsPlotVariables.clear();
  m_conductivityCell.clear();
  m_currentDensity.clear();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::preRegrid(const int a_lmin, const int a_oldFinestLevel) noexcept
{
  CH_TIME("ItoKMCStepper::preRegrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  // If we are load balancing then we need to store the number of particles per cell on the old grids. This
  // will be used to estimate computational loads on the new grids.
  //
  // ORDERING: this must stay ahead of m_ito->preRegrid() below. That call extracts the bulk particles
  // into the solver's reduced regrid holder and leaves the ItoParticle container empty, so reading
  // getParticles(Bulk) afterwards would deposit nothing and every load would come back zero -- which
  // produces a perfectly valid, perfectly unbalanced layout rather than an error.
  if (m_loadBalanceParticles) {
    Vector<RefCountedPtr<ItoSolver>> lbSolvers = this->getLoadBalanceSolvers();

    m_loadBalancePPC.resize(lbSolvers.size());

    // Allocate and compute number of computational particles per cell.
    for (int i = 0; i < lbSolvers.size(); i++) {
      m_amr->allocate(m_loadBalancePPC[i], m_particleRealm, m_plasmaPhase, 1);

      EBAMRCellData&                        compPPC   = m_loadBalancePPC[i];
      const ParticleContainer<ItoParticle>& particles = lbSolvers[i]->getParticles(ItoSolver::WhichContainer::Bulk);

      ParticleOps::getComputationalParticlesPerCell(compPPC, particles);
    }
  }

  // Release some unnecessary storage.
  m_electricFieldParticle.clear();
  m_electricFieldFluid.clear();

  m_electricFieldParticle.clear();
  m_electricFieldFluid.clear();

  for (int i = 0; i < numCdrSpecies; i++) {
    m_cdrMobilities[i].clear();
    m_cdrProducts[i]->clearParticles();
  }

  for (int i = 0; i < numItoSpecies; i++) {
    m_secondaryParticles[i]->clearParticles();
  }
  for (int i = 0; i < numPhotonSpecies; i++) {
    m_secondaryPhotons[i]->clearParticles();
  }

  // Put solvers in pre-regrid mode.
  m_ito->preRegrid(a_lmin, a_oldFinestLevel);
  m_cdr->preRegrid(a_lmin, a_oldFinestLevel);
  m_fieldSolver->preRegrid(a_lmin, a_oldFinestLevel);
  m_rte->preRegrid(a_lmin, a_oldFinestLevel);
  m_sigmaSolver->preRegrid(a_lmin, a_oldFinestLevel);

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->preRegrid(a_lmin, a_oldFinestLevel);
  }

  m_cdrSolid->preRegrid(a_lmin, a_oldFinestLevel);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) noexcept
{
  CH_TIME("ItoKMCStepper::regrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid" << endl;
  }

  this->allocateInternals();

  m_ito->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_cdr->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_fieldSolver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_rte->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_sigmaSolver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  for (int i = 0; i < m_surfaceSolvers.size(); i++) {
    m_surfaceSolvers[i]->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  }

  m_cdrSolid->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  // The regrid super-particle merge now runs inside ItoSolver::regrid(), on the reduced particles and
  // before they are rebuilt as ItoParticles -- which is the whole point: the de-refinement pile-up is
  // merged away while it is still 53 B per particle. See ItoSolver.regrid_superparticles.

  // Redeposit particles and update the electric field on the new mesh.
  m_ito->depositParticles();

  const bool converged = this->solvePoisson();
  if (!converged) {
    const std::string err = "ItoKMCStepper::regrid - Poisson solve did not converge after regrid!!!";

    if (m_abortOnFailure) {
      MayDay::Error(err.c_str());
    }
    else {
      MayDay::Warning(err.c_str());
    }
  }

  this->computeDriftVelocities();
  this->computeDiffusionCoefficients();

  this->fillNeutralDensity();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::postRegrid() noexcept
{
  CH_TIME("ItoKMCStepper::postRegrid");

  if (m_loadBalanceParticles) {
    for (int i = 0; i < m_loadBalancePPC.size(); i++) {
      m_amr->deallocate(m_loadBalancePPC[i]);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setVoltage(const std::function<Real(const Real a_time)>& a_voltage) noexcept
{
  CH_TIME("ItoKMCStepper::setVoltage");
  if (m_verbosity > 5) {
    pout() << m_name + "::setVoltage" << endl;
  }

  m_voltage = a_voltage;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fillNeutralDensity() noexcept
{
  CH_TIME("ItoKMCStepper::fillNeutralDensity");
  if (m_verbosity > 5) {
    pout() << m_name + "::fillNeutralDensity" << endl;
  }

  DataOps::setValue(m_neutralDensity, std::numeric_limits<Real>::max());

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_fluidRealm)[lvl];
    const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const Real               dx     = m_amr->getDx()[lvl];
    const RealVect           probLo = m_amr->getProbLo();

    const int nbox = dit.size();

    CH_assert(!(m_neutralDensity[lvl].isNull()));
    CH_assert(m_neutralDensity[lvl]->nComp() == 1);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const Box        cellBox = dbl[din];
      const EBISBox&   ebisbox = ebisl[din];

      EBCellFAB& neutralDensity    = (*m_neutralDensity[lvl])[din];
      FArrayBox& neutralDensityReg = neutralDensity.getFArrayBox();

      auto regularKernel = [&](const IntVect& iv) -> void {
        const RealVect pos = probLo + (0.5 * RealVect::Unit + iv) * dx;

        neutralDensityReg(iv, 0) = m_physics->getNeutralDensity(pos);
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const RealVect pos = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, dx);

        neutralDensity(vof, 0) = m_physics->getNeutralDensity(pos);
      };

      VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[lvl])[din];

      // Not vectorizable: m_physics->getNeutralDensity(pos) is a virtual call per cell. One-time setup.
      // Multi-cut N/A (center vs centroid position).
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  m_amr->conservativeAverage(m_neutralDensity, m_fluidRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(m_neutralDensity, m_fluidRealm, m_plasmaPhase);
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeMaxReducedElectricField(const phase::which_phase a_phase) const noexcept
{
  CH_TIME("ItoKMCStepper::computeMaxReducedElectricField");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeMaxReducedElectricField" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  // The body below interpolates and divides on the plasma phase regardless of a_phase, and fluidScratch1
  // lives on the plasma phase, so the two have to agree.
  CH_assert(a_phase == m_plasmaPhase);

  // Get a handle to the E-field. Note that this is the cell-centered field!
  const EBAMRCellData cellCenteredE = m_amr->alias(a_phase, m_fieldSolver->getElectricField());

  // Interpolate to centroids.
  EBAMRCellData& tmp = *fluidScratch1;

  DataOps::vectorLength(tmp,
                        cellCenteredE,
                        m_amr->getNotCoveredCells(m_fluidRealm, a_phase),
                        m_amr->getMultiCutVofIterator(m_fluidRealm, a_phase));

  // The centroid interpolation reads the cell across each face, which at a box edge is a ghost cell. The vector length
  // fills the valid cells only, and the scratch holds whatever an earlier use left in its ghost cells, so they are
  // filled from the valid cells first, as the field's own ghost cells are.
  m_amr->interpGhost(tmp, m_fluidRealm, a_phase);
  m_amr->interpToCentroids(tmp, m_fluidRealm, m_plasmaPhase);

  DataOps::divideFallback(tmp, m_neutralDensity, 0.0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

  Real max = 0.0;
  Real min = 0.0;

  DataOps::getMaxMin(max, min, tmp, 0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

  return max * 1E21;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeElectricField(EBAMRCellData&           a_electricField,
                                                const phase::which_phase a_phase) const noexcept
{
  CH_TIME("ItoKMCStepper::computeElectricField(EBAMRCellData, phase)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeElectricField(EBAMRCellData, phase)" << endl;
  }

  CH_assert(a_electricField.getRealm() == m_fluidRealm);

  m_fieldSolver->computeElectricField(a_electricField, a_phase, m_fieldSolver->getPotential());
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::getTime() const noexcept
{
  CH_TIME("ItoKMCStepper::getTime");
  if (m_verbosity > 5) {
    pout() << m_name + "::getTime" << endl;
  }

  return m_time;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeSpaceChargeDensity() noexcept
{
  CH_TIME("ItoKMCStepper::computeSpaceChargeDensity()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeSpaceChargeDensity()" << endl;
  }

  this->computeSpaceChargeDensity(m_fieldSolver->getRho(), m_ito->getDensities(), m_cdr->getPhis());
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeSpaceChargeDensity(MFAMRCellData&                a_rho,
                                                     const Vector<EBAMRCellData*>& a_itoDensities,
                                                     const Vector<EBAMRCellData*>& a_cdrDensities) noexcept
{
  CH_TIME("ItoKMCStepper::computeSpaceChargeDensity(rho, densities)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeSpaceChargeDensity(rho, densities)" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  // copyData fills only the valid cells of fluidScratch1, but all of it is added below, ghost cells included.
  DataOps::setValue(*fluidScratch1, 0.0);

  // Guard the realm spot-checks: either layout may legitimately be empty. A chemistry that puts every
  // plasma species on the Ito solver leaves a_cdrDensities empty, and indexing [0] to check its realm
  // then aborts on the assert rather than on anything real. The loops below iterate the solver
  // layouts, so an empty one is already a no-op there.
  CH_assert(a_rho.getRealm() == m_fluidRealm);
  CH_assert(a_itoDensities.size() == 0 || a_itoDensities[0]->getRealm() == m_particleRealm);
  CH_assert(a_cdrDensities.size() == 0 || a_cdrDensities[0]->getRealm() == m_fluidRealm);

  // TLDR: a_itoDensities could be defined over the particle realm, so we use fluidScratch1 as a temporary storage.

  DataOps::setValue(a_rho, 0.0);

  // Alias for the plasma phase.
  EBAMRCellData rhoPhase = m_amr->alias(m_plasmaPhase, a_rho);

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<ItoSolver>&  solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();
    const int                        idx     = solverIt.index();
    const int                        Z       = species->getChargeNumber();

    if (Z != 0) {
      m_amr->copyData(*fluidScratch1, *a_itoDensities[idx]);

      DataOps::incr(rhoPhase, *fluidScratch1, 1.0 * Z);
    }
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();
    const int                        idx     = solverIt.index();
    const int                        Z       = species->getChargeNumber();

    if (Z != 0) {
      DataOps::incr(rhoPhase, *a_cdrDensities[idx], 1.0 * Z);
    }
  }

  // Solid species inside the dielectrics.
  const bool hasSolidSpecies = m_cdrSolid->getSolvers().size() > 0;

  EBAMRCellData rhoSolid;

  if (hasSolidSpecies) {
    rhoSolid = m_amr->alias(phase::solid, a_rho);

    for (auto solverIt = m_cdrSolid->iterator(); solverIt.ok(); ++solverIt) {
      const int Z = solverIt()->getSpecies()->getChargeNumber();

      if (Z != 0) {
        DataOps::incr(rhoSolid, solverIt()->getPhi(), 1.0 * Z);
      }
    }
  }

  DataOps::scale(a_rho, Units::Qe);

  m_amr->arithmeticAverage(a_rho, m_fluidRealm);
  m_amr->interpGhostPwl(a_rho, m_fluidRealm);

  // Interpolate to centroids.
  m_amr->interpToCentroids(rhoPhase, m_fluidRealm, m_plasmaPhase);

  if (hasSolidSpecies) {
    m_amr->interpToCentroids(rhoSolid, m_fluidRealm, phase::solid);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeConductivityCell(EBAMRCellData& a_conductivity) noexcept
{
  CH_TIME("ItoKMCStepper::computeConductivityCell(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeConductivityCell(EBAMRCellData)" << endl;
  }

  this->computeConductivityCell(a_conductivity, m_ito->getParticles(ItoSolver::WhichContainer::Bulk));
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeConductivityCell(EBAMRCellData&                                 a_conductivity,
                                                   const Vector<ParticleContainer<ItoParticle>*>& a_particles) noexcept
{
  CH_TIME("ItoKMCStepper::computeConductivityCell(EBAMRCellData, Particles)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeConductivityCell(EBAMRCellData, Particles)" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1    = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> particleScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                               m_plasmaPhase,
                                                                               1,
                                                                               m_amr->getNumberOfGhostCells());

  // copyData fills only the valid cells of fluidScratch1, but all of it is added below, ghost cells included.
  DataOps::setValue(*fluidScratch1, 0.0);

  DataOps::setValue(a_conductivity, 0.0);

  // Add contribution from particle solvers
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0 && solver->isMobile()) {
      solver->depositConductivity(*particleScratch1, *a_particles[idx]);

      // Add to the fluid realm.
      m_amr->copyData(*fluidScratch1, *particleScratch1);
      DataOps::incr(a_conductivity, *fluidScratch1, 1.0 * std::abs(Z));
    }
  }

  // Add contribution from CDR solvers
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0 && solver->isMobile()) {
      const EBAMRCellData& phi      = solver->getPhi();
      const EBAMRCellData& mobility = m_cdrMobilities[idx];

      DataOps::copy(*fluidScratch1, phi);
      DataOps::multiplyScalar(*fluidScratch1, mobility);
      DataOps::incr(a_conductivity, *fluidScratch1, 1.0 * std::abs(Z));
    }
  }

  DataOps::scale(a_conductivity, Units::Qe);

  m_amr->arithmeticAverage(a_conductivity, m_fluidRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(a_conductivity, m_fluidRealm, m_plasmaPhase);

  // Interpolate to centroids.
  m_amr->interpToCentroids(a_conductivity, m_fluidRealm, m_plasmaPhase);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDensityGradients(std::vector<Scratch<EBAMRCellData>>& a_storage,
                                                   Vector<const EBAMRCellData*>&        a_densitiesIto,
                                                   Vector<const EBAMRCellData*>&        a_densityGradientsIto,
                                                   Vector<const EBAMRCellData*>&        a_densityGradientsCDR,
                                                   const bool                           a_computeGradients) noexcept
{
  CH_TIME("ItoKMCStepper::computeDensityGradients");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDensityGradients" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int ghost         = m_amr->getNumberOfGhostCells();

  // Two shared zero fields, plus at most a density and a gradient per Ito species and a gradient per CDR species.
  // Reserving them up front keeps the handles in place while the pointers below are taken.
  a_storage.clear();
  a_storage.reserve(2 + 2 * numItoSpecies + numCdrSpecies);

  a_storage.emplace_back(m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, ghost));
  a_storage.emplace_back(m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, SpaceDim, ghost));

  const EBAMRCellData& zeroDensity  = *a_storage[0];
  const EBAMRCellData& zeroGradient = *a_storage[1];

  DataOps::setValue(*a_storage[0], 0.0);
  DataOps::setValue(*a_storage[1], 0.0);

  a_densitiesIto        = Vector<const EBAMRCellData*>(numItoSpecies, &zeroDensity);
  a_densityGradientsIto = Vector<const EBAMRCellData*>(numItoSpecies, &zeroGradient);
  a_densityGradientsCDR = Vector<const EBAMRCellData*>(numCdrSpecies, &zeroGradient);

  if (!a_computeGradients) {
    return;
  }

  Scratch<EBAMRCellData> fluidScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, ghost);

  // Each gradient costs a cross-realm copy, a coarsening, a ghost interpolation and the gradient stencil
  // itself, over the whole hierarchy. The reaction kernel reads a gradient slot for every species, but a
  // chemistry typically corrects on one or two of them. Ask the physics which ones it actually reads; the others
  // read the shared zero fields. The Ito densities are only computed for the species that need a gradient, because
  // the time stepper deposits only those before calling this.
  //
  // The plasma index is the Ito species first and then the CDR species, matching the density vector that
  // updateReactionRates() is handed.
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>& solver = it();

    const int idx = it.index();

    if (!(m_physics->needGradient(idx))) {
      continue;
    }

    a_storage.emplace_back(m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, ghost));
    EBAMRCellData& density = *a_storage.back();

    a_storage.emplace_back(m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, SpaceDim, ghost));
    EBAMRCellData& densityGradient = *a_storage.back();

    // Update ghost cells and coarsenings. Then compute the gradient.
    m_amr->copyData(density, solver->getPhi());

    m_amr->arithmeticAverage(density, m_fluidRealm, m_plasmaPhase);
    m_amr->interpGhostPwl(density, m_fluidRealm, m_plasmaPhase);

    m_amr->computeGradient(densityGradient, density, m_fluidRealm, m_plasmaPhase);

    a_densitiesIto[idx]        = &density;
    a_densityGradientsIto[idx] = &densityGradient;
  }

  // Compute gradients for the CDR species.
  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>& solver = it();

    const int idx = it.index();

    if (!(m_physics->needGradient(numItoSpecies + idx))) {
      continue;
    }

    a_storage.emplace_back(m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, SpaceDim, ghost));
    EBAMRCellData& densityGradient = *a_storage.back();

    // Update ghost cells and coarsenings. Then compute the gradient.
    m_amr->copyData(*fluidScratch1, solver->getPhi());

    m_amr->arithmeticAverage(*fluidScratch1, m_fluidRealm, m_plasmaPhase);
    m_amr->interpGhostPwl(*fluidScratch1, m_fluidRealm, m_plasmaPhase);

    m_amr->computeGradient(densityGradient, *fluidScratch1, m_fluidRealm, m_plasmaPhase);

    a_densityGradientsCDR[idx] = &densityGradient;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeCurrentDensity(EBAMRCellData& a_J) noexcept
{
  CH_TIME("ItoKMCStepper::computeCurrentDensity(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeCurrentDensity(EBAMRCellData)" << endl;
  }

  CH_assert(a_J[0]->nComp() == SpaceDim);

  Scratch<EBAMRCellData> conductivity = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                           m_plasmaPhase,
                                                                           1,
                                                                           m_amr->getNumberOfGhostCells());
  this->computeConductivityCell(conductivity);

  DataOps::copy(a_J, m_electricFieldFluid);
  DataOps::multiplyScalar(a_J, conductivity);
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeRelaxationTime() noexcept
{
  CH_TIME("ItoKMCStepper::computeRelaxationTime()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeRelaxationTime()" << endl;
  }

  // TLDR: We compute eps0/conductivity directly.

  Scratch<EBAMRCellData> conductivity = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                           m_plasmaPhase,
                                                                           1,
                                                                           m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> relaxTime    = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                        m_plasmaPhase,
                                                                        1,
                                                                        m_amr->getNumberOfGhostCells());

  this->computeConductivityCell(conductivity);

  DataOps::setValue(relaxTime, Units::eps0);
  DataOps::divideFallback(relaxTime,
                          conductivity,
                          std::numeric_limits<Real>::max(),
                          m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

  m_amr->conservativeAverage(relaxTime, m_fluidRealm, m_plasmaPhase);

  Real min = std::numeric_limits<Real>::max();
  Real max = -std::numeric_limits<Real>::max();

  DataOps::getMaxMinNorm(max, min, relaxTime, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

  // The solid species are not in the semi-implicit field solve, so their relaxation time also restricts the time step.
  if (m_cdrSolid->getSolvers().size() > 0) {
    min = std::min(min, this->computeSolidRelaxationTime());
  }

  return min;
}

template <typename I, typename C, typename R, typename F>
bool
ItoKMCStepper<I, C, R, F>::solvePoisson() noexcept
{
  CH_TIME("ItoKMCStepper::solvePoisson()");
  if (m_verbosity > 5) {
    pout() << m_name + "::solvePoisson()" << endl;
  }

  // Solve the Poisson equation and compute the cell-centered electric field.
  MFAMRCellData& phi   = m_fieldSolver->getPotential();
  MFAMRCellData& rho   = m_fieldSolver->getRho();
  EBAMRIVData&   sigma = m_sigmaSolver->getPhi();

  const bool converged = m_fieldSolver->solve(phi, rho, sigma, false);

  m_fieldSolver->computeElectricField();

  // Copy the electric field to appropriate data holders and perform center-to-centroid
  // interpolation.
  EBAMRCellData E;
  m_amr->allocatePointer(E, m_fluidRealm);
  m_amr->alias(E, m_plasmaPhase, m_fieldSolver->getElectricField());

  // Fluid realm
  m_amr->copyData(m_electricFieldFluid, E);
  m_amr->conservativeAverage(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);
  m_amr->interpToCentroids(m_electricFieldFluid, m_fluidRealm, m_plasmaPhase);

  // Particle realm
  m_amr->copyData(m_electricFieldParticle, E);
  m_amr->conservativeAverage(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);
  m_amr->interpGhostPwl(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);
  m_amr->interpToCentroids(m_electricFieldParticle, m_particleRealm, m_plasmaPhase);

  return converged;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::intersectParticles(
  const SpeciesSubset                                               a_speciesSubset,
  const bool                                                        a_delete,
  const std::function<void(ParticleSoA<ItoParticle>&, std::size_t)> a_nonDeletionModifier) noexcept
{
  CH_TIME("ItoKMCStepper::intersectParticles(SpeciesSubset, bool, std::function)");
  if (m_verbosity > 5) {
    pout() << m_name + "::intersectParticles(SpeciesSubset, bool, std::function)" << endl;
  }

  this->intersectParticles(a_speciesSubset,
                           ItoSolver::WhichContainer::Bulk,
                           ItoSolver::WhichContainer::EB,
                           ItoSolver::WhichContainer::Domain,
                           a_delete,
                           a_nonDeletionModifier);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::intersectParticles(
  const SpeciesSubset                                               a_speciesSubset,
  const ItoSolver::WhichContainer                                   a_containerBulk,
  const ItoSolver::WhichContainer                                   a_containerEB,
  const ItoSolver::WhichContainer                                   a_containerDomain,
  const bool                                                        a_delete,
  const std::function<void(ParticleSoA<ItoParticle>&, std::size_t)> a_nonDeletionModifier) noexcept
{
  CH_TIME("ItoKMCStepper::intersectParticles(SpeciesSubset, Containerx3, bool, std::function)");
  if (m_verbosity > 5) {
    pout() << m_name + "::intersectParticles(SpeciesSubset, Containerx3, bool, std::function)" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = (species->getChargeNumber() != 0);

    const EBIntersection intersectionAlgorithm = solver->getIntersectionAlgorithm();

    switch (a_speciesSubset) {
    case SpeciesSubset::All: {
      solver->intersectParticles(a_containerBulk,
                                 a_containerEB,
                                 a_containerDomain,
                                 intersectionAlgorithm,
                                 a_delete,
                                 a_nonDeletionModifier);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        solver->intersectParticles(a_containerBulk,
                                   a_containerEB,
                                   a_containerDomain,
                                   intersectionAlgorithm,
                                   a_delete,
                                   a_nonDeletionModifier);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCStepper::intersectParticles - logic bust");

      break;
    }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::removeCoveredParticles(const SpeciesSubset    a_speciesSubset,
                                                  const EBRepresentation a_representation,
                                                  const Real             a_tolerance) noexcept
{
  CH_TIME("ItoKMCStepper::removeCoveredParticles(SpeciesSubset, EBRepresentation, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::removeCoveredParticles(SpeciesSubset, EBRepresentation, Real)" << endl;
  }

  this->removeCoveredParticles(a_speciesSubset, ItoSolver::WhichContainer::Bulk, a_representation, a_tolerance);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::removeCoveredParticles(const SpeciesSubset             a_which,
                                                  const ItoSolver::WhichContainer a_container,
                                                  const EBRepresentation          a_representation,
                                                  const Real                      a_tolerance) noexcept
{
  CH_TIME("ItoKMCStepper::removeCoveredParticles(SpeciesSubset, container, EBRepresentation, tolerance)");
  if (m_verbosity > 5) {
    pout() << m_name + "::removeCoveredParticles(SpeciesSubset, container, EBRepresentation, tolerance)" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = (species->getChargeNumber() != 0);

    switch (a_which) {
    case SpeciesSubset::All: {
      solver->removeCoveredParticles(a_container, a_representation, a_tolerance);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        solver->removeCoveredParticles(a_container, a_representation, a_tolerance);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCStepper::removeCoveredParticles - logic bust");

      break;
    }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::transferCoveredParticles(const SpeciesSubset    a_speciesSubset,
                                                    const EBRepresentation a_representation,
                                                    const Real             a_tolerance) noexcept
{
  CH_TIME("ItoKMCStepper::transferCoveredParticles(SpeciesSubset, EBRepresentation, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::transferCoveredParticles(SpeciesSubset, EBRepresentation, Real)" << endl;
  }

  this->transferCoveredParticles(a_speciesSubset,
                                 ItoSolver::WhichContainer::Bulk,
                                 ItoSolver::WhichContainer::Covered,
                                 a_representation,
                                 a_tolerance);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::transferCoveredParticles(const SpeciesSubset             a_speciesSubset,
                                                    const ItoSolver::WhichContainer a_containerFrom,
                                                    const ItoSolver::WhichContainer a_containerTo,
                                                    const EBRepresentation          a_representation,
                                                    const Real                      a_tolerance) noexcept
{
  CH_TIME("ItoKMCStepper::transferCoveredParticles(SpeciesSubset, Containerx2, EBRepresentation, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::transferCoveredParticles(SpeciesSubset, Containerx2, EBRepresentation, Real)" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = (species->getChargeNumber() != 0);

    switch (a_speciesSubset) {
    case SpeciesSubset::All: {
      solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        solver->transferCoveredParticles(a_containerFrom, a_containerTo, a_representation, a_tolerance);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCStepper::transferCoveredParticles - logic bust");

      break;
    }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::remapParticles(const SpeciesSubset a_speciesSubset) noexcept
{
  CH_TIME("ItoKMCStepper::remapParticles(SpeciesSubset)");
  if (m_verbosity > 5) {
    pout() << m_name + "::remapParticles(SpeciesSubset)" << endl;
  }

  this->remapParticles(a_speciesSubset, ItoSolver::WhichContainer::Bulk);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::remapParticles(const SpeciesSubset             a_speciesSubset,
                                          const ItoSolver::WhichContainer a_container) noexcept
{
  CH_TIME("ItoKMCStepper::remapParticles(SpeciesSubset, WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::remapParticles(SpeciesSubset, WhichContainer)" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = (species->getChargeNumber() != 0);

    switch (a_speciesSubset) {
    case SpeciesSubset::All: {
      solver->remap(a_container);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        solver->remap(a_container);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        solver->remap(a_container);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCStepper::remapParticles - logic bust");

      break;
    }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::depositParticles(const SpeciesSubset a_speciesSubset) noexcept
{
  CH_TIME("ItoKMCStepper::depositParticles(SpeciesSubset)");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositParticles(SpeciesSubset)" << endl;
  }

  this->depositParticles(a_speciesSubset, ItoSolver::WhichContainer::Bulk);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::depositParticles(const SpeciesSubset             a_speciesSubset,
                                            const ItoSolver::WhichContainer a_container) noexcept
{
  CH_TIME("ItoKMCStepper::depositParticles(SpeciesSubset)");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositParticles(SpeciesSubset)" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = (species->getChargeNumber() != 0);

    switch (a_speciesSubset) {
    case SpeciesSubset::All: {
      solver->depositParticles(a_container);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        solver->depositParticles(a_container);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        solver->depositParticles(a_container);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCStepper::depositParticles - logic bust");

      break;
    }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setItoVelocityFunctions() noexcept
{
  CH_TIME("ItoKMCStepper::setItoVelocityFunctions");
  if (m_verbosity > 5) {
    pout() << m_name + "::setItoVelocityFunctions" << endl;
  }

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();
    const int                        Z       = species->getChargeNumber();

    if (solver->isMobile() && Z != 0) {
      EBAMRCellData& velocityFunction = solver->getVelocityFunction();
      m_amr->copyData(velocityFunction, m_electricFieldParticle);

      const int Z = species->getChargeNumber();

      if (Z < 0) {
        DataOps::scale(velocityFunction, -1.0);
      }

      // Coarsen and update ghost cells.
      m_amr->conservativeAverage(velocityFunction, m_particleRealm, m_plasmaPhase);
      m_amr->interpGhostPwl(velocityFunction, m_particleRealm, m_plasmaPhase);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::setCdrVelocityFunctions() noexcept
{
  CH_TIME("ItoKMCStepper::setCdrVelocityFunctions");
  if (m_verbosity > 5) {
    pout() << m_name + "::setCdrVelocityFunctions" << endl;
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>&        solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();
    const int                        Z       = species->getChargeNumber();

    if (solver->isMobile() && Z != 0) {
      EBAMRCellData& velocity = solver->getCellCenteredVelocity();
      m_amr->copyData(velocity, m_electricFieldFluid);

      const int Z = species->getChargeNumber();

      if (Z < 0) {
        DataOps::scale(velocity, -1.0);
      }

      // Coarsen and update ghost cells.
      m_amr->conservativeAverage(velocity, m_fluidRealm, m_plasmaPhase);
      m_amr->interpGhostPwl(velocity, m_fluidRealm, m_plasmaPhase);
    }
    else if (solver->isMobile() && Z == 0) {
      MayDay::Warning("ItoKMCStepper::setCdrVelocityFunctions -- how to handle mobile neutral species?");
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::multiplyCdrVelocitiesByMobilities() noexcept
{
  CH_TIME("ItoKMCStepper::multiplyCdrVelocitiesByMobilities()");
  if (m_verbosity > 5) {
    pout() << m_name + "::multiplyCdrVelocitiesByMobilities()" << endl;
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();
    const int                 idx    = solverIt.index();

    if (solver->isMobile()) {
      EBAMRCellData&       velocity = solver->getCellCenteredVelocity();
      const EBAMRCellData& mobility = m_cdrMobilities[idx];

      DataOps::multiplyScalar(velocity, mobility);

      // Coarsen and update ghost cells.
      m_amr->conservativeAverage(velocity, m_fluidRealm, m_plasmaPhase);
      m_amr->interpGhostPwl(velocity, m_fluidRealm, m_plasmaPhase);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDriftVelocities() noexcept
{
  CH_TIME("ItoKMCStepper::computeDriftVelocities()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDriftVelocities()" << endl;
  }

  // Set velocities to be sgn(Z) * E
  this->setItoVelocityFunctions();
  this->setCdrVelocityFunctions();

  // Compute mobilities for both Ito and CDR species.
  this->computeMobilities();

  // Multiply sgn(Z) * E by the mobilities. For the CDR solvers this is just a multiplication, for the Ito solvers
  // we interpolate mu*E to the particle positions (in some form).
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->interpolateVelocities();
  }

  this->multiplyCdrVelocitiesByMobilities();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeMobilities() noexcept
{
  CH_TIME("ItoKMCStepper::computeMobilities()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeMobilities()" << endl;
  }

  Vector<EBAMRCellData*> itoMobilities = m_ito->getMobilityFunctions();

  this->computeMobilities(itoMobilities, m_cdrMobilities, m_electricFieldFluid, m_time);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeMobilities(Vector<EBAMRCellData*>& a_itoMobilities,
                                             Vector<EBAMRCellData>&  a_cdrMobilities,
                                             const EBAMRCellData&    a_electricField,
                                             const Real              a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeMobilities(mobilities, E, time)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeMobilities(mobilities, E, time)" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_electricField.getRealm() == m_fluidRealm);
  CH_assert(a_itoMobilities.size() == numItoSpecies);
  CH_assert(a_cdrMobilities.size() == numCdrSpecies);

  // The mesh mobilities belong on the particle realm (they are the ItoSolver mobilities) but we need to run
  // the computation on the fluid realm. fluidScratchIto is that staging area, one holder per species.
  std::vector<Scratch<EBAMRCellData>> fluidScratchIto;
  fluidScratchIto.reserve(numItoSpecies);

  for (int i = 0; i < numItoSpecies; i++) {
    fluidScratchIto.emplace_back(
      m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, m_amr->getNumberOfGhostCells()));
  }

  for (int i = 0; i < numItoSpecies; i++) {
    DataOps::setValue(*fluidScratchIto[i], 0.0);
    DataOps::setValue(*a_itoMobilities[i], 0.0);

    CH_assert(a_itoMobilities[i]->getRealm() == m_particleRealm);
  }

  // Now run the computation on the fluid realm, computing the mobilities into fluidScratchMobilities
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    Vector<LevelData<EBCellFAB>*> itoMobilities(numItoSpecies);
    Vector<LevelData<EBCellFAB>*> cdrMobilities(numCdrSpecies);

    for (int i = 0; i < numItoSpecies; i++) {
      itoMobilities[i] = &(*(*fluidScratchIto[i])[lvl]);
    }

    for (int i = 0; i < numCdrSpecies; i++) {
      cdrMobilities[i] = &(*(a_cdrMobilities[i])[lvl]);
    }

    // Run the level computation, which will fill the mobilities.
    this->computeMobilities(itoMobilities, cdrMobilities, *a_electricField[lvl], lvl, a_time);
  }

  // Copy fluid realm data into particle realm and interpolate mobilities to the particle position.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();

    if (solver->isMobile()) {
      const int idx = solverIt.index();

      m_amr->copyData(*a_itoMobilities[idx], *fluidScratchIto[idx]);
      m_amr->conservativeAverage(*a_itoMobilities[idx], m_particleRealm, m_plasmaPhase);
      m_amr->interpGhostPwl(*a_itoMobilities[idx], m_particleRealm, m_plasmaPhase);

      solver->interpolateMobilities();
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeMobilities(Vector<LevelData<EBCellFAB>*>& a_itoMobilities,
                                             Vector<LevelData<EBCellFAB>*>& a_cdrMobilities,
                                             const LevelData<EBCellFAB>&    a_electricField,
                                             const int                      a_level,
                                             const Real                     a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeMobilities(mobilities, E, level, time)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeMobilities(mobilities, E, level, time)" << endl;
  }

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_fluidRealm)[a_level];
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB& E       = a_electricField[din];
    const Box        cellBox = dbl[din];

    Vector<EBCellFAB*> itoMobilities;
    Vector<EBCellFAB*> cdrMobilities;

    for (int i = 0; i < a_itoMobilities.size(); i++) {
      itoMobilities.push_back(&((*a_itoMobilities[i])[din]));
    }

    for (int i = 0; i < a_cdrMobilities.size(); i++) {
      cdrMobilities.push_back(&((*a_cdrMobilities[i])[din]));
    }

    this->computeMobilities(itoMobilities, cdrMobilities, E, a_level, din, cellBox, a_time);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeMobilities(Vector<EBCellFAB*>& a_itoMobilities,
                                             Vector<EBCellFAB*>& a_cdrMobilities,
                                             const EBCellFAB&    a_electricField,
                                             const int           a_level,
                                             const DataIndex     a_din,
                                             const Box           a_box,
                                             const Real          a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeMobilities(meshMobilities, E, level, dit, box, time)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeMobilities(meshMobilities, E, level, dit, box, time)" << endl;
  }

  // TLDR: We go through each and every cell and call the physics interface. This includes cells covered by a finer grid
  //       but data is coarsened later anyways.
  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();

  const Real     dx      = m_amr->getDx()[a_level];
  const RealVect probLo  = m_amr->getProbLo();
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_level][a_din];

  // Handles to regular data.
  const FArrayBox&   electricFieldReg = a_electricField.getFArrayBox();
  Vector<FArrayBox*> itoMobilitiesReg(numItoSpecies);
  Vector<FArrayBox*> cdrMobilitiesReg(numCdrSpecies);

  for (int i = 0; i < a_itoMobilities.size(); i++) {
    itoMobilitiesReg[i] = (&(a_itoMobilities[i]->getFArrayBox()));
  }

  for (int i = 0; i < a_cdrMobilities.size(); i++) {
    cdrMobilitiesReg[i] = (&(a_cdrMobilities[i]->getFArrayBox()));
  }

  // Physics interface mapping -- this maps a global index from the returned vector to an Ito or CDR solver
  const std::map<int, std::pair<SpeciesType, int>>& speciesMap = m_physics->getSpeciesMap();

  // One buffer for the whole patch. The physics call fills it per cell; letting it return a vector instead
  // meant an allocation and a free in every cell of the domain. Declared here rather than in the kernels so
  // both share it -- they never run concurrently, and this function is already per-patch, so the buffer is
  // private to the thread that owns this patch.
  Vector<Real> mobilities;

  // Regular kernel
  auto regularKernel = [&](const IntVect& iv) -> void {
    const RealVect pos = m_amr->getProbLo() + dx * (RealVect(iv) + 0.5 * RealVect::Unit);
    const RealVect E   = RealVect(D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));

    // Call physics interface and compute mobilities for each species.
    m_physics->computeMobilities(mobilities, a_time, pos, E);

    CH_assert(mobilities.size() == numPlasmaSpecies);

    // Put the mobilities where they belong.
    for (const auto& s : speciesMap) {
      const int&         globalIndex = s.first;
      const SpeciesType& type        = s.second.first;
      const int&         localIndex  = s.second.second;

      if (type == SpeciesType::Ito) {
        (*itoMobilitiesReg[localIndex])(iv, 0) = mobilities[globalIndex];
      }
      else if (type == SpeciesType::CDR) {
        (*cdrMobilitiesReg[localIndex])(iv, 0) = mobilities[globalIndex];
      }
    }
  };

  // Irregular kernel.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect e   = RealVect(D_DECL(a_electricField(vof, 0), a_electricField(vof, 1), a_electricField(vof, 2)));
    const RealVect pos = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, dx);

    // Call physics interface and compute mobilities for each species.
    m_physics->computeMobilities(mobilities, a_time, pos, e);

    CH_assert(mobilities.size() == numPlasmaSpecies);

    // Put the mobilities where they belong.
    for (const auto& s : speciesMap) {
      const int&         globalIndex = s.first;
      const SpeciesType& type        = s.second.first;
      const int&         localIndex  = s.second.second;

      if (type == SpeciesType::Ito) {
        (*a_itoMobilities[localIndex])(vof, 0) = mobilities[globalIndex];
      }
      else if (type == SpeciesType::CDR) {
        (*a_cdrMobilities[localIndex])(vof, 0) = mobilities[globalIndex];
      }
    }
  };

  VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_level])[a_din];

  // Run the kernels. Not vectorizable: m_physics->computeMobilities is an opaque virtual call
  // (heap allocation) per cell, then scattered to the per-species data holders.
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  BoxLoops::loop(vofit, irregularKernel);

  // Covered is bogus.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    a_itoMobilities[solverIt.index()]->setCoveredCellVal(0.0, 0);
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    a_cdrMobilities[solverIt.index()]->setCoveredCellVal(0.0, 0);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDiffusionCoefficients() noexcept
{
  CH_TIME("ItoKMCStepper::computeDiffusionCoefficients()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDiffusionCoefficients()" << endl;
  }

  // The physics gives the CDR diffusion coefficients on cell centers. They are computed into temporaries, one per
  // diffusive species, and averaged to the faces that the solvers use. The entries of the other species are null.
  // The temporaries are zeroed because the coefficients are only computed on valid and covered cells.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  std::vector<Scratch<EBAMRCellData>> cdrDiffusionScratch;
  cdrDiffusionScratch.reserve(numCdrSpecies);

  Vector<EBAMRCellData*> cdrDiffusionCoefficients(numCdrSpecies, nullptr);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    if (solverIt()->isDiffusive()) {
      cdrDiffusionScratch.emplace_back(
        m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, m_amr->getNumberOfGhostCells()));

      DataOps::setValue(*cdrDiffusionScratch.back(), 0.0);

      cdrDiffusionCoefficients[solverIt.index()] = &(*cdrDiffusionScratch.back());
    }
  }

  Vector<EBAMRCellData*> itoDiffusionCoefficients = m_ito->getDiffusionFunctions();

  this->computeDiffusionCoefficients(itoDiffusionCoefficients, cdrDiffusionCoefficients, m_electricFieldFluid, m_time);
  this->averageDiffusionCoefficientsCellToFace(cdrDiffusionCoefficients);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDiffusionCoefficients(Vector<EBAMRCellData*>& a_itoDiffusionCoefficients,
                                                        Vector<EBAMRCellData*>& a_cdrDiffusionCoefficients,
                                                        const EBAMRCellData&    a_electricField,
                                                        const Real              a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeDiffusionCoefficients(Vector<EBAMRCellData*>, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDiffusionCoefficients(Vector<EBAMRCellData*>, EBAMRCellData, Real)" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_electricField.getRealm() == m_fluidRealm);
  CH_assert(a_itoDiffusionCoefficients.size() == numItoSpecies);
  CH_assert(a_cdrDiffusionCoefficients.size() == numCdrSpecies);

  // Sanity check -- things need to be defined on the correct realms.
  for (int i = 0; i < numItoSpecies; i++) {
    CH_assert(a_itoDiffusionCoefficients[i]->getRealm() == m_particleRealm);
  }
  for (int i = 0; i < numCdrSpecies; i++) {
    CH_assert(a_cdrDiffusionCoefficients[i] == nullptr || a_cdrDiffusionCoefficients[i]->getRealm() == m_fluidRealm);
  }

  // The mesh diffusion coefficients belong on the particle realm (they are the ItoSolver diffusion
  // coefficients) but we need to run the computation on the fluid realm. fluidScratchIto is that staging
  // area, one holder per species.
  std::vector<Scratch<EBAMRCellData>> fluidScratchIto;
  fluidScratchIto.reserve(numItoSpecies);

  for (int i = 0; i < numItoSpecies; i++) {
    fluidScratchIto.emplace_back(
      m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, m_amr->getNumberOfGhostCells()));
  }

  // The staging area is copied whole, ghost cells included, and the coefficients are computed on the valid and covered
  // cells only, so it is cleared first rather than relying on what an earlier use left in it.
  for (int i = 0; i < numItoSpecies; i++) {
    DataOps::setValue(*fluidScratchIto[i], 0.0);
  }

  // Compute mesh-based diffusion coefficients on the fluid realm.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    Vector<LevelData<EBCellFAB>*> itoDiffusionCoefficients(numItoSpecies);
    Vector<LevelData<EBCellFAB>*> cdrDiffusionCoefficients(numCdrSpecies);

    for (int i = 0; i < numItoSpecies; i++) {
      itoDiffusionCoefficients[i] = &(*(*fluidScratchIto[i])[lvl]);
    }
    for (int i = 0; i < numCdrSpecies; i++) {
      cdrDiffusionCoefficients[i] = (a_cdrDiffusionCoefficients[i] != nullptr)
                                      ? &(*(*a_cdrDiffusionCoefficients[i])[lvl])
                                      : nullptr;
    }

    this->computeDiffusionCoefficients(itoDiffusionCoefficients,
                                       cdrDiffusionCoefficients,
                                       *a_electricField[lvl],
                                       lvl,
                                       a_time);
  }

  // Copy the fluid realm data over to the particle realm data and then coarsen and interpolate diffusion coefficients
  // to particle positions.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();

    if (solver->isDiffusive()) {
      const int idx = solverIt.index();

      m_amr->copyData(*a_itoDiffusionCoefficients[idx], *fluidScratchIto[idx]);
      m_amr->conservativeAverage(*a_itoDiffusionCoefficients[idx], m_particleRealm, m_plasmaPhase);
      m_amr->interpGhostPwl(*a_itoDiffusionCoefficients[idx], m_particleRealm, m_plasmaPhase);

      solver->interpolateDiffusion();
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDiffusionCoefficients(Vector<LevelData<EBCellFAB>*>& a_itoDiffusionCoefficients,
                                                        Vector<LevelData<EBCellFAB>*>& a_cdrDiffusionCoefficients,
                                                        const LevelData<EBCellFAB>&    a_electricField,
                                                        const int                      a_level,
                                                        const Real                     a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeDiffusionCoefficients(Vector<LD<EBCellFAB>*>, LD<EBCellFAB>, int, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDiffusionCoefficients(Vector<LD<EBCellFAB>*>, LD<EBCellFAB>, int, Real)" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_itoDiffusionCoefficients.size() == numItoSpecies);
  CH_assert(a_cdrDiffusionCoefficients.size() == numCdrSpecies);

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_fluidRealm)[a_level];
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    Vector<EBCellFAB*> itoDiffusionCoefficients(numItoSpecies);
    Vector<EBCellFAB*> cdrDiffusionCoefficients(numCdrSpecies);

    for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      if (solverIt()->isDiffusive()) {
        itoDiffusionCoefficients[idx] = &(*a_itoDiffusionCoefficients[idx])[din];
      }
      else {
        itoDiffusionCoefficients[idx] = nullptr;
      }
    }

    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      if (solverIt()->isDiffusive()) {
        cdrDiffusionCoefficients[idx] = &(*a_cdrDiffusionCoefficients[idx])[din];
      }
      else {
        cdrDiffusionCoefficients[idx] = nullptr;
      }
    }

    this->computeDiffusionCoefficients(itoDiffusionCoefficients,
                                       cdrDiffusionCoefficients,
                                       a_electricField[din],
                                       a_level,
                                       din,
                                       dbl[din],
                                       a_time);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDiffusionCoefficients(Vector<EBCellFAB*>& a_itoDiffusionCoefficients,
                                                        Vector<EBCellFAB*>& a_cdrDiffusionCoefficients,
                                                        const EBCellFAB&    a_electricField,
                                                        const int           a_level,
                                                        const DataIndex     a_din,
                                                        const Box           a_box,
                                                        const Real          a_time) noexcept
{
  CH_TIME("ItoKMCStepper::computeDiffusionCoefficients(Patch)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDiffusionCoefficients(Patch)" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();

  CH_assert(a_electricField.nComp() == SpaceDim);
  CH_assert(a_itoDiffusionCoefficients.size() == numItoSpecies);
  CH_assert(a_cdrDiffusionCoefficients.size() == numCdrSpecies);

  // Geometric information that we need.
  const Real     dx      = m_amr->getDx()[a_level];
  const RealVect probLo  = m_amr->getProbLo();
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_level][a_din];

  // Handle to single-valued data.
  const FArrayBox& electricFieldReg = a_electricField.getFArrayBox();

  Vector<FArrayBox*> itoDiffCoReg(numItoSpecies, nullptr);
  Vector<FArrayBox*> cdrDiffCoReg(numCdrSpecies, nullptr);

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();

    if (solver->isDiffusive()) {
      const int i     = solverIt.index();
      itoDiffCoReg[i] = &(a_itoDiffusionCoefficients[i]->getFArrayBox());
    }
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();

    if (solver->isDiffusive()) {
      const int i     = solverIt.index();
      cdrDiffCoReg[i] = &(a_cdrDiffusionCoefficients[i]->getFArrayBox());
    }
  }

  // Physics interface mapping -- this maps a global index from the returned vector to an Ito or CDR solver
  const std::map<int, std::pair<SpeciesType, int>>& speciesMap = m_physics->getSpeciesMap();

  // One buffer for the whole patch -- see computeMobilities() for why this is not left to the physics call.
  Vector<Real> diffusionCoefficients;

  // Regular kernel definition.
  auto regularKernel = [&](const IntVect& iv) -> void {
    const RealVect pos = probLo + dx * (RealVect(iv) + 0.5 * RealVect::Unit);
    const RealVect E   = RealVect(D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));

    // Compute diffusion coefficients.
    m_physics->computeDiffusionCoefficients(diffusionCoefficients, a_time, pos, E);

    CH_assert(diffusionCoefficients.size() == numPlasmaSpecies);

    // Put the diffusion coefficients in the correct solver storage.
    for (const auto& s : speciesMap) {
      const int&         globalIndex = s.first;
      const SpeciesType& type        = s.second.first;
      const int&         localIndex  = s.second.second;

      // We need an explicit check to see if
      if (type == SpeciesType::Ito) {
        if (m_ito->getSolvers()[localIndex]->isDiffusive()) {
          (*itoDiffCoReg[localIndex])(iv, 0) = diffusionCoefficients[globalIndex];
        }
      }
      else if (type == SpeciesType::CDR) {
        if (m_cdr->getSolvers()[localIndex]->isDiffusive()) {
          (*cdrDiffCoReg[localIndex])(iv, 0) = diffusionCoefficients[globalIndex];
        }
      }
    }
  };

  // Irregular kernel.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect E   = RealVect(D_DECL(a_electricField(vof, 0), a_electricField(vof, 1), a_electricField(vof, 2)));
    const RealVect pos = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, dx);

    // Compute diffusion coefficients.
    m_physics->computeDiffusionCoefficients(diffusionCoefficients, a_time, pos, E);

    // Put the diffusion coefficients in the correct solver storage.
    for (const auto& s : speciesMap) {
      const int&         globalIndex = s.first;
      const SpeciesType& type        = s.second.first;
      const int&         localIndex  = s.second.second;

      // We need an explicit check to see if
      if (type == SpeciesType::Ito) {
        if (m_ito->getSolvers()[localIndex]->isDiffusive()) {
          (*a_itoDiffusionCoefficients[localIndex])(vof, 0) = diffusionCoefficients[globalIndex];
        }
      }
      else if (type == SpeciesType::CDR) {
        if (m_cdr->getSolvers()[localIndex]->isDiffusive()) {
          (*a_cdrDiffusionCoefficients[localIndex])(vof, 0) = diffusionCoefficients[globalIndex];
        }
      }
    }
  };

  // Run kernels.
  VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_level])[a_din];

  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  BoxLoops::loop(vofit, irregularKernel);

  // Covered is bogus.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    if (solverIt()->isDiffusive()) {
      a_itoDiffusionCoefficients[solverIt.index()]->setCoveredCellVal(0.0, 0);
    }
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    if (solverIt()->isDiffusive()) {
      a_cdrDiffusionCoefficients[solverIt.index()]->setCoveredCellVal(0.0, 0);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::averageDiffusionCoefficientsCellToFace(
  const Vector<EBAMRCellData*>& a_cellCenteredDiffusionCoefficients) noexcept
{
  CH_TIME("ItoKMCStepper::averageDiffusionCoefficientsCellToFace");
  if (m_verbosity > 5) {
    pout() << m_name + "::averageDiffusionCoefficientsCellToFace" << endl;
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();

    if (solver->isDiffusive()) {

      EBAMRCellData& cellCenteredDiffusionCoefficient = *a_cellCenteredDiffusionCoefficients[solverIt.index()];
      EBAMRFluxData& faceCenteredDiffusionCoefficient = solver->getFaceCenteredDiffusionCoefficient();

      CH_assert(cellCenteredDiffusionCoefficient.getRealm() == m_fluidRealm);
      CH_assert(faceCenteredDiffusionCoefficient.getRealm() == m_fluidRealm);

      DataOps::setValue(faceCenteredDiffusionCoefficient, std::numeric_limits<Real>::max());

      // Coarsen the cell-centered diffusion coefficient before averaging to faces.
      m_amr->arithmeticAverage(cellCenteredDiffusionCoefficient, m_fluidRealm, m_cdr->getPhase());
      m_amr->interpGhostPwl(cellCenteredDiffusionCoefficient, m_fluidRealm, m_cdr->getPhase());

      // Average to cell faces. Note that this call also includes one ghost face (required when there's an EBCF
      // crossing).
      const int      tanGhost = 1;
      const Interval interv   = Interval(0, 0);
      const Average  average  = Average::Arithmetic;

      DataOps::averageCellToFace(
        faceCenteredDiffusionCoefficient,
        cellCenteredDiffusionCoefficient,
        m_amr->getDomains(),
        tanGhost,
        interv,
        interv,
        average,
        m_amr->getFaceIteratorWithTangentialGhosts(m_fluidRealm, m_cdr->getPhase()),
        m_amr->getDomainFaceIteratorWithTangentialGhosts(m_fluidRealm, m_cdr->getPhase(), Side::Lo),
        m_amr->getDomainFaceIteratorWithTangentialGhosts(m_fluidRealm, m_cdr->getPhase(), Side::Hi));
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::getPhysicalParticlesPerCell(EBAMRCellData& a_ppc) const noexcept
{
  CH_TIME("ItoKMCStepper::getPhysicalParticlesPerCell(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPhysicaParticlesPerCell(EBAMRCellData)" << endl;
  }

  CH_assert(a_ppc.getRealm() == m_particleRealm);

  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const int idx = it.index();

    EBAMRCellData ppc = m_amr->slice(a_ppc, Interval(idx, idx));

    const ParticleContainer<ItoParticle>& particles = it()->getParticles(ItoSolver::WhichContainer::Bulk);

    ParticleOps::getPhysicalParticlesPerCell(ppc, particles);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveItoParticlesPerCell(EBAMRCellData& a_ppc) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveItoParticlesPerCell(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveItoParticlesPerCell(EBAMRCellData)" << endl;
  }

  CH_assert(a_ppc.getRealm() == m_particleRealm);

  DataOps::setValue(a_ppc, 0.0);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->computeReactiveItoParticlesPerCell(*a_ppc[lvl], lvl);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveItoParticlesPerCell(LevelData<EBCellFAB>& a_ppc, const int a_level) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveItoParticlesPerCell(LD<EBCellFAB>, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveItoParticlesPerCell(LD<EBCellFAB>, int)" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();

  CH_assert(a_ppc.nComp() == numItoSpecies);

  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_particleRealm)[a_level];
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[a_level];
  const DataIterator&      dit   = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      box     = dbl[din];
    const EBISBox& ebisbox = ebisl[din];

    this->computeReactiveItoParticlesPerCell(a_ppc[din], a_level, din, box, ebisbox);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveItoParticlesPerCell(EBCellFAB&      a_ppc,
                                                              const int       a_level,
                                                              const DataIndex a_din,
                                                              const Box       a_box,
                                                              const EBISBox&  a_ebisbox) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveItoParticlesPerCell(EBCellFAB, int, DataIndex, Box, EBISBox)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveItoParticlesPerCell(EBCellFAB, int, DataIndex, Box, EBISBox)" << endl;
  }

  const int numItoSpecies = m_physics->getNumItoSpecies();

  CH_assert(a_ppc.nComp() == numItoSpecies);

  const Real     dx     = m_amr->getDx()[a_level];
  const RealVect probLo = m_amr->getProbLo();

  // TLDR: We go through each solver and add the number of PHYSICAL particles per cell to a_ppc.

  FArrayBox& ppcRegular = a_ppc.getFArrayBox();

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();
    const int                 idx    = solverIt.index();

    ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

    // Cell-sort the leaf and read each cell's particles straight out of its CSR range. This kernel only
    // sums weights, so there is nothing to extract into per-cell scratch containers.
    ParticleSoA<ItoParticle>& leaf = particles[a_level][a_din];
    leaf.sortByCell(a_box, dx * RealVect::Unit, probLo);

    // Regular cells kernel.
    auto regularKernel = [&](const IntVect& iv) -> void {
      Real num = 0.0;

      if (a_ebisbox.isRegular(iv)) {
        const std::pair<std::size_t, std::size_t> range = leaf.cellRange(a_box.index(iv));
        for (std::size_t i = range.first; i < range.second; i++) {
          num += leaf.weight(i);
        }
      }

      ppcRegular(iv, idx) = num;
    };

    // Irregular kernel -- note that only particles that lie inside the domain get to react.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect  iv           = vof.gridIndex();
      const RealVect normal       = a_ebisbox.normal(vof);
      const RealVect physCentroid = probLo + Location::position(Location::Cell::Boundary, vof, a_ebisbox, dx);

      Real num = 0.0;

      const std::pair<std::size_t, std::size_t> range = leaf.cellRange(a_box.index(iv));
      for (std::size_t i = range.first; i < range.second; i++) {
        const RealVect pos = leaf.position(i);
        if ((pos - physCentroid).dotProduct(normal) >= 0.0) {
          num += leaf.weight(i);
        }
      }

      a_ppc(vof, idx) = num;
    };

    // Run the kernels.
    VoFIterator& vofit = (*m_amr->getVofIterator(m_particleRealm, m_plasmaPhase)[a_level])[a_din];

    BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveCdrParticlesPerCell(EBAMRCellData& a_ppc) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveCdrParticlesPerCell(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveCdrParticlesPerCell(EBAMRCellData)" << endl;
  }

  CH_assert(a_ppc.getRealm() == m_fluidRealm);

  DataOps::setValue(a_ppc, 0.0);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->computeReactiveCdrParticlesPerCell(*a_ppc[lvl], lvl);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveCdrParticlesPerCell(LevelData<EBCellFAB>& a_ppc, const int a_level) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveCdrParticlesPerCell(LD<EBCellFAB>, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveCdrParticlesPerCell(LD<EBCellFAB>, int)" << endl;
  }

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_ppc.nComp() == numCdrSpecies);

  if (numCdrSpecies > 0) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[a_level];
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_level];
    const DataIterator&      dit   = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box      box     = dbl[din];
      const EBISBox& ebisbox = ebisl[din];

      this->computeReactiveCdrParticlesPerCell(a_ppc[din], a_level, din, box, ebisbox);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveCdrParticlesPerCell(EBCellFAB&      a_ppc,
                                                              const int       a_level,
                                                              const DataIndex a_din,
                                                              const Box       a_box,
                                                              const EBISBox&  a_ebisbox) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveCdrParticlesPerCell(EBCellFAB, int, DataIndex, Box, EBISBox)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveCdrParticlesPerCell(EBCellFAB, int, DataIndex, Box, EBISBox)" << endl;
  }

  constexpr Real zero = 0.0;

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_ppc.nComp() == numCdrSpecies);

  const Real     dx     = m_amr->getDx()[a_level];
  const Real     vol    = std::pow(dx, SpaceDim);
  const RealVect probLo = m_amr->getProbLo();

  // TLDR: We go through each solver and add the number of PHYSICAL particles per cell to a_ppc.
  FArrayBox& ppcRegular = a_ppc.getFArrayBox();

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();
    const int                 idx    = solverIt.index();

    const EBCellFAB& phi    = (*(solver->getPhi())[a_level])[a_din];
    const FArrayBox& phiReg = phi.getFArrayBox();

    // Regular cells kernel. Not vectorizable: the out-of-line a_ebisbox.isRegular(iv) guard blocks it, and a
    // branchless mask-multiply rewrite still does not vectorize on GCC ("no vectype for stmt" on the
    // floor/strided-component store, verified via opt-record), so the original guarded form is kept.
    auto regularKernel = [&](const IntVect& iv) -> void {
      if (a_ebisbox.isRegular(iv)) {
        ppcRegular(iv, idx) = std::max(zero, std::floor(phiReg(iv, 0) * vol));
      }
    };

    // Irregular kernel -- note that only particles that lie inside the domain get to react.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const Real kappa = a_ebisbox.volFrac(vof);

      a_ppc(vof, idx) = std::max(zero, std::floor(kappa * phi(vof, 0) * vol));
    };

    // Run the kernels.
    VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_level])[a_din];

    BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveMeanEnergiesPerCell(EBAMRCellData& a_meanEnergies) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveMaeanEnergiesPerCell(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveMaeanEnergiesPerCell(EBAMRCellData)" << endl;
  }

  CH_assert(a_meanEnergies.getRealm() == m_particleRealm);

  DataOps::setValue(a_meanEnergies, 0.0);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->computeReactiveMeanEnergiesPerCell(*a_meanEnergies[lvl], lvl);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveMeanEnergiesPerCell(LevelData<EBCellFAB>& a_meanEnergies,
                                                              const int             a_level) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveMeanEnergiesPerCell(LD<EBCellFAB>, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveMeanEnergiesPerCell(LD<EBCellFAB>, int)" << endl;
  }

  const int numPlasmaSpecies = m_physics->getNumItoSpecies();

  CH_assert(a_meanEnergies.nComp() == numPlasmaSpecies);

  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_particleRealm)[a_level];
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[a_level];
  const DataIterator&      dit   = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      box     = dbl[din];
    const EBISBox& ebisbox = ebisl[din];

    this->computeReactiveMeanEnergiesPerCell(a_meanEnergies[din], a_level, din, box, ebisbox);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeReactiveMeanEnergiesPerCell(EBCellFAB&      a_meanEnergies,
                                                              const int       a_level,
                                                              const DataIndex a_din,
                                                              const Box       a_box,
                                                              const EBISBox&  a_ebisbox) noexcept
{
  CH_TIME("ItoKMCStepper::computeReactiveMeanEnergiesPerCell(EBCellFABint, DataIndex, Box, EBISBox)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeReactiveMeanEnergiesPerCell(EBCellFABint, DataIndex, Box, EBISBox))" << endl;
  }

  const int numPlasmaSpecies = m_physics->getNumItoSpecies();

  CH_assert(a_meanEnergies.nComp() == numPlasmaSpecies);

  const Real     dx     = m_amr->getDx()[a_level];
  const RealVect probLo = m_amr->getProbLo();

  // Get single-valued data.
  FArrayBox& meanEnergiesReg = a_meanEnergies.getFArrayBox();

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();
    const int                 idx    = solverIt.index();

    ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

    // Cell-sort the leaf and read each cell's particles straight out of its CSR range. This kernel only
    // accumulates weights and energies, so there is nothing to extract into per-cell scratch containers.
    ParticleSoA<ItoParticle>& leaf = particles[a_level][a_din];
    leaf.sortByCell(a_box, dx * RealVect::Unit, probLo);

    // Regular grid cells.
    auto regularKernel = [&](const IntVect& iv) -> void {
      if (a_ebisbox.isRegular(iv)) {
        Real totalWeight = 0.0;
        Real totalEnergy = 0.0;

        const std::pair<std::size_t, std::size_t> range = leaf.cellRange(a_box.index(iv));
        for (std::size_t i = range.first; i < range.second; i++) {
          const Real w = leaf.weight(i);
          totalWeight += w;
          totalEnergy += w * leaf.template get<&ItoParticle::energy>(i);
        }

        if (totalWeight > 0.0) {
          meanEnergiesReg(iv, idx) = totalEnergy / totalWeight;
        }
        else {
          meanEnergiesReg(iv, idx) = 0.0;
        }
      }
    };

    // Irregular cells -- note that only valid particles get to play with us.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const IntVect  iv         = vof.gridIndex();
      const RealVect normal     = a_ebisbox.normal(vof);
      const RealVect ebCentroid = probLo + Location::position(Location::Cell::Boundary, vof, a_ebisbox, dx);

      Real totalWeight = 0.0;
      Real totalEnergy = 0.0;

      const std::pair<std::size_t, std::size_t> range = leaf.cellRange(a_box.index(iv));
      for (std::size_t i = range.first; i < range.second; i++) {
        const RealVect pos = leaf.position(i);

        if ((pos - ebCentroid).dotProduct(normal) >= 0.0) {
          const Real w = leaf.weight(i);
          totalWeight += w;
          totalEnergy += w * leaf.template get<&ItoParticle::energy>(i);
        }
      }

      if (totalWeight > 0.0) {
        meanEnergiesReg(iv, idx) = totalEnergy / totalWeight;
      }
      else {
        meanEnergiesReg(iv, idx) = 0.0;
      }
    };

    // Run the kernels.
    VoFIterator& vofit = (*m_amr->getVofIterator(m_particleRealm, m_plasmaPhase)[a_level])[a_din];

    BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
    BoxLoops::loop(vofit, irregularKernel);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::advanceReactionNetwork(EBAMRCellData&                      a_physicsDt,
                                                  const EBAMRCellData&                a_electricField,
                                                  const Vector<const EBAMRCellData*>& a_densitiesIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsCDR,
                                                  const Real                          a_dt) noexcept
{
  CH_TIMERS("ItoKMCStepper::advanceReactionNetwork");
  CH_TIMER("ItoKMCStepper::advanceReactionNetwork::compute_ppc", t1);
  CH_TIMER("ItoKMCStepper::advanceReactionNetwork::integrate_network", t2);
  CH_TIMER("ItoKMCStepper::advanceReactionNetwork::copies", t3);
  CH_TIMER("ItoKMCStepper::advanceReactionNetwork::reconcile_particles", t4);
  CH_TIMER("ItoKMCStepper::advanceReactionNetwork::reconcile_cdr", t5);
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceReactionNetwork" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  // Particles and photons per cell for the reaction network. A group without species still gets one component,
  // because the kernels take the holders by reference.
  const int ghost            = m_amr->getNumberOfGhostCells();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numItoComp       = std::max(numItoSpecies, 1);
  const int numCdrComp       = std::max(numCdrSpecies, 1);
  const int numPhotonComp    = std::max(numPhotonSpecies, 1);

  Scratch<EBAMRCellData> fluidPPC              = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                       m_plasmaPhase,
                                                                       numPlasmaSpecies,
                                                                       ghost);
  Scratch<EBAMRCellData> particleItoPPC        = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                             m_plasmaPhase,
                                                                             numItoComp,
                                                                             ghost);
  Scratch<EBAMRCellData> particleOldItoPPC     = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                                m_plasmaPhase,
                                                                                numItoComp,
                                                                                ghost);
  Scratch<EBAMRCellData> fluidCdrPPC           = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                          m_plasmaPhase,
                                                                          numCdrComp,
                                                                          ghost);
  Scratch<EBAMRCellData> fluidOldCdrPPC        = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                             m_plasmaPhase,
                                                                             numCdrComp,
                                                                             ghost);
  Scratch<EBAMRCellData> particleCdrProduction = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                                    m_plasmaPhase,
                                                                                    numCdrComp,
                                                                                    ghost);
  Scratch<EBAMRCellData> particleYPC           = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                          m_plasmaPhase,
                                                                          numPhotonComp,
                                                                          ghost);
  Scratch<EBAMRCellData> fluidYPC              = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                       m_plasmaPhase,
                                                                       numPhotonComp,
                                                                       ghost);

  CH_assert(a_electricField.getRealm() == m_fluidRealm);
  CH_assert(a_dt > 0.0);

  // Compute the number of reactive particles for both Ito and CDR species. Also do a backup of the initial number
  // of particles per cell. This is required when reconciling the results lateron.
  CH_START(t1);
  if (numItoSpecies > 0) {
    this->computeReactiveItoParticlesPerCell(*particleItoPPC);

    const Interval srcInterv(0, numItoSpecies - 1);
    const Interval dstInterv(0, numItoSpecies - 1);

    m_amr->copyData(*fluidPPC, *particleItoPPC, dstInterv, srcInterv);

    DataOps::copy(*particleOldItoPPC, *particleItoPPC);
  }
  if (numCdrSpecies > 0) {
    this->computeReactiveCdrParticlesPerCell(*fluidCdrPPC);

    const Interval srcInterv(0, numCdrSpecies - 1);
    const Interval dstInterv(numItoSpecies, numItoSpecies + numCdrSpecies - 1);

    m_amr->copyData(*fluidPPC, *fluidCdrPPC, dstInterv, srcInterv);

    DataOps::copy(*fluidOldCdrPPC, *fluidCdrPPC);
  }

  DataOps::setValue(*fluidYPC, 0.0);
  DataOps::setValue(*particleYPC, 0.0);
  CH_STOP(t1);

  // Advance the reaction network which gives us a new number of particles per cell, as well as the number of
  // photons that need to be generated per cell.
  CH_START(t2);
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->advanceReactionNetwork(*(*fluidPPC)[lvl],
                                 *(*fluidYPC)[lvl],
                                 *a_physicsDt[lvl],
                                 *a_electricField[lvl],
                                 a_densitiesIto,
                                 a_densityGradientsIto,
                                 a_densityGradientsCDR,
                                 lvl,
                                 a_dt);
  }
  CH_STOP(t2);

  // Copy the results back to the holders that hold the number of particles per cell for Ito/Cdr solvers.
  CH_START(t3);
  if (numItoSpecies > 0) {
    const Interval srcInterv(0, numItoSpecies - 1);
    const Interval dstInterv(0, numItoSpecies - 1);

    m_amr->copyData(*particleItoPPC, *fluidPPC, dstInterv, srcInterv);
  }
  if (numCdrSpecies > 0) {
    const Interval srcInterv(numItoSpecies, numItoSpecies + numCdrSpecies - 1);
    const Interval dstInterv(0, numCdrSpecies - 1);

    m_amr->copyData(*fluidCdrPPC, *fluidPPC, dstInterv, srcInterv);
  }
  if (numPhotonSpecies > 0) {
    m_amr->copyData(*particleYPC, *fluidYPC);
  }
  CH_STOP(t3);

  // Turn the per-cell CDR result into the quantities the reconciliation below needs. fluidCdrPPC holds the new
  // count and fluidOldCdrPPC the old one, so their difference is the change the network computed; both holders
  // are dead afterwards and are reused to carry the result.
  //
  // Under CdrProductInjection::Particle the change is split by sign, and only the PRODUCTION becomes particles:
  // that is the half of the change that happens at a point in the cell and therefore has a sub-cell position to be
  // consistent about. Mass removed from a CDR species is proportional to the cell-averaged density, which carries
  // no sub-cell information, so it stays in the cell it was taken from. fluidCdrPPC then holds the removal (and,
  // after the deposition below, the total change) and fluidOldCdrPPC the production.
  //
  // Under CdrProductInjection::Mesh there is nothing to split -- the whole change goes into the cell it was
  // computed in, and fluidCdrPPC carries it straight to reconcileCdrDensities().
  CH_START(t4);
  if (numCdrSpecies > 0) {
    DataOps::incr(*fluidCdrPPC, *fluidOldCdrPPC, -1.0);

    if (m_cdrProductInjection == CdrProductInjection::Particle) {
      const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& vofIter = m_amr->getVofIterator(m_fluidRealm,
                                                                                            m_plasmaPhase);

      DataOps::copy(*fluidOldCdrPPC, *fluidCdrPPC);

      DataOps::floor(*fluidOldCdrPPC, 0.0, vofIter);
      DataOps::roof(*fluidCdrPPC, 0.0, vofIter);

      m_amr->copyData(*particleCdrProduction, *fluidOldCdrPPC);
    }
  }

  for (int i = 0; i < m_cdrProducts.size(); i++) {
    m_cdrProducts[i]->clearParticles();
    m_cdrProducts[i]->organizeParticlesByCell();
  }

  // Reconcile the results -- for the discrete solvers we add/remove particles/photons, and the CDR production is
  // turned into the particles that the deposition below puts on the mesh.
  this->reconcileParticles(*particleItoPPC,
                           *particleOldItoPPC,
                           *particleYPC,
                           *particleCdrProduction,
                           m_electricFieldParticle);
  CH_STOP(t4);

  // Deposit the CDR products and add them to the removal already in fluidCdrPPC, giving the total per-cell change.
  CH_START(t5);
  this->depositCdrProducts(*fluidCdrPPC);

  this->reconcileCdrDensities(*fluidCdrPPC, a_dt);
  CH_STOP(t5);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::depositCdrProducts(EBAMRCellData& a_cdrChange) noexcept
{
  CH_TIME("ItoKMCStepper::depositCdrProducts");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositCdrProducts" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1    = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> particleScratch1 = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                               m_plasmaPhase,
                                                                               1,
                                                                               m_amr->getNumberOfGhostCells());

  // copyData fills only the valid cells of fluidScratch1, but all of it is added below, ghost cells included.
  DataOps::setValue(*fluidScratch1, 0.0);

  CH_assert(a_cdrChange.getRealm() == m_fluidRealm);

  // Species whose product container is empty on EVERY rank deposit identically zero, so the whole block
  // below -- a halo deposition (which alone is ~3L-1 synchronizing stages), a cross-realm copy, and two
  // hierarchy-wide passes -- adds nothing to a_cdrChange.
  //
  // The test must be global because the work being skipped is collective: every rank has to reach the
  // same verdict for every species. One Allreduce over the whole vector answers it for all of them, and
  // the local counts it reduces are free (the containers track their own size).
  Vector<long long int> numProducts(m_cdrProducts.size(), 0LL);

  for (int i = 0; i < m_cdrProducts.size(); i++) {
    numProducts[i] = static_cast<long long int>(m_cdrProducts[i]->getNumberOfValidParticlesLocal());
  }

  ParallelOps::sum(numProducts);

  // Under CdrProductInjection::Particle the products go down through ItoSolver::depositWeight, so they get the Ito
  // solvers' deposition in full -- kernel, coarse-fine strategy, cut-cell strategy and the mirror/redistribution
  // passes that go with it. That is the whole point: the two halves of a reaction then spread over the mesh the same
  // way, cut cells included. Any solver will do, since they all parse the same 'ItoSolver.deposition*' keys.
  //
  // Taking the cut-cell strategy from the solver is also why reconcileCdrDensities() skips the reactive
  // redistribution in this mode. The in-cell path is written in the kappa*n convention -- computeReactive-
  // CdrParticlesPerCell() reads a cut cell as kappa*phi*V and reconcileCdrDensities() writes it back as
  // phi += change/V, so a cut-cell reaction is damped by kappa and 'redistribute_cdr' exists to push the
  // resulting (1-kappa) share back out. A production deposited by the Ito solver carries the solver's cut-cell
  // normalization instead, so there is no such damping left for the redistribution to correct.
  //
  // Under CdrProductInjection::Mesh the only particles that reach here are the photoionization products, which have
  // no in-cell representation to fall back on. They are put down NGP with no cut-cell treatment, which is what the
  // code did before the chemistry products could become particles.
  const bool useItoDeposition = (m_cdrProductInjection == CdrProductInjection::Particle) &&
                                (m_physics->getNumItoSpecies() > 0);

  for (int i = 0; i < m_cdrProducts.size(); i++) {
    if (numProducts[i] == 0LL) {
      continue;
    }

    m_cdrProducts[i]->organizeParticlesByPatch();

    if (useItoDeposition) {
      const auto& solver = m_ito->getSolvers()[0];

      solver->depositWeight(*particleScratch1,
                            *m_cdrProducts[i],
                            solver->getDeposition(),
                            solver->getCoarseFineDeposition());
    }
    else {
      m_amr->depositWeight(*particleScratch1,
                           m_particleRealm,
                           m_plasmaPhase,
                           *m_cdrProducts[i],
                           DepositionType::NGP,
                           CoarseFineDeposition::Halo,
                           IrregularDeposition::NGP);
    }

    m_amr->copyData(*fluidScratch1, *particleScratch1);
    DataOps::volumeScale(*fluidScratch1, m_amr->getDx());

    EBAMRCellData cdrChange = m_amr->slice(a_cdrChange, Interval(i, i));

    DataOps::incr(cdrChange, *fluidScratch1, 1.0);

    m_cdrProducts[i]->clearParticles();
  }
}

template <typename I, typename C, typename R, typename F>
inline void
ItoKMCStepper<I, C, R, F>::advanceReactionNetwork(LevelData<EBCellFAB>&               a_particlesPerCell,
                                                  LevelData<EBCellFAB>&               a_newPhotonsPerCell,
                                                  LevelData<EBCellFAB>&               a_physicsDt,
                                                  const LevelData<EBCellFAB>&         a_electricField,
                                                  const Vector<const EBAMRCellData*>& a_densitiesIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsCDR,
                                                  const int                           a_level,
                                                  const Real                          a_dt) const noexcept
{
  CH_TIME("ItoKMCStepper::advanceReactionNetwork(LD<EBCellFAB>x3, int, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceReactionNetwork(LD<EBCellFAB>x3, int, Real)" << endl;
  }

  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(a_particlesPerCell.nComp() == numPlasmaSpecies);
  CH_assert(a_newPhotonsPerCell.nComp() == numPhotonSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_fluidRealm)[a_level];
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel
  {
    m_physics->defineKMC();

#pragma omp for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      this->advanceReactionNetwork(a_particlesPerCell[din],
                                   a_newPhotonsPerCell[din],
                                   a_physicsDt[din],
                                   a_electricField[din],
                                   a_densitiesIto,
                                   a_densityGradientsIto,
                                   a_densityGradientsCDR,
                                   a_level,
                                   din,
                                   dbl[din],
                                   m_amr->getDx()[a_level],
                                   a_dt);
    }

    m_physics->killKMC();
  }
}

template <typename I, typename C, typename R, typename F>
inline void
ItoKMCStepper<I, C, R, F>::advanceReactionNetwork(EBCellFAB&                          a_particlesPerCell,
                                                  EBCellFAB&                          a_newPhotonsPerCell,
                                                  EBCellFAB&                          a_physicsDt,
                                                  const EBCellFAB&                    a_electricField,
                                                  const Vector<const EBAMRCellData*>& a_densitiesIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsIto,
                                                  const Vector<const EBAMRCellData*>& a_densityGradientsCDR,
                                                  const int                           a_level,
                                                  const DataIndex                     a_din,
                                                  const Box                           a_box,
                                                  const Real                          a_dx,
                                                  const Real                          a_dt) const noexcept
{
  CH_TIME("ItoKMCStepper::advanceReactionNetwork(EBCellFABx3, int, DataIndex, Box, Realx2)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceReactionNetwork(EBCellFABx3, int, DataIndex, Box, Realx2)" << endl;
  }

  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(a_particlesPerCell.nComp() == numPlasmaSpecies);
  CH_assert(a_newPhotonsPerCell.nComp() == numPhotonSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  // Geometric information that we require.
  const RealVect probLo  = m_amr->getProbLo();
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[a_level][a_din];

  const FArrayBox& electricFieldReg = a_electricField.getFArrayBox();

  // Storage used by physics interface.
  Vector<Physics::ItoKMC::FPR> particles(numPlasmaSpecies);
  Vector<Physics::ItoKMC::FPR> newPhotons(numPhotonSpecies);
  Vector<Real>                 meanEnergies(numPlasmaSpecies);
  Vector<Real>                 energySources(numPlasmaSpecies);
  Vector<Real>                 densities(numPlasmaSpecies, 0.0);
  Vector<RealVect>             densityGradients(numPlasmaSpecies, RealVect::Zero);

  // Populate single-valued data.
  FArrayBox& particlesPerCellReg = a_particlesPerCell.getFArrayBox();
  FArrayBox& newPhotonsReg       = a_newPhotonsPerCell.getFArrayBox();

  // Handle to densities and density gradients for CDR and Ito species.
  Vector<const EBCellFAB*> densitiesIto(numItoSpecies);
  Vector<const EBCellFAB*> densityGradientsIto(numItoSpecies);
  Vector<const FArrayBox*> densitiesItoReg(numItoSpecies);
  Vector<const FArrayBox*> densityGradientsItoReg(numItoSpecies);

  Vector<const EBCellFAB*> densitiesCDR(numCdrSpecies);
  Vector<const EBCellFAB*> densityGradientsCDR(numCdrSpecies);
  Vector<const FArrayBox*> densitiesCDRReg(numCdrSpecies);
  Vector<const FArrayBox*> densityGradientsCDRReg(numCdrSpecies);

  // Handle to critical and non-critical time step containers.
  EBCellFAB& physicsDt = a_physicsDt;

  FArrayBox& physicsDtReg = physicsDt.getFArrayBox();

  physicsDt.setVal(std::numeric_limits<Real>::max());

  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>& solver = it();

    const int i = it.index();

    densitiesIto[i]           = &(*(*a_densitiesIto[i])[a_level])[a_din];
    densitiesItoReg[i]        = &(densitiesIto[i]->getFArrayBox());
    densityGradientsIto[i]    = &(*(*a_densityGradientsIto[i])[a_level])[a_din];
    densityGradientsItoReg[i] = &(densityGradientsIto[i]->getFArrayBox());
  }

  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>& solver = it();
    const EBAMRCellData&            phi    = solver->getPhi();

    const int i = it.index();

    densitiesCDR[i]           = &(*phi[a_level])[a_din];
    densitiesCDRReg[i]        = &(densitiesCDR[i]->getFArrayBox());
    densityGradientsCDR[i]    = &(*(*a_densityGradientsCDR[i])[a_level])[a_din];
    densityGradientsCDRReg[i] = &(densityGradientsCDR[i]->getFArrayBox());
  }

  // Handle to valid grid cells.
  const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_fluidRealm)[a_level])[a_din];

  // Regular cells
  auto regularKernel = [&](const IntVect& iv) -> void {
    if (ebisbox.isRegular(iv) && validCells(iv, 0)) {
      const RealVect pos = probLo + a_dx * (RealVect(iv) + 0.5 * RealVect::Unit);
      const RealVect E   = RealVect(D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));

      // Populate the data holders that the physics interface requires.
      for (int i = 0; i < numPlasmaSpecies; i++) {
        particles[i] = llround(particlesPerCellReg(iv, i));
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        newPhotons[i] = 0LL;
      }

      // Populate gradients.
      for (int i = 0; i < numItoSpecies; i++) {
        densities[i]        = (*densitiesItoReg[i])(iv, 0);
        densityGradients[i] = RealVect(D_DECL((*densityGradientsItoReg[i])(iv, 0),
                                              (*densityGradientsItoReg[i])(iv, 1),
                                              (*densityGradientsItoReg[i])(iv, 2)));
      }

      for (int i = 0; i < numCdrSpecies; i++) {
        densities[numItoSpecies + i]        = (*densitiesCDRReg[i])(iv, 0);
        densityGradients[numItoSpecies + i] = RealVect(D_DECL((*densityGradientsCDRReg[i])(iv, 0),
                                                              (*densityGradientsCDRReg[i])(iv, 1),
                                                              (*densityGradientsCDRReg[i])(iv, 2)));
      }

      // Do the physics advance.
      Real physDt = std::numeric_limits<Real>::max();

      m_physics->advanceKMC(particles, newPhotons, physDt, densities, densityGradients, a_dt, E, pos, a_dx, 1.0);

      // Repopulate the input data holders with the new number of particles/photons per cell.
      for (int i = 0; i < numPlasmaSpecies; i++) {
        particlesPerCellReg(iv, i) = 1.0 * particles[i];
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        newPhotonsReg(iv, i) = 1.0 * newPhotons[i];
      }

      physicsDtReg(iv, 0) = physDt;
    }
  };

  // Irregular cells
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const IntVect iv = vof.gridIndex();

    if (ebisbox.isIrregular(iv) && validCells(iv, 0)) {
      const Real     kappa = ebisbox.volFrac(vof);
      const RealVect pos   = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, a_dx);
      const RealVect E = RealVect(D_DECL(a_electricField(vof, 0), a_electricField(vof, 1), a_electricField(vof, 2)));

      // Initialize for this cell.
      for (int i = 0; i < numPlasmaSpecies; i++) {
        particles[i] = llround(a_particlesPerCell(vof, i));
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        newPhotons[i] = 0LL;
      }

      // Populate gradients.
      for (int i = 0; i < numItoSpecies; i++) {
        densities[i]        = (*densitiesIto[i])(vof, 0);
        densityGradients[i] = RealVect(D_DECL((*densityGradientsIto[i])(vof, 0),
                                              (*densityGradientsIto[i])(vof, 1),
                                              (*densityGradientsIto[i])(vof, 2)));
      }

      for (int i = 0; i < numCdrSpecies; i++) {
        densities[numItoSpecies + i]        = (*densitiesCDR[i])(vof, 0);
        densityGradients[numItoSpecies + i] = RealVect(D_DECL((*densityGradientsCDR[i])(vof, 0),
                                                              (*densityGradientsCDR[i])(vof, 1),
                                                              (*densityGradientsCDR[i])(vof, 2)));
      }

      // Do the physics advance
      Real physDt = std::numeric_limits<Real>::max();

      m_physics->advanceKMC(particles, newPhotons, physDt, densities, densityGradients, a_dt, E, pos, a_dx, kappa);

      // Repopulate the input data holders with the new number of particles/photons per cell.
      for (int i = 0; i < numPlasmaSpecies; i++) {
        a_particlesPerCell(vof, i) = 1.0 * particles[i];
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        a_newPhotonsPerCell(vof, i) = 1.0 * newPhotons[i];
      }

      physicsDt(vof, 0) = physDt;
    }
  };

  // Run the kernels. Not vectorizable: the core m_physics->advanceKMC stochastic reaction advance is a
  // virtual call per cell with per-cell std::vector state -- inherently scalar (this is the hot reaction path
  // but cannot vectorize).
  VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[a_level])[a_din];

  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  BoxLoops::loop(vofit, irregularKernel);
}

template <typename I, typename C, typename R, typename F>
inline void
ItoKMCStepper<I, C, R, F>::reconcileParticles(const EBAMRCellData& a_newParticlesPerCell,
                                              const EBAMRCellData& a_oldParticlesPerCell,
                                              const EBAMRCellData& a_newPhotonsPerCell,
                                              const EBAMRCellData& a_cdrProduction,
                                              const EBAMRCellData& a_electricField) const noexcept
{
  CH_TIME("ItoKMCStepper::reconcileParticles(EBAMRCellDatax4)");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileParticles(EBAMRCellDatax4)";
  }

  CH_assert(a_newParticlesPerCell.getRealm() == m_particleRealm);
  CH_assert(a_oldParticlesPerCell.getRealm() == m_particleRealm);
  CH_assert(a_newPhotonsPerCell.getRealm() == m_particleRealm);
  CH_assert(a_cdrProduction.getRealm() == m_particleRealm);
  CH_assert(a_electricField.getRealm() == m_particleRealm);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->reconcileParticles(*a_newParticlesPerCell[lvl],
                             *a_oldParticlesPerCell[lvl],
                             *a_newPhotonsPerCell[lvl],
                             *a_cdrProduction[lvl],
                             *a_electricField[lvl],
                             lvl);
  }
}

template <typename I, typename C, typename R, typename F>
inline void
ItoKMCStepper<I, C, R, F>::reconcileParticles(const LevelData<EBCellFAB>& a_newParticlesPerCell,
                                              const LevelData<EBCellFAB>& a_oldParticlesPerCell,
                                              const LevelData<EBCellFAB>& a_newPhotonsPerCell,
                                              const LevelData<EBCellFAB>& a_cdrProduction,
                                              const LevelData<EBCellFAB>& a_electricField,
                                              const int                   a_level) const noexcept
{
  CH_TIME("ItoKMCStepper::reconcileParticles(LevelData<EBCellFAB>x4, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileParticles(LevelData<EBCellFAB>x4, int)" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(a_newParticlesPerCell.nComp() == numItoSpecies);
  CH_assert(a_oldParticlesPerCell.nComp() == numItoSpecies);
  CH_assert(a_newPhotonsPerCell.nComp() == numPhotonSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_particleRealm)[a_level];
  const DataIterator&      dit = dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    this->reconcileParticles(a_newParticlesPerCell[din],
                             a_oldParticlesPerCell[din],
                             a_newPhotonsPerCell[din],
                             a_cdrProduction[din],
                             a_electricField[din],
                             a_level,
                             din,
                             dbl[din],
                             m_amr->getDx()[a_level]);
  }
}

template <typename I, typename C, typename R, typename F>
inline void
ItoKMCStepper<I, C, R, F>::reconcileParticles(const EBCellFAB& a_newParticlesPerCell,
                                              const EBCellFAB& a_oldParticlesPerCell,
                                              const EBCellFAB& a_newPhotonsPerCell,
                                              const EBCellFAB& a_cdrProduction,
                                              const EBCellFAB& a_electricField,
                                              const int        a_level,
                                              const DataIndex  a_din,
                                              const Box        a_box,
                                              const Real       a_dx) const noexcept
{
  CH_TIMERS("ItoKMCStepper::reconcileParticles(patch)");
  CH_TIMER("ItoKMCStepper::reconcileParticles(patch)::collect_ptr", t1);
  CH_TIMER("ItoKMCStepper::reconcileParticles(patch)::regular_cells", t2);
  CH_TIMER("ItoKMCStepper::reconcileParticles(patch)::irregular_cells", t3);
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileParticles(patch)" << endl;
  }

  // clang-format off
  // TLDR: This is the main routine for generating new particles/photons after the chemistry advance have finished. We have
  //       already computed the number of particles in each grid cell, and we now need to generate them. To do that we use
  //       the reconciliation routines from the physics interface, which takes the per-cell responsibility for that. The main
  //       work done in this routine is to expose the per-patch data to per-cell data that the physics interface can then use.
  // clang-format on

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(a_newParticlesPerCell.nComp() == numItoSpecies);
  CH_assert(a_oldParticlesPerCell.nComp() == numItoSpecies);
  CH_assert(a_newPhotonsPerCell.nComp() == numPhotonSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  // Geometric information that we need.
  const RealVect probLo  = m_amr->getProbLo();
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[a_level][a_din];

  CH_START(t1);
  // List of valid grid cells
  const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_particleRealm)[a_level])[a_din];

  // Regular electric field cells
  const FArrayBox& electricFieldReg = a_electricField.getFArrayBox();

  // Per-cell SoA scratch: one ParticleSoA<P> per grid cell, indexed by Box::index(iv). The Ito bulk leaves
  // and the bulk/source photon leaves are cell-sorted and split into these; the mutated scratches are rebuilt
  // into the SoA leaves after the kernels run. The CDR photoionization products use ParticleSoA<NoPayload>.
  std::vector<std::vector<ParticleSoA<ItoParticle>>> itoCells(numItoSpecies);
  std::vector<std::vector<ParticleSoA<Photon>>>      bulkPhotonCells(numPhotonSpecies);
  std::vector<std::vector<ParticleSoA<Photon>>>      sourcePhotonCells(numPhotonSpecies);
  std::vector<std::vector<ParticleSoA<NoPayload>>>   cdrCells(numCdrSpecies);

  // Build the per-cell Ito scratch from the SoA bulk leaves.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    ParticleContainer<ItoParticle>& solverParticles = solverIt()->getParticles(ItoSolver::WhichContainer::Bulk);

    binLeafToCells(itoCells[idx], solverParticles[a_level][a_din], a_box, a_dx, probLo);
  }

  // Build the per-cell CDR photoionization-product scratch from the SoA leaves.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    binLeafToCells(cdrCells[idx], (*m_cdrProducts[idx])[a_level][a_din], a_box, a_dx, probLo);
  }

  // Build the per-cell photon scratch from the SoA bulk/source photon leaves.
  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    ParticleContainer<Photon>& solverBulkPhotons   = solverIt()->getBulkPhotons();
    ParticleContainer<Photon>& solverSourcePhotons = solverIt()->getSourcePhotons();

    binLeafToCells(bulkPhotonCells[idx], solverBulkPhotons[a_level][a_din], a_box, a_dx, probLo);
    binLeafToCells(sourcePhotonCells[idx], solverSourcePhotons[a_level][a_din], a_box, a_dx, probLo);
  }

  // The physics interface takes the physical number of particles/photons as arguments
  // to the reconciliation routines. These need to be set from the input arguments; this is the
  // storage we use in the grid cells.
  Vector<Physics::ItoKMC::FPR> numNewParticles(numItoSpecies);
  Vector<Physics::ItoKMC::FPR> numOldParticles(numItoSpecies);
  Vector<Physics::ItoKMC::FPR> numNewPhotons(numPhotonSpecies);

  Vector<long long> numNewCdrParticles(numCdrSpecies);

  // Under CdrProductInjection::Mesh the production never becomes particles, and a_cdrProduction is not filled at
  // all, so neither it nor the kernels below may be read.
  const bool injectCdrProducts = (m_cdrProductInjection == CdrProductInjection::Particle);

  // The physics interface also takes the actual particles/photons as argument to its reconciliation routines. This
  // is the storage we use for these; note that it is repopulated in every grid cell (pointing at the per-cell
  // SoA scratch above). CDR products remain AoS lists.
  Vector<ParticleSoA<ItoParticle>*> itoParticles(numItoSpecies);
  Vector<ParticleSoA<NoPayload>*>   cdrParticles(numCdrSpecies);
  Vector<ParticleSoA<Photon>*>      bulkPhotons(numPhotonSpecies);
  Vector<ParticleSoA<Photon>*>      sourcePhotons(numPhotonSpecies);
  CH_STOP(t1);

  // Regular cells
  auto regularKernel = [&](const IntVect& iv) -> void {
    if (ebisbox.isRegular(iv) && validCells(iv)) {
      const RealVect electricField = RealVect(
        D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));
      const RealVect cellPos       = probLo + a_dx * (RealVect(iv) + 0.5 * RealVect::Unit);
      const RealVect centroidPos   = RealVect::Zero;
      const RealVect lo            = -0.5 * RealVect::Unit;
      const RealVect hi            = 0.5 * RealVect::Unit;
      const RealVect bndryCentroid = RealVect::Zero;
      const RealVect bndryNormal   = RealVect::Zero;
      const Real     kappa         = 1.0;

      // Populate the per-cell Ito data
      for (int i = 0; i < numItoSpecies; i++) {
        itoParticles[i]    = &itoCells[i][a_box.index(iv)];
        numNewParticles[i] = llround(a_newParticlesPerCell.getSingleValuedFAB()(iv, i));
        numOldParticles[i] = llround(a_oldParticlesPerCell.getSingleValuedFAB()(iv, i));
      }

      // Populate the per-cell CDR data
      for (int i = 0; i < numCdrSpecies; i++) {
        cdrParticles[i]       = &cdrCells[i][a_box.index(iv)];
        numNewCdrParticles[i] = injectCdrProducts ? llround(a_cdrProduction.getSingleValuedFAB()(iv, i)) : 0LL;
      }

      // Populate the per-cell photon data.
      for (int i = 0; i < numPhotonSpecies; i++) {
        bulkPhotons[i]   = &bulkPhotonCells[i][a_box.index(iv)];
        sourcePhotons[i] = &sourcePhotonCells[i][a_box.index(iv)];

        numNewPhotons[i] = llround(a_newPhotonsPerCell.getSingleValuedFAB()(iv, i));

        // sourcePhotons will hold the NEW number of photons to be generated -- it should already
        // have been cleared in upstream code but I'm leaving this in for safety.
        sourcePhotons[i]->clear();
      }

      // Turn the CDR production into particles, so that it reaches the mesh through the same deposition kernel as
      // the Ito products rather than landing in this cell alone. Deposited by depositCdrProducts(). A zero
      // production makes this a no-op, which is what CdrProductInjection::Mesh relies on.
      //
      // Runs BEFORE the Ito reconciliation so that both halves of a reaction see the same Ito particles. Under
      // ParticlePlacement::Downstream that is what keeps the downstream region identical for the two: the Ito
      // products below are placed downstream and so cannot move it, but the photoionization products are placed at
      // the absorption position and can.
      m_physics->reconcileCdrParticles(cdrParticles,
                                       itoParticles,
                                       numNewCdrParticles,
                                       electricField,
                                       cellPos,
                                       centroidPos,
                                       lo,
                                       hi,
                                       bndryCentroid,
                                       bndryNormal,
                                       a_dx,
                                       kappa);

      // Reconcile the ItoSolver particles -- this either removes weight from the original particles (if we lost
      // physical particles) or adds new particles (if we gained physical particles)
      m_physics->reconcileParticles(itoParticles,
                                    numNewParticles,
                                    numOldParticles,
                                    electricField,
                                    cellPos,
                                    centroidPos,
                                    lo,
                                    hi,
                                    bndryCentroid,
                                    bndryNormal,
                                    a_dx,
                                    kappa);

      // Reconcile the photon solver. This will generate new computational photons that are later added to the Monte
      // Carlo photon solvers.
      m_physics->reconcilePhotons(sourcePhotons,
                                  numNewPhotons,
                                  cellPos,
                                  centroidPos,
                                  lo,
                                  hi,
                                  bndryCentroid,
                                  bndryNormal,
                                  a_dx,
                                  kappa);

      // Add the photoionization term. This will adds new particles from the photoionization reactions.
      m_physics->reconcilePhotoionization(itoParticles, cdrParticles, bulkPhotons);

      // NOTE: Super-particles are not merged here. The time stepper merges them after the whole chemistry
      //       advance, through ItoSolver::makeSuperparticles(), so that both the per-cell and the AMR-wide
      //       merge algorithms are supported.
    }
  };

  // Irregular cells
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const IntVect iv = vof.gridIndex();
    if (ebisbox.isIrregular(iv) && validCells(iv, 0)) {
      const RealVect electricField = RealVect(
        D_DECL(a_electricField(vof, 0), a_electricField(vof, 1), a_electricField(vof, 2)));
      const RealVect cellPos       = probLo + Location::position(Location::Cell::Center, vof, ebisbox, a_dx);
      const RealVect centroidPos   = ebisbox.centroid(vof);
      const RealVect bndryCentroid = ebisbox.bndryCentroid(vof);
      const RealVect bndryNormal   = ebisbox.normal(vof);
      const Real     kappa         = ebisbox.volFrac(vof);

      // Compute the minimum bounding box that encloses this cut-cell.
      RealVect lo = -0.5 * RealVect::Unit;
      RealVect hi = 0.5 * RealVect::Unit;
      if (kappa < 1.0) {
        DataOps::computeMinValidBox(lo, hi, bndryNormal, bndryCentroid);
      }

      // Populate the per-cell particle data.
      for (int i = 0; i < numItoSpecies; i++) {
        itoParticles[i]    = &itoCells[i][a_box.index(iv)];
        numNewParticles[i] = llround(a_newParticlesPerCell(vof, i));
        numOldParticles[i] = llround(a_oldParticlesPerCell(vof, i));
      }

      // Populate the per-cell CDR data
      for (int i = 0; i < numCdrSpecies; i++) {
        cdrParticles[i]       = &cdrCells[i][a_box.index(iv)];
        numNewCdrParticles[i] = injectCdrProducts ? llround(a_cdrProduction(vof, i)) : 0LL;
      }

      // Populate the per-cell photon data.
      for (int i = 0; i < numPhotonSpecies; i++) {
        bulkPhotons[i]   = &bulkPhotonCells[i][a_box.index(iv)];
        sourcePhotons[i] = &sourcePhotonCells[i][a_box.index(iv)];

        numNewPhotons[i] = llround(a_newPhotonsPerCell(vof, i));

        // sourcePhotons will hold the NEW number of photons to be generated -- it should already
        // have been cleared in upstream code but I'm leaving this in for safety.
        sourcePhotons[i]->clear();
      }

      // Turn the CDR production into particles -- see the regular kernel above.
      m_physics->reconcileCdrParticles(cdrParticles,
                                       itoParticles,
                                       numNewCdrParticles,
                                       electricField,
                                       cellPos,
                                       centroidPos,
                                       lo,
                                       hi,
                                       bndryCentroid,
                                       bndryNormal,
                                       a_dx,
                                       kappa);

      // Reconcile the ItoSolver particles -- this either removes weight from the original particles (if we lost
      // physical particles) or adds new particles (if we gained physical particles)
      m_physics->reconcileParticles(itoParticles,
                                    numNewParticles,
                                    numOldParticles,
                                    electricField,
                                    cellPos,
                                    centroidPos,
                                    lo,
                                    hi,
                                    bndryCentroid,
                                    bndryNormal,
                                    a_dx,
                                    kappa);

      // Reconcile the photon solver. This will generate new computational photons that are later added to the Monte
      // Carlo photon solvers.
      m_physics->reconcilePhotons(sourcePhotons,
                                  numNewPhotons,
                                  cellPos,
                                  centroidPos,
                                  lo,
                                  hi,
                                  bndryCentroid,
                                  bndryNormal,
                                  a_dx,
                                  kappa);

      // Add the photoionization term. This will adds new particles from the photoionization reactions.
      m_physics->reconcilePhotoionization(itoParticles, cdrParticles, bulkPhotons);

      // NOTE: Super-particles are merged after the chemistry advance -- see the regular kernel above.
    }
  };

  // Run the kernels.
  VoFIterator& vofit = (*m_amr->getVofIterator(m_particleRealm, m_plasmaPhase)[a_level])[a_din];

  CH_START(t2);
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_box, regularKernel);
  CH_STOP(t2);

  CH_START(t3);
  BoxLoops::loop(vofit, irregularKernel);
  CH_STOP(t3);

  // SoA write-back: rebuild the Ito bulk leaves and the source-photon leaves from the mutated per-cell SoA
  // scratch (reconcile added/removed/merged Ito particles and generated source photons). The bulk-photon
  // scratch was read-only (photoionization), so it needs no write-back.
  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    ParticleContainer<ItoParticle>& solverParticles = solverIt()->getParticles(ItoSolver::WhichContainer::Bulk);

    rebuildLeafFromCells(solverParticles[a_level][a_din], itoCells[idx], a_box, a_dx, probLo);
  }

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    ParticleContainer<Photon>& solverSourcePhotons = solverIt()->getSourcePhotons();

    rebuildLeafFromCells(solverSourcePhotons[a_level][a_din], sourcePhotonCells[idx], a_box, a_dx, probLo);
  }

  // Rebuild the CDR photoionization-product leaves from the mutated per-cell scratch.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    rebuildLeafFromCells((*m_cdrProducts[idx])[a_level][a_din], cdrCells[idx], a_box, a_dx, probLo);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::reconcilePhotoionization() noexcept
{
  CH_TIME("ItoKMCStepper::reconcilePhotoionization()");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcilePhotoionization()" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_particleRealm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // reconcilePhotoionization only APPENDS new Ito/CDR products (reading the absorbed bulk photons), so we
      // pass fresh empty Ito product containers and point the absorbed-photon args directly at the live bulk
      // photon leaves (read-only). The new Ito products are then bulk-appended to the SoA bulk leaves,
      // preserving the existing particles' full payload.
      Vector<ParticleSoA<ItoParticle>> itoProducts(numItoSpecies);

      Vector<ParticleSoA<ItoParticle>*> itoParticles(numItoSpecies);
      Vector<ParticleSoA<NoPayload>*>   cdrParticles(numCdrSpecies);
      Vector<ParticleSoA<Photon>*>      photonParticles(numPhotonSpecies);

      for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        itoParticles[solverIt.index()] = &itoProducts[solverIt.index()];
      }

      for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
        cdrParticles[solverIt.index()] = &((*m_cdrProducts[solverIt.index()])[lvl][din]);
      }

      for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
        photonParticles[solverIt.index()] = &(solverIt()->getBulkPhotons()[lvl][din]);
      }

      m_physics->reconcilePhotoionization(itoParticles, cdrParticles, photonParticles);

      // Append the new Ito photoionization products into the SoA bulk leaves (existing particles untouched).
      for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
        const int                 idx  = solverIt.index();
        ParticleSoA<ItoParticle>& leaf = solverIt()->getParticles(ItoSolver::WhichContainer::Bulk)[lvl][din];

        leaf.append(itoProducts[idx]);
      }
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::reconcileCdrDensities(const EBAMRCellData& a_cdrChange, const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::reconcileCdrDensities(EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileCdrDensities(EBAMRCellData, Real)" << endl;
  }

  Scratch<EBAMRIVData> fluidScratchEB = m_amr->fetchScratch<EBAMRIVData>(m_fluidRealm,
                                                                         m_plasmaPhase,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrChange.getRealm() == m_fluidRealm);
  CH_assert(a_dt > 0.0);

  if (numCdrSpecies > 0) {

    // Increment, but don't divide by kappa.
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      this->reconcileCdrDensities(*a_cdrChange[lvl], lvl, a_dt);
    }

    // Redistribute if the user calls for it. Only under CdrProductInjection::Mesh: the redistribution corrects the
    // kappa damping that phi += change/V imposes on a cut-cell reaction, and under CdrProductInjection::Particle the
    // production no longer lands in the cell through that route -- it is deposited by the Ito solver, with the Ito
    // solver's own cut-cell normalization. See depositCdrProducts().
    if (m_redistributeCDR && m_cdrProductInjection == CdrProductInjection::Mesh) {
      for (auto it = m_cdr->iterator(); it.ok(); ++it) {
        const int idx = it.index();

        const EBAMRCellData cdrChange = m_amr->slice(a_cdrChange, Interval(idx, idx));

        for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
          const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[lvl];
          const DataIterator&      dit   = dbl.dataIterator();
          const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
          const Real               dx    = m_amr->getDx()[lvl];

          const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
          for (int mybox = 0; mybox < nbox; mybox++) {
            const DataIndex& din     = dit[mybox];
            const EBISBox&   ebisbox = ebisl[din];

            BaseIVFAB<Real>& deltaMass = (*(*fluidScratchEB)[lvl])[din];

            deltaMass.setVal(0.0);

            const EBCellFAB& change = (*a_cdrChange[lvl])[din];

            auto kernel = [&](const VolIndex& vof) -> void {
              const Real kappa = ebisbox.volFrac(vof);

              deltaMass(vof, 0) = change(vof, idx) * (1.0 - kappa) / std::pow(dx, SpaceDim);
            };

            VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[lvl])[din];

            BoxLoops::loop(vofit, kernel);
          }
        }

        const RefCountedPtr<CdrSolver>& solver = it();

        solver->redistribute(solver->getPhi(), *fluidScratchEB);
      }
    }

    // No ghost interpolation: nothing reads the density or source-term ghost cells between here and the
    // next transport step, which fills them itself. See coarsenCDRSolvers().
    this->coarsenCDRSolvers(false);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::reconcileCdrDensities(const LevelData<EBCellFAB>& a_cdrChange,
                                                 const int                   a_level,
                                                 const Real                  a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::reconcileCdrDensities(LD<EBCellFAB>, int, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileCdrDensities(LD<EBCellFAB>, int, Real)" << endl;
  }

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrChange.nComp() == numCdrSpecies);

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_fluidRealm)[a_level];
  const DataIterator&      dit = dbl.dataIterator();
  const Real               dx  = m_amr->getDx()[a_level];

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    this->reconcileCdrDensities(a_cdrChange[din], a_level, din, dbl[din], dx, a_dt);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::reconcileCdrDensities(const EBCellFAB& a_cdrChange,
                                                 const int        a_level,
                                                 const DataIndex  a_din,
                                                 const Box        a_box,
                                                 const Real       a_dx,
                                                 const Real       a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::reconcileCdrDensities(EBCellFAB, int, DataIndex, Box, Realx2)");
  if (m_verbosity > 5) {
    pout() << m_name + "::reconcileCdrDensities(EBCellFAB, int, DataIndex, Box, Realx2)" << endl;
  }

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrChange.nComp() == numCdrSpecies);

  const Real volume = std::pow(a_dx, SpaceDim);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();
    const int                 index  = solverIt.index();

    EBCellFAB& phi = (*(solver->getPhi()[a_level]))[a_din];
    EBCellFAB& src = (*(solver->getSource()[a_level]))[a_din];

    // Source = change/volume
    src.setVal(0.0);
    src.plus(a_cdrChange, index, 0, 1);
    src /= volume;

    // Phi += change/volume
    phi += src;

    // Source = change/(volume*dt)
    src /= a_dt;
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::coarsenCDRSolvers(const bool a_interpGhosts) noexcept
{
  CH_TIME("ItoKMCStepper::coarsenCDRSolvers");
  if (m_verbosity > 5) {
    pout() << m_name + "::coarsenCDRSolvers" << endl;
  }

  for (auto solverIt = this->m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    auto& solver = solverIt();

    EBAMRCellData& phi = solver->getPhi();
    EBAMRCellData& src = solver->getSource();

    this->m_amr->conservativeAverage(phi, phi.getRealm(), this->m_plasmaPhase);
    this->m_amr->conservativeAverage(src, src.getRealm(), this->m_plasmaPhase);

    // Density only. The source term's ghost cells have no reader anywhere -- see the note on the
    // declaration -- so interpolating them is a hierarchy-wide exchange per species per step for data
    // nothing looks at.
    if (a_interpGhosts) {
      this->m_amr->interpGhostPwl(phi, phi.getRealm(), this->m_plasmaPhase);
    }

    DataOps::setCoveredValue(phi, this->m_amr->getCoveredCells(phi.getRealm(), this->m_plasmaPhase), 0.0);
    DataOps::setCoveredValue(src, this->m_amr->getCoveredCells(src.getRealm(), this->m_plasmaPhase), 0.0);
  }
}

template <typename I, typename C, typename R, typename F>
bool
ItoKMCStepper<I, C, R, F>::needSecondaryEmissionEB() const noexcept
{
  CH_TIME("ItoKMCStepper::needSecondaryEmissionEB");
  if (m_verbosity > 5) {
    pout() << m_name + "::needSecondaryEmissionEB" << endl;
  }

  // Emission that needs no primaries (e.g. field emission) must run every step. Static, hence no reduction.
  if (m_physics->emitsWithoutPrimariesEB()) {
    return true;
  }

  // A mobile CDR species can deliver flux to the boundary with no particles or photons involved at all, so
  // its presence alone forces the emission to run. Static, hence no reduction.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    if (solverIt()->isMobile()) {
      return true;
    }
  }

  long long numPrimaries = 0;

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    numPrimaries += static_cast<long long>(
      solverIt()->getParticles(ItoSolver::WhichContainer::EB).getNumberOfValidParticlesLocal());
  }

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    numPrimaries += static_cast<long long>(solverIt()->getEbPhotons().getNumberOfValidParticlesLocal());
  }

  return ParallelOps::sum(numPrimaries) > 0LL;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fetchSecondaryEmissionFluxesEB(std::vector<Scratch<EBAMRIVData>>& a_storage,
                                                          Vector<EBAMRIVData*>&              a_cdrFluxes) const noexcept
{
  CH_TIME("ItoKMCStepper::fetchSecondaryEmissionFluxesEB");
  if (m_verbosity > 5) {
    pout() << m_name + "::fetchSecondaryEmissionFluxesEB" << endl;
  }

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  a_storage.clear();
  a_storage.reserve(numCdrSpecies);

  a_cdrFluxes.resize(0);

  for (int i = 0; i < numCdrSpecies; i++) {
    a_storage.emplace_back(
      m_amr->fetchScratch<EBAMRIVData>(m_particleRealm, m_plasmaPhase, 1, m_amr->getNumberOfGhostCells()));

    a_cdrFluxes.push_back(&(*a_storage.back()));
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fillSecondaryEmissionEB(Vector<EBAMRIVData*>& a_cdrFluxes, const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::fillSecondaryEmissionEB(Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::fillSecondaryEmissionEB(Real)" << endl;
  }

  // Particles that left the domain
  Vector<ParticleContainer<ItoParticle>*> primaryParticles;
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    ParticleContainer<ItoParticle>& intersectedParticles = it()->getParticles(ItoSolver::WhichContainer::EB);

    primaryParticles.push_back(&intersectedParticles);
  }

  // CDR solvers extrapolate their fluxes. We then copy the extrapolated fluxes to transient data holders (which are
  // defined over the particle realm).
  const int ghost         = m_amr->getNumberOfGhostCells();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  Scratch<EBAMRIVData> tmp = m_amr->fetchScratch<EBAMRIVData>(m_fluidRealm, m_plasmaPhase, 1, ghost);

  // The extrapolated fluxes on the particle realm, one holder per CDR species. The kernel takes them as a vector of
  // data holders, so cdrFluxesExtrap holds shallow copies of the pooled temporaries.
  std::vector<Scratch<EBAMRIVData>> cdrFluxesExtrapScratch;
  Vector<EBAMRIVData>               cdrFluxesExtrap;

  cdrFluxesExtrapScratch.reserve(numCdrSpecies);

  for (int i = 0; i < numCdrSpecies; i++) {
    cdrFluxesExtrapScratch.emplace_back(m_amr->fetchScratch<EBAMRIVData>(m_particleRealm, m_plasmaPhase, 1, ghost));

    cdrFluxesExtrap.push_back(*cdrFluxesExtrapScratch[i]);
  }

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int                       idx    = solverIt.index();
    const RefCountedPtr<CdrSolver>& solver = solverIt();

    EBAMRIVData& extrapFlux = cdrFluxesExtrap[idx];

    if (solver->isMobile()) {
      solver->extrapolateAdvectiveFluxToEB(tmp);

      m_amr->copyData(extrapFlux, *tmp);
    }
    else {
      DataOps::setValue(extrapFlux, 0.0);
    }
  }

  // Photons that left the domain
  Vector<ParticleContainer<Photon>*> primaryPhotons;
  for (auto it = m_rte->iterator(); it.ok(); ++it) {
    ParticleContainer<Photon>& intersectedPhotons = it()->getEbPhotons();

    primaryPhotons.push_back(&intersectedPhotons);
  }

  // Surface species densities are held on the fluid realm. Copy them to the particle realm where the kernel runs.
  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  for (int i = 0; i < numSurfaceSpecies; i++) {
    m_amr->copyData(m_particleSurfaceScratch, m_surfaceSolvers[i]->getPhi(), Interval(i, i), Interval(0, 0));
  }

  // Call the other version.
  this->fillSecondaryEmissionEB(m_secondaryParticles,
                                a_cdrFluxes,
                                m_secondaryPhotons,
                                m_particleSurfaceScratch,
                                primaryParticles,
                                cdrFluxesExtrap,
                                primaryPhotons,
                                m_electricFieldParticle,
                                a_dt);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fillSecondaryEmissionEB(
  Vector<RefCountedPtr<ParticleContainer<ItoParticle>>>& a_secondaryParticles,
  Vector<EBAMRIVData*>&                                  a_cdrFluxes,
  Vector<RefCountedPtr<ParticleContainer<Photon>>>&      a_secondaryPhotons,
  EBAMRIVData&                                           a_surfaceSpecies,
  Vector<ParticleContainer<ItoParticle>*>&               a_primaryParticles,
  Vector<EBAMRIVData>&                                   a_cdrFluxesExtrap,
  Vector<ParticleContainer<Photon>*>&                    a_primaryPhotons,
  const EBAMRCellData&                                   a_electricField,
  const Real                                             a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::fillSecondaryEmissionEB(full)");
  if (m_verbosity > 5) {
    pout() << m_name + "::fillSecondaryEmissionEB(full)" << endl;
  }

  const int numItoSpecies     = m_physics->getNumItoSpecies();
  const int numCdrSpecies     = m_physics->getNumCdrSpecies();
  const int numPhotonSpecies  = m_physics->getNumPhotonSpecies();
  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  CH_assert(a_secondaryParticles.size() == numItoSpecies);
  CH_assert(a_cdrFluxes.size() == numCdrSpecies);
  CH_assert(a_secondaryPhotons.size() == numPhotonSpecies);
  CH_assert(numSurfaceSpecies == 0 || a_surfaceSpecies.getRealm() == m_particleRealm);
  CH_assert(numSurfaceSpecies == 0 || a_surfaceSpecies[0]->nComp() == numSurfaceSpecies);
  CH_assert(a_primaryParticles.size() == numItoSpecies);
  CH_assert(a_cdrFluxesExtrap.size() == numCdrSpecies);
  CH_assert(a_primaryPhotons.size() == numPhotonSpecies);
  CH_assert(a_electricField.getRealm() == m_particleRealm);
  CH_assert(a_dt >= 0.0);

  // Incoming/outgoing particle containers must be sorted by cell.
  for (int i = 0; i < numItoSpecies; i++) {
    CH_assert(a_secondaryParticles[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryParticles[i]->getRealm() == m_particleRealm);

    a_secondaryParticles[i]->clearParticles();
    a_secondaryParticles[i]->organizeParticlesByCell();

    a_primaryParticles[i]->organizeParticlesByCell();
  }

  for (int i = 0; i < numCdrSpecies; i++) {
    CH_assert(a_cdrFluxes[i]->getRealm() == m_particleRealm);
    CH_assert(a_cdrFluxesExtrap[i].getRealm() == m_particleRealm);

    DataOps::setValue(*a_cdrFluxes[i], 0.0);
  }

  // Incoming/outgoing photon containers by be sorted by cell
  for (int i = 0; i < numPhotonSpecies; i++) {
    CH_assert(a_secondaryPhotons[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryPhotons[i]->getRealm() == m_particleRealm);

    a_secondaryPhotons[i]->clearParticles();

    a_secondaryPhotons[i]->organizeParticlesByCell();
    a_primaryPhotons[i]->organizeParticlesByCell();
  }

  const RealVect probLo = m_amr->getProbLo();

  const Vector<Electrode>&  electrodes  = m_computationalGeometry->getElectrodes();
  const Vector<Dielectric>& dielectrics = m_computationalGeometry->getDielectrics();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_particleRealm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[lvl];
    const Real               dx    = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // The kernel below is driven by the cut cells, so a patch without any has nothing to do. Its
      // secondary containers were cleared and its CDR fluxes zeroed before this loop, which is
      // exactly the state the patch would be left in anyway. Skipping matters because everything
      // below is per species and would otherwise be paid on every patch in the domain, whether or
      // not it is anywhere near the EB.
      VoFIterator& vofit = (*m_amr->getVofIterator(m_particleRealm, m_plasmaPhase)[lvl])[din];

      if (vofit.size() == 0) {
        continue;
      }

      const EBISBox&       ebisbox       = ebisl[din];
      const EBCellFAB&     electricField = (*a_electricField[lvl])[din];
      const BaseFab<bool>& validCells    = (*m_amr->getValidCells(m_particleRealm)[lvl])[din];
      const Box            box           = dbl[din];

      // Per-cell SoA scratch (indexed by Box::index(iv)). Primary cells are read from the SoA leaves;
      // secondary cells start empty and are rebuilt into the SoA leaves after the kernel.
      std::vector<std::vector<ParticleSoA<ItoParticle>>> primaryItoCells(numItoSpecies);
      std::vector<std::vector<ParticleSoA<ItoParticle>>> secondaryItoCells(numItoSpecies);
      std::vector<std::vector<ParticleSoA<Photon>>>      primaryPhotonCells(numPhotonSpecies);
      std::vector<std::vector<ParticleSoA<Photon>>>      secondaryPhotonCells(numPhotonSpecies);

      Vector<BaseIVFAB<Real>*> cdrFluxesFAB;
      Vector<BaseIVFAB<Real>*> cdrFluxesExtrapFAB;

      // Surface species densities in, and their change out. Not defined when there are no surface species.
      BaseIVFAB<Real>* surfaceSpeciesFAB = (numSurfaceSpecies > 0) ? &((*a_surfaceSpecies[lvl])[din]) : nullptr;

      for (auto it = m_ito->iterator(); it.ok(); ++it) {
        const int idx = it.index();

        binLeafToCells(primaryItoCells[idx], (*a_primaryParticles[idx])[lvl][din], box, dx, probLo);
        secondaryItoCells[idx].resize(box.numPts());
      }

      for (auto it = m_cdr->iterator(); it.ok(); ++it) {
        cdrFluxesFAB.push_back(&((*(*a_cdrFluxes[it.index()])[lvl])[din]));
        cdrFluxesExtrapFAB.push_back(&((*(a_cdrFluxesExtrap[it.index()])[lvl])[din]));
      }

      for (auto it = m_rte->iterator(); it.ok(); ++it) {
        const int idx = it.index();

        binLeafToCells(primaryPhotonCells[idx], (*a_primaryPhotons[idx])[lvl][din], box, dx, probLo);
        secondaryPhotonCells[idx].resize(box.numPts());
      }

      // Per-cell arguments of the physics interface, filled anew in every cut cell. The secondary containers are empty
      // when a cell starts, since the previous cell moved its secondaries into the per-cell scratch, and the primary
      // containers are replaced by the primaries of the cell.
      Vector<ParticleSoA<ItoParticle>> secondaryParticles(numItoSpecies);
      Vector<ParticleSoA<ItoParticle>> primaryParticles(numItoSpecies);

      Vector<Real> cdrFluxes(numCdrSpecies, 0.0);
      Vector<Real> cdrFluxesExtrap(numCdrSpecies, 0.0);

      Vector<ParticleSoA<Photon>> secondaryPhotons(numPhotonSpecies);
      Vector<ParticleSoA<Photon>> primaryPhotons(numPhotonSpecies);

      Vector<Real> surfaceDensities(numSurfaceSpecies, 0.0);
      Vector<Real> surfaceDensityChange(numSurfaceSpecies, 0.0);

      // Kernel definition.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect iv = vof.gridIndex();

        if (validCells(iv)) {
          const RealVect E = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));
          const RealVect bndryNormal   = ebisbox.normal(vof);
          const RealVect bndryCentroid = ebisbox.bndryCentroid(vof);
          const RealVect cellCentroid  = ebisbox.centroid(vof);
          const RealVect cellCenter    = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
          const RealVect physPos       = cellCenter + bndryCentroid * dx;
          const Real     bndryArea     = ebisbox.bndryArea(vof);

          const long cellIdx = box.index(iv);

          // Secondary containers start empty; the kernel appends to them. Primary cells are moved in from the
          // per-cell scratch (read-only input; their leaves are not written back).
          for (int i = 0; i < numItoSpecies; i++) {
            secondaryParticles[i].clear();

            primaryParticles[i] = std::move(primaryItoCells[i][cellIdx]);
          }

          // Populate CDR fluxes
          for (int i = 0; i < numCdrSpecies; i++) {
            cdrFluxes[i]       = 0.0;
            cdrFluxesExtrap[i] = (*cdrFluxesExtrapFAB[i])(vof, 0);
          }

          for (int i = 0; i < numPhotonSpecies; i++) {
            secondaryPhotons[i].clear();

            primaryPhotons[i] = std::move(primaryPhotonCells[i][cellIdx]);
          }

          for (int i = 0; i < numSurfaceSpecies; i++) {
            surfaceDensities[i]     = (*surfaceSpeciesFAB)(vof, i);
            surfaceDensityChange[i] = 0.0;
          }

          // Figure out which material we are dealing with. The material is the one whose implicit function is
          // closest to zero at the boundary centroid, and the classification is made independently for each cell.
          int  matIndex     = -1;
          bool isDielectric = false;
          Real minDist      = std::numeric_limits<Real>::max();

          for (int i = 0; i < electrodes.size(); i++) {
            const Real curDist = electrodes[i].getImplicitFunction()->value(physPos);

            if (std::abs(curDist) < std::abs(minDist)) {
              minDist  = curDist;
              matIndex = i;
            }
          }

          for (int i = 0; i < dielectrics.size(); i++) {
            const Real curDist = dielectrics[i].getImplicitFunction()->value(physPos);

            if (std::abs(curDist) < std::abs(minDist)) {
              minDist      = curDist;
              matIndex     = i;
              isDielectric = true;
            }
          }

          // Call the physics framework.
          m_physics->surfaceEmissionEB(secondaryParticles,
                                       cdrFluxes,
                                       secondaryPhotons,
                                       surfaceDensityChange,
                                       primaryParticles,
                                       cdrFluxesExtrap,
                                       primaryPhotons,
                                       surfaceDensities,
                                       E,
                                       cellCenter,
                                       cellCentroid,
                                       bndryCentroid,
                                       bndryNormal,
                                       bndryArea,
                                       dx,
                                       a_dt,
                                       isDielectric,
                                       matIndex);

          // Fill output data holders (move the per-cell secondary results into the per-cell scratch).
          for (int i = 0; i < numItoSpecies; i++) {
            secondaryItoCells[i][cellIdx] = std::move(secondaryParticles[i]);
          }

          for (int i = 0; i < numCdrSpecies; i++) {
            (*cdrFluxesFAB[i])(vof, 0) = cdrFluxes[i];
          }

          for (int i = 0; i < numPhotonSpecies; i++) {
            secondaryPhotonCells[i][cellIdx] = std::move(secondaryPhotons[i]);
          }

          for (int i = 0; i < numSurfaceSpecies; i++) {
            (*surfaceSpeciesFAB)(vof, i) = surfaceDensityChange[i];
          }
        }
        else {
          // Cells covered by a finer level are not advanced here; their densities follow from coarsening.
          for (int i = 0; i < numSurfaceSpecies; i++) {
            (*surfaceSpeciesFAB)(vof, i) = 0.0;
          }
        }
      };

      // Run the kernel.
      BoxLoops::loop(vofit, irregularKernel);

      // SoA write-back: rebuild the secondary Ito/photon leaves for this patch from the filled per-cell scratch.
      // Primaries are read-only (the physics interface takes them by const reference), so they are not written.
      for (auto it = m_ito->iterator(); it.ok(); ++it) {
        const int idx = it.index();
        rebuildLeafFromCells((*a_secondaryParticles[idx])[lvl][din], secondaryItoCells[idx], box, dx, probLo);
      }
      for (auto it = m_rte->iterator(); it.ok(); ++it) {
        const int idx = it.index();
        rebuildLeafFromCells((*a_secondaryPhotons[idx])[lvl][din], secondaryPhotonCells[idx], box, dx, probLo);
      }
    }
  }

  // Sort by patch
  for (int i = 0; i < numItoSpecies; i++) {
    a_secondaryParticles[i]->organizeParticlesByPatch();
    a_primaryParticles[i]->organizeParticlesByPatch();
  }

  for (int i = 0; i < numPhotonSpecies; i++) {
    a_secondaryPhotons[i]->organizeParticlesByPatch();
    a_primaryPhotons[i]->organizeParticlesByPatch();
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::resolveSecondaryEmissionEB(const Vector<EBAMRIVData*>& a_cdrFluxes, const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::resolveSecondaryEmissionEB(short)");
  if (m_verbosity > 5) {
    pout() << m_name + "::resolveSecondaryEmissionEB(short)" << endl;
  }

  Scratch<EBAMRIVData> fluidScratchEB = m_amr->fetchScratch<EBAMRIVData>(m_fluidRealm,
                                                                         m_plasmaPhase,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());

  Vector<ParticleContainer<ItoParticle>*> secondaryParticles;
  Vector<ParticleContainer<ItoParticle>*> primaryParticles;

  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const int idx = it.index();

    primaryParticles.push_back(&(it()->getParticles(ItoSolver::WhichContainer::EB)));
    secondaryParticles.push_back(&(*m_secondaryParticles[idx]));
  }

  // Copy the CDR fluxes on the particle realm over to the fluid realm.
  Vector<EBAMRIVData*> cdrFluxes;
  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>& solver = it();
    const int                       idx    = it.index();

    EBAMRIVData& ebFlux = solver->getEbFlux();

    m_amr->copyData(ebFlux, *a_cdrFluxes[idx]);

    m_amr->arithmeticAverage(ebFlux, m_fluidRealm, m_plasmaPhase);

    cdrFluxes.push_back(&ebFlux);
  }

  // Handle to surface charge density.
  EBAMRIVData& surfaceChargeDensity = m_sigmaSolver->getPhi();

  this->resolveSecondaryEmissionEB(secondaryParticles, primaryParticles, cdrFluxes, surfaceChargeDensity, a_dt);

  m_sigmaSolver->resetElectrodes(0.0);
  m_amr->arithmeticAverage(surfaceChargeDensity, m_fluidRealm, m_plasmaPhase);

  // Add the change in the surface species densities, which fillSecondaryEmissionEB() left in the particle-realm
  // scratch, and coarsen them the same way as the surface charge.
  const int numSurfaceSpecies = m_physics->getNumSurfaceSpecies();

  for (int i = 0; i < numSurfaceSpecies; i++) {
    EBAMRIVData& density = m_surfaceSolvers[i]->getPhi();

    m_amr->copyData(*fluidScratchEB, m_particleSurfaceScratch, Interval(0, 0), Interval(i, i));

    DataOps::incr(density, *fluidScratchEB, 1.0, m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase));

    m_amr->conservativeAverage(density, m_fluidRealm, m_plasmaPhase);
    m_surfaceSolvers[i]->resetElectrodes(0.0);
    m_amr->arithmeticAverage(density, m_fluidRealm, m_plasmaPhase);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::resolveSecondaryEmissionEB(Vector<ParticleContainer<ItoParticle>*>& a_secondaryParticles,
                                                      Vector<ParticleContainer<ItoParticle>*>& a_primaryParticles,
                                                      Vector<EBAMRIVData*>&                    a_cdrFluxes,
                                                      EBAMRIVData&                             a_surfaceChargeDensity,
                                                      const Real                               a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::resolveSecondaryEmissionEB(full)");
  if (m_verbosity > 5) {
    pout() << m_name + "::resolveSecondaryEmissionEB(full)" << endl;
  }

  Scratch<EBAMRIVData> fluidScratchEB    = m_amr->fetchScratch<EBAMRIVData>(m_fluidRealm,
                                                                         m_plasmaPhase,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIVData> particleScratchEB = m_amr->fetchScratch<EBAMRIVData>(m_particleRealm,
                                                                            m_plasmaPhase,
                                                                            1,
                                                                            m_amr->getNumberOfGhostCells());

  const int numItoSpecies = m_physics->getNumItoSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_secondaryParticles.size() == numItoSpecies);
  CH_assert(a_primaryParticles.size() == numItoSpecies);
  CH_assert(a_cdrFluxes.size() == numCdrSpecies);
  CH_assert(a_surfaceChargeDensity.getRealm() == m_fluidRealm);

  for (int i = 0; i < numItoSpecies; i++) {
    CH_assert(a_secondaryParticles[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryParticles[i]->getRealm() == m_particleRealm);
  }

  for (int i = 0; i < numCdrSpecies; i++) {
    CH_assert(a_secondaryParticles[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryParticles[i]->getRealm() == m_particleRealm);
  }

  // Deposit the incoming/outgoing particles on the surface and update the surface charge density.
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>&  solver  = it();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = it.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0) {

      // Add charge from primary particles
      m_amr->depositParticles(*particleScratchEB, m_particleRealm, m_plasmaPhase, *a_primaryParticles[idx]);

      m_amr->copyData(*fluidScratchEB, *particleScratchEB);
      DataOps::incr(a_surfaceChargeDensity,
                    *fluidScratchEB,
                    1.0 * Z * Units::Qe,
                    m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase));

      // Subtract charge from secondary particles
      m_amr->depositParticles(*particleScratchEB, m_particleRealm, m_plasmaPhase, *a_secondaryParticles[idx]);

      m_amr->copyData(*fluidScratchEB, *particleScratchEB);
      DataOps::incr(a_surfaceChargeDensity,
                    *fluidScratchEB,
                    -1.0 * Z * Units::Qe,
                    m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase));
    }

    // Add the secondary particles into the solvers and remove the primary particles.
    ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);
    particles.transferParticles(a_secondaryParticles[idx]->getParticles());

    a_primaryParticles[idx]->clearParticles();

    if (a_secondaryParticles[idx]->getNumberOfValidParticlesGlobal() > 0) {
      MayDay::Abort("logic bust");
    }
  }

  // Add CDR fluxes to the CDR solvers
  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>&  solver  = it();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int idx = it.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0) {
      DataOps::incr(a_surfaceChargeDensity,
                    *a_cdrFluxes[idx],
                    Z * a_dt * Units::Qe,
                    m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase));
    }

    // Add mass to CDR solvers -- this is an inefficient way of doing it but I don't know if it'll be a performance
    // bottleneck as well.

    Scratch<EBAMRCellData> divG = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                     m_plasmaPhase,
                                                                     1,
                                                                     m_amr->getNumberOfGhostCells());
    Scratch<EBAMRFluxData> G    = m_amr->fetchScratch<EBAMRFluxData>(m_fluidRealm,
                                                                  m_plasmaPhase,
                                                                  1,
                                                                  m_amr->getNumberOfGhostCells());

    DataOps::setValue(G, 0.0);

    EBAMRCellData& phi = solver->getPhi();

    solver->computeDivG(divG, G, *a_cdrFluxes[idx], phi, a_dt, false);

    DataOps::incr(phi, divG, -a_dt);

    m_amr->conservativeAverage(phi, m_fluidRealm, m_plasmaPhase);
    m_amr->interpGhostPwl(phi, m_fluidRealm, m_plasmaPhase);

    // Really don't want negative densities.
    DataOps::floor(phi, 0.0, m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase));
  }

  // Conservatively coarsen the surface charge density.
  m_amr->conservativeAverage(a_surfaceChargeDensity, m_fluidRealm, m_plasmaPhase);
}

template <typename I, typename C, typename R, typename F>
bool
ItoKMCStepper<I, C, R, F>::needSecondaryEmissionDomain() const noexcept
{
  CH_TIME("ItoKMCStepper::needSecondaryEmissionDomain");
  if (m_verbosity > 5) {
    pout() << m_name + "::needSecondaryEmissionDomain" << endl;
  }

  // Emission that needs no primaries (e.g. field emission) must run every step. Static, hence no reduction.
  if (m_physics->emitsWithoutPrimariesDomain()) {
    return true;
  }

  long long numPrimaries = 0;

  for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
    numPrimaries += static_cast<long long>(
      solverIt()->getParticles(ItoSolver::WhichContainer::Domain).getNumberOfValidParticlesLocal());
  }

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    numPrimaries += static_cast<long long>(solverIt()->getDomainPhotons().getNumberOfValidParticlesLocal());
  }

  return ParallelOps::sum(numPrimaries) > 0LL;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fillSecondaryEmissionDomain(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::fillSecondaryEmissionDomain(Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::fillSecondaryEmissionDomain(Real)" << endl;
  }

  // Particles that left the domain
  Vector<ParticleContainer<ItoParticle>*> primaryParticles;

  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    primaryParticles.push_back(&(it()->getParticles(ItoSolver::WhichContainer::Domain)));
  }

  // Photons that left the domain
  Vector<ParticleContainer<Photon>*> primaryPhotons;

  for (auto it = m_rte->iterator(); it.ok(); ++it) {
    primaryPhotons.push_back(&(it()->getDomainPhotons()));
  }

  this->fillSecondaryEmissionDomain(m_secondaryParticles,
                                    m_secondaryPhotons,
                                    primaryParticles,
                                    primaryPhotons,
                                    m_electricFieldParticle,
                                    a_dt);
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::fillSecondaryEmissionDomain(
  Vector<RefCountedPtr<ParticleContainer<ItoParticle>>>& a_secondaryParticles,
  Vector<RefCountedPtr<ParticleContainer<Photon>>>&      a_secondaryPhotons,
  Vector<ParticleContainer<ItoParticle>*>&               a_primaryParticles,
  Vector<ParticleContainer<Photon>*>&                    a_primaryPhotons,
  const EBAMRCellData&                                   a_electricField,
  const Real                                             a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::fillSecondaryEmissionDomain(full)");
  if (m_verbosity > 5) {
    pout() << m_name + "::fillSecondaryEmissionDomain(full)" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(a_secondaryParticles.size() == numItoSpecies);
  CH_assert(a_secondaryPhotons.size() == numPhotonSpecies);
  CH_assert(a_primaryParticles.size() == numItoSpecies);
  CH_assert(a_primaryPhotons.size() == numPhotonSpecies);
  CH_assert(a_electricField.getRealm() == m_particleRealm);
  CH_assert(a_dt >= 0.0);

  // Incoming/outgoing particle and photon containers must be sorted by cell.
  for (int i = 0; i < numItoSpecies; i++) {
    CH_assert(a_secondaryParticles[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryParticles[i]->getRealm() == m_particleRealm);

    a_secondaryParticles[i]->clearParticles();
    a_secondaryParticles[i]->organizeParticlesByCell();

    a_primaryParticles[i]->organizeParticlesByCell();
  }

  for (int i = 0; i < numPhotonSpecies; i++) {
    CH_assert(a_secondaryPhotons[i]->getRealm() == m_particleRealm);
    CH_assert(a_primaryPhotons[i]->getRealm() == m_particleRealm);

    a_secondaryPhotons[i]->clearParticles();

    a_secondaryPhotons[i]->organizeParticlesByCell();
    a_primaryPhotons[i]->organizeParticlesByCell();
  }

  const RealVect probLo = m_amr->getProbLo();
  const RealVect probHi = m_amr->getProbHi();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl       = m_amr->getGrids(m_particleRealm)[lvl];
    const DataIterator&      dit       = dbl.dataIterator();
    const EBISLayout&        ebisl     = m_amr->getEBISLayout(m_particleRealm, m_plasmaPhase)[lvl];
    const ProblemDomain&     domain    = m_amr->getDomains()[lvl];
    const Box                domainBox = domain.domainBox();
    const Real               dx        = m_amr->getDx()[lvl];

    // All domain faces, and the non-periodic ones that emit. Periodic faces do not emit.
    std::vector<std::pair<int, Side::LoHiSide>> allFaces;
    std::vector<std::pair<int, Side::LoHiSide>> domainFaces;

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        allFaces.emplace_back(dir, sit());

        if (!(domain.isPeriodic(dir))) {
          domainFaces.emplace_back(dir, sit());
        }
      }
    }

    // A primary was put just inside the domain where it crossed the boundary, so the face it crossed is the one
    // it lies nearest. All faces are considered, so a primary that crossed a periodic face is assigned to that face
    // and does not emit, rather than being credited to a non-periodic face that shares its edge or corner cell.
    auto crossedFace = [&](const RealVect& a_pos) -> std::pair<int, Side::LoHiSide> {
      std::pair<int, Side::LoHiSide> nearest  = allFaces.front();
      Real                           distance = std::numeric_limits<Real>::max();

      for (const auto& face : allFaces) {
        const int  dir = face.first;
        const Real d   = (face.second == Side::Lo) ? a_pos[dir] - probLo[dir] : probHi[dir] - a_pos[dir];

        if (d < distance) {
          distance = d;
          nearest  = face;
        }
      }

      return nearest;
    };

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];
      const Box        box = dbl[din];

      // The domain faces this patch touches. A patch away from the boundary has nothing to do; its secondary
      // containers were cleared above, which is the state it would be left in anyway.
      std::vector<std::pair<int, Side::LoHiSide>> patchFaces;

      for (const auto& face : domainFaces) {
        const int  dir     = face.first;
        const bool touches = (face.second == Side::Lo) ? box.smallEnd(dir) == domainBox.smallEnd(dir)
                                                       : box.bigEnd(dir) == domainBox.bigEnd(dir);

        if (touches) {
          patchFaces.emplace_back(face);
        }
      }

      if (patchFaces.empty()) {
        continue;
      }

      const EBISBox&       ebisbox       = ebisl[din];
      const EBCellFAB&     electricField = (*a_electricField[lvl])[din];
      const BaseFab<bool>& validCells    = (*m_amr->getValidCells(m_particleRealm)[lvl])[din];

      // Per-cell SoA scratch (indexed by Box::index(iv)). Primary cells are read from the SoA leaves;
      // secondary cells start empty and are rebuilt into the SoA leaves after the kernel.
      std::vector<std::vector<ParticleSoA<ItoParticle>>> primaryItoCells(numItoSpecies);
      std::vector<std::vector<ParticleSoA<ItoParticle>>> secondaryItoCells(numItoSpecies);
      std::vector<std::vector<ParticleSoA<Photon>>>      primaryPhotonCells(numPhotonSpecies);
      std::vector<std::vector<ParticleSoA<Photon>>>      secondaryPhotonCells(numPhotonSpecies);

      for (int i = 0; i < numItoSpecies; i++) {
        binLeafToCells(primaryItoCells[i], (*a_primaryParticles[i])[lvl][din], box, dx, probLo);
        secondaryItoCells[i].resize(box.numPts());
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        binLeafToCells(primaryPhotonCells[i], (*a_primaryPhotons[i])[lvl][din], box, dx, probLo);
        secondaryPhotonCells[i].resize(box.numPts());
      }

      for (const auto& face : patchFaces) {
        const int            dir  = face.first;
        const Side::LoHiSide side = face.second;

        // The layer of cells just inside this domain face.
        Box faceCells = (side == Side::Lo) ? adjCellLo(domainBox, dir, -1) : adjCellHi(domainBox, dir, -1);
        faceCells &= box;

        for (BoxIterator bit(faceCells); bit.ok(); ++bit) {
          const IntVect iv = bit();

          // Primaries in a covered cell, where the EB meets the domain face, are cleared without emitting.
          if (!validCells(iv) || ebisbox.isCovered(iv)) {
            continue;
          }

          // A multi-valued cell gets all its primaries on its first VoF.
          const VolIndex vof     = ebisbox.getVoFs(iv)[0];
          const long     cellIdx = box.index(iv);

          // The primaries in this cell that crossed this face.
          Vector<ParticleSoA<ItoParticle>> primaryParticles(numItoSpecies);
          Vector<ParticleSoA<Photon>>      primaryPhotons(numPhotonSpecies);
          Vector<ParticleSoA<ItoParticle>> secondaryParticles(numItoSpecies);
          Vector<ParticleSoA<Photon>>      secondaryPhotons(numPhotonSpecies);

          auto selectCrossed = [&](auto& a_selected, const auto& a_cell) -> void {
            for (std::size_t j = 0; j < a_cell.size(); j++) {
              if (crossedFace(a_cell.position(j)) == face) {
                a_selected.appendParticle(a_cell, j);
              }
            }
          };

          for (int i = 0; i < numItoSpecies; i++) {
            selectCrossed(primaryParticles[i], primaryItoCells[i][cellIdx]);
          }

          for (int i = 0; i < numPhotonSpecies; i++) {
            selectCrossed(primaryPhotons[i], primaryPhotonCells[i][cellIdx]);
          }

          const RealVect E = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));
          const RealVect cellCenter   = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
          const RealVect cellCentroid = ebisbox.centroid(vof);

          // The EB geometry is only passed for cells that the EB cuts.
          const bool     isCutCell     = ebisbox.isIrregular(iv);
          const RealVect bndryCentroid = isCutCell ? ebisbox.bndryCentroid(vof) : RealVect::Zero;
          const RealVect bndryNormal   = isCutCell ? ebisbox.normal(vof) : RealVect::Zero;

          // Area fraction of this cell's domain face that is open to the gas.
          const Vector<FaceIndex> faces = ebisbox.getFaces(vof, dir, side);

          Real faceArea = 0.0;

          for (int f = 0; f < faces.size(); f++) {
            faceArea += ebisbox.areaFrac(faces[f]);
          }

          m_physics->secondaryEmissionDomain(secondaryParticles,
                                             secondaryPhotons,
                                             primaryParticles,
                                             primaryPhotons,
                                             E,
                                             cellCenter,
                                             cellCentroid,
                                             bndryCentroid,
                                             bndryNormal,
                                             dir,
                                             side,
                                             faceArea,
                                             dx,
                                             a_dt);

          // A cell on an edge or corner is visited once per face, so the secondaries are appended.
          for (int i = 0; i < numItoSpecies; i++) {
            secondaryItoCells[i][cellIdx].append(secondaryParticles[i]);
          }

          for (int i = 0; i < numPhotonSpecies; i++) {
            secondaryPhotonCells[i][cellIdx].append(secondaryPhotons[i]);
          }
        }
      }

      // SoA write-back: rebuild the secondary Ito/photon leaves for this patch from the filled per-cell scratch.
      for (int i = 0; i < numItoSpecies; i++) {
        rebuildLeafFromCells((*a_secondaryParticles[i])[lvl][din], secondaryItoCells[i], box, dx, probLo);
      }

      for (int i = 0; i < numPhotonSpecies; i++) {
        rebuildLeafFromCells((*a_secondaryPhotons[i])[lvl][din], secondaryPhotonCells[i], box, dx, probLo);
      }
    }
  }

  // Sort by patch
  for (int i = 0; i < numItoSpecies; i++) {
    a_secondaryParticles[i]->organizeParticlesByPatch();
    a_primaryParticles[i]->organizeParticlesByPatch();
  }

  for (int i = 0; i < numPhotonSpecies; i++) {
    a_secondaryPhotons[i]->organizeParticlesByPatch();
    a_primaryPhotons[i]->organizeParticlesByPatch();
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::resolveSecondaryEmissionDomain() noexcept
{
  CH_TIME("ItoKMCStepper::resolveSecondaryEmissionDomain");
  if (m_verbosity > 5) {
    pout() << m_name + "::resolveSecondaryEmissionDomain" << endl;
  }

  // Add the secondary particles into the solvers and remove the primary particles.
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>& solver = it();

    const int idx = it.index();

    ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);
    particles.transferParticles(m_secondaryParticles[idx]->getParticles());

    solver->getParticles(ItoSolver::WhichContainer::Domain).clearParticles();
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computePhysicsDt(EBAMRCellData& a_physicsDt) noexcept
{
  CH_TIME("ItoKMCStepper::computePhysicsDt()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computePhysicsDt()" << endl;
  }

  Real maxDt = std::numeric_limits<Real>::max();
  Real minDt = std::numeric_limits<Real>::max();

  DataOps::getMaxMin(maxDt, minDt, a_physicsDt, 0, m_amr->getMultiCutVofIterator(m_fluidRealm, m_plasmaPhase));

  m_physicsDt = minDt;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computeDummyPhysicsDt() noexcept
{
  CH_TIME("ItoKMCStepper::computeDummyPhysicsDt()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDummyPhysicsDt()" << endl;
  }

  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  // Particles and photons per cell for the reaction network. A group without species still gets one component,
  // because the kernels take the holders by reference.
  const int ghost            = m_amr->getNumberOfGhostCells();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numItoComp       = std::max(numItoSpecies, 1);
  const int numCdrComp       = std::max(numCdrSpecies, 1);
  const int numPhotonComp    = std::max(numPhotonSpecies, 1);

  Scratch<EBAMRCellData> fluidPPC       = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                       m_plasmaPhase,
                                                                       numPlasmaSpecies,
                                                                       ghost);
  Scratch<EBAMRCellData> particleItoPPC = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                             m_plasmaPhase,
                                                                             numItoComp,
                                                                             ghost);
  Scratch<EBAMRCellData> fluidCdrPPC    = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                          m_plasmaPhase,
                                                                          numCdrComp,
                                                                          ghost);
  Scratch<EBAMRCellData> fluidYPC       = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm,
                                                                       m_plasmaPhase,
                                                                       numPhotonComp,
                                                                       ghost);

  // Sort by cells
  (this->m_ito)->organizeParticlesByCell(ItoSolver::WhichContainer::Bulk);
  this->sortPhotonsByCell(McPhoto::WhichContainer::Bulk);
  this->sortPhotonsByCell(McPhoto::WhichContainer::Source);

  // Compute the number of reactive particles for both Ito and CDR species.
  if (numItoSpecies > 0) {
    this->computeReactiveItoParticlesPerCell(*particleItoPPC);

    const Interval srcInterv(0, numItoSpecies - 1);
    const Interval dstInterv(0, numItoSpecies - 1);

    m_amr->copyData(*fluidPPC, *particleItoPPC, dstInterv, srcInterv);
  }
  if (numCdrSpecies > 0) {
    this->computeReactiveCdrParticlesPerCell(*fluidCdrPPC);

    const Interval srcInterv(0, numCdrSpecies - 1);
    const Interval dstInterv(numItoSpecies, numItoSpecies + numCdrSpecies - 1);

    m_amr->copyData(*fluidPPC, *fluidCdrPPC, dstInterv, srcInterv);
  }

  DataOps::setValue(*fluidYPC, 0.0);

  // The reaction kernels read the densities and gradients of the current state, as in the time step.
  std::vector<Scratch<EBAMRCellData>> densityStorage;
  Vector<const EBAMRCellData*>        densitiesIto;
  Vector<const EBAMRCellData*>        densityGradientsIto;
  Vector<const EBAMRCellData*>        densityGradientsCDR;

  this->computeDensityGradients(densityStorage,
                                densitiesIto,
                                densityGradientsIto,
                                densityGradientsCDR,
                                m_physics->needGradients());

  Scratch<EBAMRCellData> physicsDt = m_amr->fetchScratch<EBAMRCellData>(m_fluidRealm, m_plasmaPhase, 1, ghost);

  // Advance the reaction network using a zero time step, which should not trigger any change in the state vector.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->advanceReactionNetwork(*(*fluidPPC)[lvl],
                                 *(*fluidYPC)[lvl],
                                 *(*physicsDt)[lvl],
                                 *m_electricFieldFluid[lvl],
                                 densitiesIto,
                                 densityGradientsIto,
                                 densityGradientsCDR,
                                 lvl,
                                 0.0);
  }

  // Reorganize into patch
  (this->m_ito)->organizeParticlesByPatch(ItoSolver::WhichContainer::Bulk);
  this->sortPhotonsByPatch(McPhoto::WhichContainer::Bulk);
  this->sortPhotonsByPatch(McPhoto::WhichContainer::Source);

  this->computePhysicsDt(physicsDt);
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeTotalCharge() const noexcept
{
  CH_TIME("ItoKMCStepper::computeTotalCharge()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeTotalCharge()" << endl;
  }

  const bool kappaScale = true;

  Real totalCharge = 0.0;

  totalCharge += this->computeQplus();
  totalCharge += this->computeQminu();
  totalCharge += this->computeQsurf();

  for (int i = 0; i < m_cdrSolid->getSolvers().size(); i++) {
    totalCharge += this->computeQsolid(i);
  }

  return totalCharge;
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeQplus() const noexcept
{
  CH_TIME("ItoKMCStepper::computeQplus()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeQplus()" << endl;
  }

  const bool kappaScale = true;

  Real totalCharge = 0.0;

  // Charge from Ito solvers.
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>&  solver  = it();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int Z = species->getChargeNumber();

    if (Z > 0) {
      const ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      totalCharge += Z * ParticleOps::sum(particles);
    }
  }

  // Charge from CDR solvers
  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>&  solver  = it();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int Z = species->getChargeNumber();

    if (Z > 0) {
      const EBAMRCellData& phi = solver->getPhi();

      totalCharge += Z * solver->computeMass(phi, kappaScale);
    }
  }

  return totalCharge * Units::Qe;
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeQminu() const noexcept
{
  CH_TIME("ItoKMCStepper::computeQminu()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeQminu()" << endl;
  }

  const bool kappaScale = true;

  Real totalCharge = 0.0;

  // Charge from Ito solvers.
  for (auto it = m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>&  solver  = it();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int Z = species->getChargeNumber();

    if (Z < 0) {
      const ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      totalCharge += Z * ParticleOps::sum(particles);
    }
  }

  // Charge from CDR solvers
  for (auto it = m_cdr->iterator(); it.ok(); ++it) {
    const RefCountedPtr<CdrSolver>&  solver  = it();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int Z = species->getChargeNumber();

    if (Z < 0) {
      const EBAMRCellData& phi = solver->getPhi();

      totalCharge += Z * solver->computeMass(phi, kappaScale);
    }
  }

  return totalCharge * Units::Qe;
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeQsurf() const noexcept
{
  CH_TIME("ItoKMCStepper::computeQsurf()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeQsurf()" << endl;
  }

  return m_sigmaSolver->computeMass();
}

template <typename I, typename C, typename R, typename F>
Real
ItoKMCStepper<I, C, R, F>::computeQsurfSpecies(const int a_species) const noexcept
{
  CH_TIME("ItoKMCStepper::computeQsurfSpecies()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeQsurfSpecies()" << endl;
  }

  CH_assert(a_species >= 0 && a_species < m_surfaceSolvers.size());

  const int Z = m_physics->getSurfaceSpecies()[a_species]->getChargeNumber();

  return Z * Units::Qe * m_surfaceSolvers[a_species]->computeMass();
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::advancePhotons(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCStepper::advancePhotons(Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advancePhotons(Real)" << endl;
  }

  // TLDR: This will add the source photons to the "bulk" photons and then advance them. If the
  //       solver is a true transient solver then the photons are moved and some of them are eventually
  //       absorbed on the mesh. If the solver is an "instanteneous" solver then all source photons
  //       are absorbed on the mesh.

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<McPhoto>& solver = solverIt();

    // To reiterate: photons are the photons that live in the solver and are moved around. bulkPhotons
    // are the solvers that were absorbed on the mesh, bbPhotons are the photons that collided with the EB
    // and domainPhotons are photons that moved out of the domain.
    ParticleContainer<Photon>& photons       = solver->getPhotons();
    ParticleContainer<Photon>& bulkPhotons   = solver->getBulkPhotons();
    ParticleContainer<Photon>& ebPhotons     = solver->getEbPhotons();
    ParticleContainer<Photon>& domainPhotons = solver->getDomainPhotons();
    ParticleContainer<Photon>& sourcePhotons = solver->getSourcePhotons();

    solver->clear(bulkPhotons);
    solver->clear(ebPhotons);
    solver->clear(domainPhotons);

    if (solver->isInstantaneous()) {
      solver->clear(photons);

      // Add source Photons
      photons.transferParticles(sourcePhotons.getParticles());
      solver->clear(sourcePhotons);

      // Instantaneous advance.
      solver->advancePhotonsInstantaneous(bulkPhotons, ebPhotons, domainPhotons, photons);
    }
    else {
      // Add source Photons
      photons.transferParticles(sourcePhotons.getParticles());
      solver->clear(sourcePhotons);

      // Stationary advance
      solver->advancePhotonsTransient(bulkPhotons, ebPhotons, domainPhotons, photons, a_dt);
    }
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::sortPhotonsByCell(const McPhoto::WhichContainer a_which) noexcept
{
  CH_TIME("ItoKMCStepper::sortPhotonsByCell(McPhoto::WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::sortPhotonsByCell(McPhoto::WhichContainer)" << endl;
  }

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->sortPhotonsByCell(a_which);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::sortPhotonsByPatch(const McPhoto::WhichContainer a_which) noexcept
{
  CH_TIME("ItoKMCStepper::sortPhotonsByPatch(McPhoto::WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::sortPhotonsByPatch(McPhoto::WhichContainer)" << endl;
  }

  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->sortPhotonsByPatch(a_which);
  }
}

template <typename I, typename C, typename R, typename F>
Vector<RefCountedPtr<ItoSolver>>
ItoKMCStepper<I, C, R, F>::getLoadBalanceSolvers() const noexcept
{
  CH_TIME("ItoKMCStepper::getLoadBalanceSolvers()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getLoadBalanceSolvers()" << endl;
  }

  Vector<RefCountedPtr<ItoSolver>> lbSolvers;

  // If there's an index < 0 we load balance everything.
  bool loadBalanceAll = false;
  for (int i = 0; i < m_loadBalanceIndices.size(); i++) {
    if (m_loadBalanceIndices[i] < 0) {
      loadBalanceAll = true;
    }
  }

  if (loadBalanceAll) {
    for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      lbSolvers.push_back(solverIt());
    }
  }
  else {
    for (int i = 0; i < m_loadBalanceIndices.size(); i++) {
      RefCountedPtr<ItoSolver>& solver = m_ito->getSolvers()[i];

      lbSolvers.push_back(solver);
    }
  }

  return lbSolvers;
}

template <typename I, typename C, typename R, typename F>
bool
ItoKMCStepper<I, C, R, F>::loadBalanceThisRealm(const std::string& a_realm) const
{
  CH_TIME("TimeStepper::loadBalanceThisRealm");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::loadBalanceThisRealm" << endl;
  }

  bool ret = false;

  if (a_realm == m_particleRealm && m_loadBalanceParticles) {
    ret = true;
  }
  else if (a_realm == m_fluidRealm && m_loadBalanceFluid) {
    ret = true;
  }

  return ret;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::loadBalanceBoxes(Vector<Vector<int>>&             a_procs,
                                            Vector<Vector<Box>>&             a_boxes,
                                            const std::string&               a_realm,
                                            const Vector<DisjointBoxLayout>& a_grids,
                                            const int                        a_lmin,
                                            const int                        a_finestLevel)
{
  CH_TIME("ItoKMCStepper::loadBalanceBoxes");
  if (m_verbosity > 5) {
    pout() << m_name + "::loadBalanceBoxes" << endl;
  }

  if (m_loadBalanceParticles && a_realm == m_particleRealm) {
    this->loadBalanceParticleRealm(a_procs, a_boxes, a_realm, a_grids, a_lmin, a_finestLevel);
  }
  else if (m_loadBalanceFluid && a_realm == m_fluidRealm) {
    this->loadBalanceFluidRealm(a_procs, a_boxes, a_realm, a_grids, a_lmin, a_finestLevel);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::loadBalanceParticleRealm(Vector<Vector<int>>&             a_procs,
                                                    Vector<Vector<Box>>&             a_boxes,
                                                    const std::string                a_realm,
                                                    const Vector<DisjointBoxLayout>& a_grids,
                                                    const int                        a_lmin,
                                                    const int                        a_finestLevel) noexcept
{
  CH_TIME("ItoKMCStepper::loadBalanceParticleRealm(...)");
  if (m_verbosity > 5) {
    pout() << m_name + "::loadBalanceParticleRealm(...)" << endl;
  }

  // TLDR: This is a bit involved due to the fact that the simulation lives in a state between the old grids
  //       and the new grids. We want to compute the number of computational in patch on the new grid, and
  //       use that for load balancing. We have already computed the number of computational particles per
  //       grid cell on the old grids, but the new grids are not ready (yet). We only have the proxy-grids
  //       coming in through the argument (a_grids), and our job is to take this grid and reassign the patches
  //       so that each MPI rank gets roughly the same number of computational particles. To do this we perform
  //       the following steps:
  //
  //       1. Allocate storage on the proxy grids (a_grids) so we have something to regrid into.
  //       2. Define regrid operators for going between the proxy grids and the old grids.
  //       3. Regrid the PPC on the old grids onto the proxy grids.
  //       4. Go through the patches on the proxy grids and figure out the total number of particles
  //          in each patch (there's a weird global-to-local remapping taking place through intCode()).
  //       5. Call our nifty load-balancing routines.
  //

  if (!m_loadBalanceParticles) {
    MayDay::Error("ItoKMCStepper::loadBalanceParticleRealm -- logic bust, should not have been called!");
  }

  // Get the solvers that we will use for load balancing.
  Vector<RefCountedPtr<ItoSolver>> lbSolvers = this->getLoadBalanceSolvers();

  // Decompose the DisjointBoxLayout
  a_procs.resize(1 + a_finestLevel);
  a_boxes.resize(1 + a_finestLevel);

  for (int lvl = a_lmin; lvl <= a_finestLevel; lvl++) {
    a_procs[lvl] = a_grids[lvl].procIDs();
    a_boxes[lvl] = a_grids[lvl].boxArray();
  }

  // 1. Allocate something that we can regrid the PPC for each species into, and something that holds the total
  // PPC on the new grids.

  Scratch<EBAMRCellData> totalPPC   = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                       m_plasmaPhase,
                                                                       1,
                                                                       m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> speciesPPC = m_amr->fetchScratch<EBAMRCellData>(m_particleRealm,
                                                                         m_plasmaPhase,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());

  DataOps::setValue(totalPPC, 0.0);
  DataOps::setValue(speciesPPC, 0.0);

  // 2. EBCoarseToFineInterp is not a part of the registry for ItoSolver so we just define it here ourselves. Note that
  // it is stored on the same level that we interpolate to.
  Vector<RefCountedPtr<EBCoarseToFineInterp>> interpOp(1 + a_finestLevel);
  for (int lvl = 1; lvl <= a_finestLevel; lvl++) {
    const EBLevelGrid& eblgFine = *m_amr->getEBLevelGrid(m_particleRealm, m_plasmaPhase)[lvl];
    const EBLevelGrid& eblgCoFi = *m_amr->getEBLevelGridCoFi(m_particleRealm, m_plasmaPhase)[lvl - 1];
    const EBLevelGrid& eblgCoar = *m_amr->getEBLevelGrid(m_particleRealm, m_plasmaPhase)[lvl - 1];
    const int          refRat   = m_amr->getRefinementRatios()[lvl - 1];

    const RefCountedPtr<LayoutData<BaseIVFAB<Vector<VolIndex>>>>& finerVoFs = m_amr->getFinerVoFs(
      m_particleRealm,
      m_plasmaPhase)[lvl - 1];

    interpOp[lvl] = RefCountedPtr<EBCoarseToFineInterp>(
      new EBCoarseToFineInterp(eblgFine, eblgCoFi, eblgCoar, finerVoFs, refRat));
  }

  // 3. Go through each solver and figure out the number of particles on the new grids. Add
  // these to totalPPC.
  for (int i = 0; i < lbSolvers.size(); i++) {
    const EBAMRCellData& oldData        = m_loadBalancePPC[i];
    const int            oldFinestLevel = oldData.size() - 1;

    // These levels have not changed but ownship MIGHT have changed.
    for (int lvl = 0; lvl <= std::max(0, a_lmin - 1); lvl++) {
      oldData[lvl]->copyTo(*(*speciesPPC)[lvl]);
    }

    // These levels have changed.
    for (int lvl = std::max(1, a_lmin); lvl <= a_finestLevel; lvl++) {
      RefCountedPtr<EBCoarseToFineInterp>& interpolator = interpOp[lvl];

      interpolator->interpolate(*(*speciesPPC)[lvl],
                                *(*speciesPPC)[lvl - 1],
                                Interval(0, 0),
                                EBCoarseToFineInterp::Type::ConservativePWC);

      // There could be parts of the new grid that overlapped with the old grid (on level lvl) -- we don't want
      // to pollute the solution with interpolation there since we already have valid data.
      if (lvl <= std::min(oldFinestLevel, a_finestLevel)) {
        oldData[lvl]->copyTo(*(*speciesPPC)[lvl]);
      }
    }

    // Add to totalPPC.
    DataOps::incr(totalPPC, speciesPPC, 1.0);
  }

  // 4. totalPPC contains the total number of computational particles per cell on the new grids,
  // we need to map this to something we can load balance.
  Vector<Vector<long int>> loads(1 + a_finestLevel, 0L);
  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = a_grids[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    Vector<long int>& levelLoads = loads[lvl];

    levelLoads.resize(dbl.size());

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box            cellBox    = dbl[din];
      const EBCellFAB&     PPC        = (*(*totalPPC)[lvl])[din];
      const EBISBox&       ebisbox    = PPC.getEBISBox();
      const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_particleRealm)[lvl])[din];
      const FArrayBox&     regPPC     = PPC.getFArrayBox();

      auto regularKernel = [&](const IntVect& iv) -> void {
        if (validCells(iv, 0) && ebisbox.isRegular(iv)) {
          levelLoads[din.intCode()] += (long int)regPPC(iv, 0);
        }
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
    }

    ParallelOps::sum(levelLoads);

    // Add the "constant" load from the other PPC stuff
    for (LayoutIterator lit = dbl.layoutIterator(); lit.ok(); ++lit) {
      const Box cellBox = dbl[lit()];

      levelLoads[lit().intCode()] += (long int)m_loadPerCell * cellBox.numPts();
    }
  }

  // 5. Finally do the actual load balancing.
  LoadBalancing::sort(a_boxes, loads, m_boxSort);

  Loads rankLoads;
  rankLoads.resetLoads();

  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    LoadBalancing::makeBalance(a_procs[lvl], rankLoads, loads[lvl], a_boxes[lvl]);
  }
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::loadBalanceFluidRealm(Vector<Vector<int>>&             a_procs,
                                                 Vector<Vector<Box>>&             a_boxes,
                                                 const std::string                a_realm,
                                                 const Vector<DisjointBoxLayout>& a_grids,
                                                 const int                        a_lmin,
                                                 const int                        a_finestLevel) noexcept
{
  CH_TIME("ItoKMCStepper::loadBalanceFluidRealm(...)");
  if (m_verbosity > 5) {
    pout() << m_name + "::loadBalanceFluidRealm(...)" << endl;
  }

  CH_assert(m_loadBalanceFluid);
  CH_assert(a_realm == m_fluidRealm);

  // clang-format off
  // TLDR: This code tries to compute a load for each grid patch by applying a relaxation operator to each box. This means that the load
  //       should be a decent estimate that takes into account boundary conditions, coarse-fine interface arithmetic, and enlargened stencils
  //       near the embedded boundary.
  // clang-format on

  a_procs.resize(1 + a_finestLevel);
  a_boxes.resize(1 + a_finestLevel);

  // We need to make AmrMesh restore some operators that we need in order to create a multigrid object. Fortunately,
  // FieldSolver has routines for doing that but it will not know if AmrMesh has updated it's operators or not. So, we
  // need to regrid them.
  m_amr->regridOperators(m_fluidRealm, a_lmin);

  // Field solver needs to allocate solver and set up the multigrid solver.
  m_fieldSolver->allocate();
  m_fieldSolver->setupSolver();

  // Loads on each rank
  Loads rankLoads;
  rankLoads.resetLoads();

  // Field solver implementation gets the responsibility of computing loads on each level.
  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    Vector<long long> boxLoads = m_fieldSolver->computeLoads(a_grids[lvl], lvl);

    // Do the desired sorting and load balancing
    a_boxes[lvl] = a_grids[lvl].boxArray();

    LoadBalancing::sort(a_boxes[lvl], boxLoads, m_boxSort);
    LoadBalancing::makeBalance(a_procs[lvl], rankLoads, boxLoads, a_boxes[lvl]);
  }
}

template <typename I, typename C, typename R, typename F>
Vector<long int>
ItoKMCStepper<I, C, R, F>::getCheckpointLoads(const std::string& a_realm, const int a_level) const
{
  CH_TIME("ItoKMCStepper::getCheckpointLoads(...)");
  if (m_verbosity > 5) {
    pout() << m_name + "::getCheckpointLoads(...)" << endl;
  }

  const DisjointBoxLayout& dbl  = m_amr->getGrids(a_realm)[a_level];
  const int                nbox = dbl.size();

  Vector<long int> loads(nbox, 0L);

  if (m_loadBalanceParticles && a_realm == m_particleRealm) {

    // If we're load balancing with particles, get the number of particles per patch
    // from the relevant particle solvers. Since these are Ito solvers, the loads
    // are equal to the number of computational particles in the grid patches.
    Vector<RefCountedPtr<ItoSolver>> loadBalanceProxySolvers = this->getLoadBalanceSolvers();

    for (int isolver = 0; isolver < loadBalanceProxySolvers.size(); isolver++) {

      // This solver computes loads -- there's a parallel gather operation
      // under the hood here.
      Vector<long int> solverLoads(nbox, 0L);
      loadBalanceProxySolvers[isolver]->computeLoads(solverLoads, dbl, a_level);

      // Add to total loads.
      for (int ibox = 0; ibox < nbox; ibox++) {
        loads[ibox] += solverLoads[ibox];
      }
    }

    // Add the "constant" loads -- these are computational loads due to the "mesh" part. We use
    // a heuristic where we have m_loadPerCell "cost".
    for (LayoutIterator lit = dbl.layoutIterator(); lit.ok(); ++lit) {
      const Box box = dbl[lit()];

      loads[lit().intCode()] += lround(m_loadPerCell * box.numPts());
    }
  }
  else {
    loads = TimeStepper::getCheckpointLoads(a_realm, a_level);
  }

  return loads;
}

template <typename I, typename C, typename R, typename F>
void
ItoKMCStepper<I, C, R, F>::computePhysicsPlotVariables(EBAMRCellData& a_physicsPlotVars) noexcept
{
  CH_TIME("ItoKMCStepper::computePhysicsPlotVariables");
  if (m_verbosity > 5) {
    pout() << m_name + "::computePhysicsPlotVariables" << endl;
  }

  // Number of output variables from CdrPlasmaPhysics
  const int numVars          = m_physics->getNumberOfPlotVariables();
  const int numItoSpecies    = m_physics->getNumItoSpecies();
  const int numCdrSpecies    = m_physics->getNumCdrSpecies();
  const int numPlasmaSpecies = m_physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = m_physics->getNumPhotonSpecies();

  CH_assert(!(a_physicsPlotVars[0].isNull()));
  CH_assert(a_physicsPlotVars[0]->nComp() == numVars);
  CH_assert(a_physicsPlotVars.getRealm() == m_fluidRealm);

  // Update gradients
  std::vector<Scratch<EBAMRCellData>> densityStorage;
  Vector<const EBAMRCellData*>        densitiesItoAMR;
  Vector<const EBAMRCellData*>        densityGradientsItoAMR;
  Vector<const EBAMRCellData*>        densityGradientsCDRAMR;

  this->computeDensityGradients(densityStorage, densitiesItoAMR, densityGradientsItoAMR, densityGradientsCDRAMR, true);

  const RealVect probLo = m_amr->getProbLo();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_fluidRealm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
    const Real               dx    = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box&     cellBox = dbl[din];
      const EBISBox& ebisBox = ebisl[din];

      // Handle to electric field
      const EBCellFAB& electricField    = (*m_electricFieldFluid[lvl])[din];
      const FArrayBox& electricFieldReg = electricField.getFArrayBox();

      // Handle to densities and density gradients for CDR and Ito species.
      Vector<const EBCellFAB*> densitiesIto(numItoSpecies);
      Vector<const EBCellFAB*> densityGradientsIto(numItoSpecies);
      Vector<const FArrayBox*> densitiesItoReg(numItoSpecies);
      Vector<const FArrayBox*> densityGradientsItoReg(numItoSpecies);

      Vector<const EBCellFAB*> densitiesCDR(numCdrSpecies);
      Vector<const EBCellFAB*> densityGradientsCDR(numCdrSpecies);
      Vector<const FArrayBox*> densitiesCDRReg(numCdrSpecies);
      Vector<const FArrayBox*> densityGradientsCDRReg(numCdrSpecies);

      for (auto it = m_ito->iterator(); it.ok(); ++it) {
        const RefCountedPtr<ItoSolver>& solver = it();

        const int i = it.index();

        densitiesIto[i]           = &(*(*densitiesItoAMR[i])[lvl])[din];
        densitiesItoReg[i]        = &(densitiesIto[i]->getFArrayBox());
        densityGradientsIto[i]    = &(*(*densityGradientsItoAMR[i])[lvl])[din];
        densityGradientsItoReg[i] = &(densityGradientsIto[i]->getFArrayBox());
      }

      for (auto it = m_cdr->iterator(); it.ok(); ++it) {
        const RefCountedPtr<CdrSolver>& solver = it();
        const EBAMRCellData&            phi    = solver->getPhi();

        const int i = it.index();

        densitiesCDR[i]           = &(*phi[lvl])[din];
        densitiesCDRReg[i]        = &(densitiesCDR[i]->getFArrayBox());
        densityGradientsCDR[i]    = &(*(*densityGradientsCDRAMR[i])[lvl])[din];
        densityGradientsCDRReg[i] = &(densityGradientsCDR[i]->getFArrayBox());
      }

      // Handle to valid grid cells.
      const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_fluidRealm)[lvl])[din];

      // Handle to output variables
      EBCellFAB& physicsPlotVars    = (*a_physicsPlotVars[lvl])[din];
      FArrayBox& physicsPlotVarsReg = physicsPlotVars.getFArrayBox();

      // Things that will be populated in the kernels.
      Vector<Real>     densities(numPlasmaSpecies);
      Vector<RealVect> densityGradients(numPlasmaSpecies);

      // Regular cells
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisBox.isRegular(iv) && validCells(iv, 0)) {
          const RealVect pos = probLo + dx * (RealVect(iv) + 0.5 * RealVect::Unit);
          const RealVect E   = RealVect(
            D_DECL(electricFieldReg(iv, 0), electricFieldReg(iv, 1), electricFieldReg(iv, 2)));

          // Populate gradients.
          for (int i = 0; i < numItoSpecies; i++) {
            densities[i]        = (*densitiesItoReg[i])(iv, 0);
            densityGradients[i] = RealVect(D_DECL((*densityGradientsItoReg[i])(iv, 0),
                                                  (*densityGradientsItoReg[i])(iv, 1),
                                                  (*densityGradientsItoReg[i])(iv, 2)));
          }

          for (int i = 0; i < numCdrSpecies; i++) {
            densities[numItoSpecies + i]        = (*densitiesCDRReg[i])(iv, 0);
            densityGradients[numItoSpecies + i] = RealVect(D_DECL((*densityGradientsCDRReg[i])(iv, 0),
                                                                  (*densityGradientsCDRReg[i])(iv, 1),
                                                                  (*densityGradientsCDRReg[i])(iv, 2)));
          }

          // Do the physics advance.
          const Vector<Real> plotVars = m_physics->getPlotVariables(E, pos, densities, densityGradients, dx, 1.0);

          CH_assert(plotVars.size() == numVars);

          for (int i = 0; i < numVars; i++) {
            physicsPlotVarsReg(iv, i) = plotVars[i];
          }
        }
      };

      // Irregular cells
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        if (validCells(vof.gridIndex(), 0)) {
          const RealVect pos = probLo + dx * (RealVect(vof.gridIndex()) + 0.5 * RealVect::Unit);
          const RealVect E   = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));

          // Populate gradients.
          for (int i = 0; i < numItoSpecies; i++) {
            densities[i]        = (*densitiesIto[i])(vof, 0);
            densityGradients[i] = RealVect(D_DECL((*densityGradientsIto[i])(vof, 0),
                                                  (*densityGradientsIto[i])(vof, 1),
                                                  (*densityGradientsIto[i])(vof, 2)));
          }

          for (int i = 0; i < numCdrSpecies; i++) {
            densities[numItoSpecies + i]        = (*densitiesCDR[i])(vof, 0);
            densityGradients[numItoSpecies + i] = RealVect(D_DECL((*densityGradientsCDR[i])(vof, 0),
                                                                  (*densityGradientsCDR[i])(vof, 1),
                                                                  (*densityGradientsCDR[i])(vof, 2)));
          }

          // Do the physics advance.
          const Vector<Real> plotVars = m_physics->getPlotVariables(E, pos, densities, densityGradients, dx, 1.0);

          CH_assert(plotVars.size() == numVars);

          for (int i = 0; i < numVars; i++) {
            physicsPlotVars(vof, i) = plotVars[i];
          }
        }
      };

      // Run the kernels.
      VoFIterator& vofit = (*m_amr->getVofIterator(m_fluidRealm, m_plasmaPhase)[lvl])[din];

      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  m_amr->average(a_physicsPlotVars, m_fluidRealm, m_plasmaPhase, Average::Arithmetic, Interval(0, numVars - 1));
  m_amr->interpGhost(a_physicsPlotVars, m_fluidRealm, m_plasmaPhase);
}

#include <CD_NamespaceFooter.H>

#endif
