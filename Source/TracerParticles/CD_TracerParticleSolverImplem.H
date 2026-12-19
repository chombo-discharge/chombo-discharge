/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TracerParticleSolverImplem.H
 * @brief  Implementation of CD_TracerParticleSolver.H
 * @author Robert Marskar
 */

#ifndef CD_TRACERPARTICLESOLVERIMPLEM_H
#define CD_TRACERPARTICLESOLVERIMPLEM_H

// Chombo includes

// Our includes
#include <CD_ParmParseBridge.H>
#include <CD_TracerParticleSolver.H>
#include <CD_DischargeIO.H>
#include <CD_ParallelOps.H>
#include <CD_NamespaceHeader.H>

template <typename P>
inline TracerParticleSolver<P>::TracerParticleSolver()
{
  CH_TIME("TracerParticleSolver::TracerParticleSolver()");

  // Default settings
  m_verbosity            = -1;
  m_name                 = "TracerParticleSolver";
  m_className            = "TracerParticleSolver";
  m_optionsTable         = &TracerParticleSolver<P>::options();
  m_realm                = Realm::primal;
  m_phase                = phase::gas;
  m_plotVelocity         = true;
  m_plotWeight           = true;
  m_volumeScale          = false;
  m_deposition           = DepositionType::CIC;
  m_interpolation        = DepositionType::CIC;
  m_coarseFineDeposition = CoarseFineDeposition::Transition;
}

template <typename P>
inline TracerParticleSolver<P>::TracerParticleSolver(const RefCountedPtr<AmrMesh>&               a_amr,
                                                     const RefCountedPtr<ComputationalGeometry>& a_compGeom)
  : TracerParticleSolver<P>()
{
  CH_TIME("TracerParticleSolver::TracerParticleSolver(RefCountedPtr<AmrMesh>, RefCountedPtr<ComputationalGeometry>)");

  m_amr                   = a_amr;
  m_computationalGeometry = a_compGeom;
}

template <typename P>
inline TracerParticleSolver<P>::~TracerParticleSolver()
{
  CH_TIME("TracerParticleSolver::~TracerParticleSolver()");
}

template <typename P>
inline const Options&
TracerParticleSolver<P>::options()
{
  static const Options table = Options("TracerParticleSolver", "The tracer particle solver")
                                 .add<int>("verbosity", "Verbosity of the solver")
                                 .defaultValue(-1)
                                 .runtime()
                                 .add<std::string>("deposition", "Deposition")
                                 .defaultValue(std::string("cic"))
                                 .choices({"ngp", "cic"})
                                 .runtime()
                                 .add<std::string>("interpolation", "Interpolation")
                                 .defaultValue(std::string("cic"))
                                 .choices({"ngp", "cic"})
                                 .runtime()
                                 .add<std::string>(
                                   "deposition_cf",
                                   "Deposition on refinement boundaries: interp, halo, halo_ngp, transition")
                                 .defaultValue(std::string("transition"))
                                 .runtime()
                                 .add<bool>("plot_weight", "Plot the particle weight")
                                 .defaultValue(true)
                                 .runtime()
                                 .add<bool>("plot_velocity", "Plot the particle velocity")
                                 .defaultValue(true)
                                 .runtime()
                                 .add<bool>("volume_scale", "Depositions give density times volume")
                                 .defaultValue(false)
                                 .runtime();

  return table;
}

template <typename P>
inline void
TracerParticleSolver<P>::parseOptions()
{
  CH_TIME("TracerParticleSolver::parseOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseDeposition();
  this->parsePlotVariables();
  this->parseVerbosity();
}

template <typename P>
inline void
TracerParticleSolver<P>::parseRuntimeOptions()
{
  CH_TIME("TracerParticleSolver::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseDeposition();
  this->parsePlotVariables();
  this->parseVerbosity();
}

template <typename P>
inline void
TracerParticleSolver<P>::parseDeposition()
{
  CH_TIME("TracerParticleSolver::parseDeposition()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDeposition()" << endl;
  }

  std::string str;

  // Deposition for particle-mesh operations
  str = this->option<std::string>("deposition");
  if (str == "ngp") {
    m_deposition = DepositionType::NGP;
  }
  else if (str == "cic") {
    m_deposition = DepositionType::CIC;
  }
  else {
    MayDay::Error("TracerParticleSolver::parseDeposition - unknown deposition method requested.");
  }

  str = this->option<std::string>("deposition_cf");
  if (str == "interp") {
    m_coarseFineDeposition = CoarseFineDeposition::Interp;
  }
  else if (str == "halo") {
    m_coarseFineDeposition = CoarseFineDeposition::Halo;
  }
  else if (str == "halo_ngp") {
    m_coarseFineDeposition = CoarseFineDeposition::HaloNGP;
  }
  else if (str == "transition") {
    m_coarseFineDeposition = CoarseFineDeposition::Transition;
  }
  else {
    MayDay::Error("TracerParticleSolver::parseDeposition - unknown coarse-fine deposition method requested.");
  }

  // Interpolation type particle-mesh operations
  str = this->option<std::string>("interpolation");
  if (str == "ngp") {
    m_interpolation = DepositionType::NGP;
  }
  else if (str == "cic") {
    m_interpolation = DepositionType::CIC;
  }
  else {
    MayDay::Error("TracerParticleSolver::parseDeposition - unknown interpolation method requested.");
  }

  m_volumeScale = this->option<bool>("volume_scale");
}

template <typename P>
inline void
TracerParticleSolver<P>::parsePlotVariables()
{
  CH_TIME("TracerParticleSolver::parsePlotVariables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePlotVariables()" << endl;
  }

  m_plotWeight   = this->option<bool>("plot_weight");
  m_plotVelocity = this->option<bool>("plot_velocity");
}

template <typename P>
inline void
TracerParticleSolver<P>::parseVerbosity()
{
  CH_TIME("TracerParticleSolver::parseVerbosity()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseVerbosity()" << endl;
  }

  m_verbosity = this->option<int>("verbosity");
}

template <typename P>
inline void
TracerParticleSolver<P>::registerOperators() const
{
  CH_TIME("TracerParticleSolver::registerOperators()");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators()" << endl;
  }

  if (m_amr.isNull()) {
    MayDay::Abort("TracerParticleSolver::registerOperators - need to set AmrMesh!");
  }
  else {
    m_amr->registerOperator(s_particle_mesh, m_realm, m_phase);
    m_amr->registerOperator(s_eb_coar_ave, m_realm, m_phase);
    m_amr->registerParticleDeposition(m_realm, m_deposition, m_coarseFineDeposition);
  }
}

template <typename P>
inline void
TracerParticleSolver<P>::allocate()
{
  CH_TIME("TracerParticleSolver::allocate()");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate()" << endl;
  }

  // Allocate data for storing the velocity field on the mesh, and storage for the particles.
  m_amr->allocate(m_particles, m_realm);
  m_amr->allocate(m_velocityField, m_realm, m_phase, SpaceDim);
}

template <typename P>
inline void
TracerParticleSolver<P>::setName(const std::string& a_name) noexcept
{
  CH_TIME("TracerParticleSolver::setName(std::string)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setName(std::string)" << endl;
  }

  m_name = a_name;
}

template <typename P>
inline void
TracerParticleSolver<P>::setVolumeScale(const bool a_scale) noexcept
{
  CH_TIME("TracerParticleSolver::setVolumeScale(bool)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setVolumeScale(bool)" << endl;
  }

  m_volumeScale = a_scale;
}

template <typename P>
inline void
TracerParticleSolver<P>::setRealm(const std::string& a_realm)
{
  CH_TIME("TracerParticleSolver::setRealm(std::string)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setRealm(std::string)" << endl;
  }

  m_realm = a_realm;
}

template <typename P>
inline void
TracerParticleSolver<P>::setPhase(const phase::which_phase& a_phase)
{
  CH_TIME("TracerParticleSolver::setPhase(phase::which_phase)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setPhase(phase::which_phase)" << endl;
  }

  m_phase = a_phase;
}

template <typename P>
void
TracerParticleSolver<P>::setTime(const int a_step, const Real a_time, const Real a_dt)
{
  CH_TIME("TracerParticleSolver::setTime(int, Real, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setTime(int, Real, Real)" << endl;
  }

  m_timeStep = a_step;
  m_time     = a_time;
  m_dt       = a_dt;
}

template <typename P>
inline void
TracerParticleSolver<P>::setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh)
{
  CH_TIME("TracerParticleSolver::setAmr(RefCountedPtr<AmrMesh>)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setAmr(RefCountedPtr<AmrMesh>)" << endl;
  }

  m_amr = a_amrMesh;
}

template <typename P>
inline void
TracerParticleSolver<P>::setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_compGeom)
{
  CH_TIME("TracerParticleSolver::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)" << endl;
  }

  m_computationalGeometry = a_compGeom;
}

template <typename P>
inline void
TracerParticleSolver<P>::setVelocity(const EBAMRCellData& a_velocityField)
{
  CH_TIME("TracerParticleSolver::setVelocity(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setVelocity(EBAMRCellData)" << endl;
  }

  DataOps::copy(m_velocityField, a_velocityField);
}

template <typename P>
inline void
TracerParticleSolver<P>::preRegrid(const int a_lbase, const int a_oldFinestLevel)
{
  CH_TIME("TracerParticleSolver::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid(int, int)" << endl;
  }

  CH_assert(a_lbase >= 0);

  // Put particles in pre-regrid mode (the SoA container caches all levels; no lbase needed).
  m_particles.preRegrid();
}

template <typename P>
inline void
TracerParticleSolver<P>::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("TracerParticleSolver::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid(int, int, int)" << endl;
  }

  CH_assert(a_lmin >= 0);
  CH_assert(a_oldFinestLevel >= 0);
  CH_assert(a_newFinestLevel >= 0);

  m_amr->remapToNewGrids(m_particles, a_lmin, a_newFinestLevel);
  m_amr->allocate(m_velocityField, m_realm, m_phase, SpaceDim);
}

template <typename P>
inline void
TracerParticleSolver<P>::remap()
{
  CH_TIME("TracerParticleSolver::remap()");
  if (m_verbosity > 5) {
    pout() << m_name + "::remap()" << endl;
  }

  m_particles.remap();
}

template <typename P>
inline void
TracerParticleSolver<P>::setDeposition(const DepositionType a_deposition) noexcept
{
  CH_TIME("TracerParticleSolver::setDeposition");
  if (m_verbosity > 5) {
    pout() << m_name + "::setDeposition" << endl;
  }

  m_deposition = a_deposition;
}

template <typename P>
inline void
TracerParticleSolver<P>::deposit(EBAMRCellData& a_phi) const noexcept
{
  CH_TIME("TracerParticleSolver::deposit(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::deposit(EBAMRCellData)" << endl;
  }

  DataOps::setValue(a_phi, 0.0);

  CH_assert(a_phi[0]->nComp() == 1);

  m_amr->depositWeight(a_phi,
                       m_realm,
                       m_phase,
                       m_particles,
                       m_deposition,
                       m_coarseFineDeposition,
                       IrregularDeposition::Native);

  if (m_volumeScale) {
    DataOps::volumeScale(a_phi, m_amr->getDx(), m_amr->getProbLo());
  }
}

template <typename P>
void
TracerParticleSolver<P>::interpolateWeight(const EBAMRCellData& a_scalar) noexcept
{
  CH_TIME("TracerParticleSolver::interpolateWeight(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::interpolateWeight(EBAMRCellData)" << endl;
  }

  m_amr->interpolateWeight(m_particles, m_realm, m_phase, a_scalar, m_interpolation, true);
}

template <typename P>
inline void
TracerParticleSolver<P>::interpolateVelocities()
{
  CH_TIME("TracerParticleSolver::interpolateVelocities()");
  if (m_verbosity > 5) {
    pout() << m_name + "::interpolateVelocities()" << endl;
  }

  m_amr->interpolateParticles<D_DECL(&P::v_x, &P::v_y, &P::v_z)>(m_particles,
                                                                 m_realm,
                                                                 m_phase,
                                                                 m_velocityField,
                                                                 m_interpolation,
                                                                 true);
}

template <typename P>
inline void
TracerParticleSolver<P>::writePlotFile()
{
  CH_TIME("TracerParticleSolver::writePlotFile()");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotFile()" << endl;
  }

  // Number of output components and their names
  const int                 numPlotVars  = this->getNumberOfPlotVariables();
  const Vector<std::string> plotVarNames = this->getPlotVariableNames();

  // Allocate storage
  EBAMRCellData output;
  m_amr->allocate(output, m_realm, m_phase, numPlotVars);
  DataOps::setValue(output, 0.0);

  // Copy internal data to be plotted over to 'output'
  int icomp = 0;
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->writePlotData(*output[lvl], icomp, m_realm, lvl);
  }

  // Filename
  char filename[100];
  sprintf(filename, "%s.step%07d.%dd.hdf5", m_name.c_str(), m_timeStep, SpaceDim);
  std::string fname(filename);

  // Alias, because Chombo's EBAMRIO wants raw pointers (but we stick to smart pointers, like God intended).
  Vector<LevelData<EBCellFAB>*> outputPtr;
  m_amr->alias(outputPtr, output);

#ifdef CH_USE_HDF5
  constexpr int numPlotGhost = 0;

  DischargeIO::writeEBHDF5(fname,
                           plotVarNames,
                           m_amr->getGrids(m_realm),
                           outputPtr,
                           m_amr->getDomains(),
                           m_amr->getDx(),
                           m_amr->getRefinementRatios(),
                           m_dt,
                           m_time,
                           m_amr->getProbLo(),
                           DischargeIO::getUseProbLo(),
                           m_amr->getFinestLevel() + 1,
                           numPlotGhost);
#endif
}

template <typename P>
inline int
TracerParticleSolver<P>::getNumberOfPlotVariables() const
{
  CH_TIME("TracerParticleSolver::getNumberOfPlotVariables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getNumberOfPlotVariables()" << endl;
  }

  return this->variables().numberOfPlotComponents();
}

template <typename P>
inline Vector<std::string>
TracerParticleSolver<P>::getPlotVariableNames() const
{
  CH_TIME("TracerParticleSolver::getPlotVariableNames()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPlotVariableNames()" << endl;
  }

  return this->variables().plotNames();
}

template <typename P>
inline VariableTable
TracerParticleSolver<P>::variables() const
{
  CH_TIME("TracerParticleSolver::variables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::variables()" << endl;
  }

  using Kind = VariableTable::Kind;

  std::vector<std::string> velocityNames = {"x-velocity " + m_name, "y-velocity " + m_name};

  if (SpaceDim == 3) {
    velocityNames.emplace_back("z-velocity " + m_name);
  }

  VariableTable table;

  // The weights are deposited on every level for each level that is plotted.
  table.add(
    "weight",
    "1/m^3",
    Kind::Cell,
    Location::Cell::Center,
    {m_name + " density"},
    m_plotWeight,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      EBAMRCellData weight;

      m_amr->allocate(weight, m_realm, m_phase, 1);

      this->deposit(weight);

      this->writeData(a_output, a_comp, weight, a_outputRealm, a_level, false, true);
    });

  // Plotting moves the velocity to the centroids.
  table.add(
    "velocity",
    "m/s",
    Kind::Cell,
    Location::Cell::Center,
    velocityNames,
    m_plotVelocity,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeData(a_output, a_comp, m_velocityField, a_outputRealm, a_level, true, true);
    });

  return table;
}

template <typename P>
inline void
TracerParticleSolver<P>::writePlotData(LevelData<EBCellFAB>& a_output,
                                       int&                  a_comp,
                                       const std::string&    a_outputRealm,
                                       const int             a_level) const noexcept
{
  CH_TIME("TracerParticleSolver::writePlotData");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotData" << endl;
  }

  this->variables().writePlotData(a_output, a_comp, a_outputRealm, a_level);
}

template <typename P>
void
TracerParticleSolver<P>::writeData(LevelData<EBCellFAB>& a_output,
                                   int&                  a_comp,
                                   const EBAMRCellData&  a_data,
                                   const std::string     a_outputRealm,
                                   const int             a_level,
                                   const bool            a_interpToCentroids,
                                   const bool            a_interpGhost) const noexcept
{
  CH_TIMERS("TracerParticleSolver::writeData");
  CH_TIMER("TracerParticleSolver::writeData::allocate", t1);
  CH_TIMER("TracerParticleSolver::writeData::local_copy", t2);
  CH_TIMER("TracerParticleSolver::writeData::interp_ghost", t3);
  CH_TIMER("TracerParticleSolver::writeData::interp_centroid", t4);
  CH_TIMER("TracerParticleSolver::writeData::final_copy", t5);
  if (m_verbosity > 5) {
    pout() << m_name + "::writeData" << endl;
  }

  // Number of components we are working with.
  const int numComp = a_data[a_level]->nComp();

  CH_START(t1);
  LevelData<EBCellFAB> scratch;
  m_amr->allocate(scratch, m_realm, m_phase, a_level, numComp);
  CH_STOP(t1);

  CH_START(t2);
  m_amr->copyData(scratch, *a_data[a_level], a_level, m_realm, m_realm);
  CH_STOP(t2);

  // Interpolate ghost cells
  CH_START(t3);
  if (a_level > 0 && a_interpGhost) {
    m_amr->interpGhost(scratch, *a_data[a_level - 1], a_level, m_realm, m_phase);
  }
  CH_STOP(t3);

  CH_START(t4);
  if (a_interpToCentroids) {
    m_amr->interpToCentroids(scratch, m_realm, m_phase, a_level);
  }
  CH_STOP(t4);

  DataOps::setCoveredValue(scratch, *m_amr->getCoveredCells(m_realm, m_phase)[a_level], 0.0);

  CH_START(t5);
  const Interval srcInterv(0, numComp - 1);
  const Interval dstInterv(a_comp, a_comp + numComp - 1);
  m_amr->copyData(a_output, scratch, a_level, a_outputRealm, m_realm, dstInterv, srcInterv);
  CH_STOP(t5);

  a_comp += numComp;
}

#ifdef CH_USE_HDF5
template <typename P>
inline void
TracerParticleSolver<P>::writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const
{
  CH_TIME("TracerParticleSolver::writeCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointLevel(CheckpointData, int)" << endl;
  }

  a_checkpoint.writeParticles(m_name + "_particles", m_particles[a_level]);
}
#endif

#ifdef CH_USE_HDF5
template <typename P>
inline void
TracerParticleSolver<P>::readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level)
{
  CH_TIME("TracerParticleSolver::readCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointLevel(CheckpointData, int)" << endl;
  }

  a_checkpoint.readParticles(m_name + "_particles", m_particles[a_level]);
}
#endif

template <typename P>
Real
TracerParticleSolver<P>::computeDt() const
{
  CH_TIME("TracerParticleSolver::computeDt()");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDt()" << endl;
  }

  Real dt = std::numeric_limits<Real>::infinity();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(min : dt)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const ParticleSoA<P>&     leaf        = m_particles[lvl][din];
      const std::size_t         n           = leaf.size();
      const ParticleReal* const v[SpaceDim] = {
        D_DECL(leaf.template column<&P::v_x>(), leaf.template column<&P::v_y>(), leaf.template column<&P::v_z>())};

      for (std::size_t i = 0; i < n; i++) {
        for (int dir = 0; dir < SpaceDim; dir++) {
          dt = std::min(dt, dx[dir] / std::abs(static_cast<Real>(v[dir][i])));
        }
      }
    }
  }

  // Get the minimum of dt over all MPI ranks.
  dt = ParallelOps::min(dt);

  return dt;
}

template <typename P>
inline ParticleContainer<P>&
TracerParticleSolver<P>::getParticles()
{
  CH_TIME("TracerParticleSolver::getParticles()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getParticles()" << endl;
  }

  return m_particles;
}

template <typename P>
inline const ParticleContainer<P>&
TracerParticleSolver<P>::getParticles() const
{
  CH_TIME("TracerParticleSolver::getParticles()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getParticles()" << endl;
  }

  return m_particles;
}

template <typename P>
inline const EBAMRCellData&
TracerParticleSolver<P>::getVelocityField() const
{
  CH_TIME("TracerParticleSolver::getVelocityField()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getVelocityField()" << endl;
  }

  return m_velocityField;
}

template <typename P>
inline DepositionType
TracerParticleSolver<P>::getDepositionType() const
{
  CH_TIME("TracerParticleSolver::getDepositionType");
  if (m_verbosity > 5) {
    pout() << m_name + "::getDepositionType" << endl;
  }

  return m_deposition;
}

template <typename P>
inline CoarseFineDeposition
TracerParticleSolver<P>::getCoarseFineDepositionType() const
{
  CH_TIME("TracerParticleSolver::getCoarseFineDepositionType");
  if (m_verbosity > 5) {
    pout() << m_name + "::getCoarseFineDepositionType" << endl;
  }

  return m_coarseFineDeposition;
}

template <typename P>
inline DepositionType
TracerParticleSolver<P>::getInterpolationType() const
{
  CH_TIME("TracerParticleSolver::getInterpolationType");
  if (m_verbosity > 5) {
    pout() << m_name + "::getInterpolationType" << endl;
  }

  return m_interpolation;
}

template <typename P>
void
TracerParticleSolver<P>::readCaseBlock()
{
  CH_TIME("TracerParticleSolver::readCaseBlock()");

  CH_assert(m_optionsTable != nullptr);

  const Case::Json block = ParmParseBridge::block("stepper.tracer", *m_optionsTable, m_className);

  if (!(m_caseBlock.is_null())) {
    m_optionsTable->reportStaticChanges(block, m_caseBlock, "stepper.tracer");
  }

  m_caseBlock = block;
}

template <typename P>
template <class T>
T
TracerParticleSolver<P>::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
