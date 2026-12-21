/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_McPhoto.cpp
 * @brief  Implementation of CD_McPhoto.H
 * @author Robert Marskar
 * @todo   Create new classes for handling domain BCs -- the old ones stink.
 */

// Std includes
#include <limits>
#include <ctime>
#include <chrono>

// Chombo includes
#include <ParticleIO.H>

// Our includes
#include <CD_ParticleManagement.H>
#include <CD_Location.H>
#include <CD_McPhoto.H>
#include <CD_DataOps.H>
#include <CD_Units.H>
#include <CD_ParticleOps.H>
#include <CD_Random.H>
#include <CD_DischargeIO.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

McPhoto::McPhoto() : m_dirtySampling(false)
{
  CH_TIME("McPhoto::McPhoto");

  m_name         = "McPhoto";
  m_className    = "McPhoto";
  m_optionsTable = &McPhoto::options();

  m_stationary = false;
}

McPhoto::~McPhoto() = default;

bool
McPhoto::advance(const Real a_dt, EBAMRCellData& a_phi, const EBAMRCellData& a_source, const bool /*a_zerophi*/)
{
  CH_TIME("McPhoto::advance");
  if (m_verbosity > 5) {
    pout() << m_name + "::advance" << endl;
  }

  // clang-format off
  // Note: This routine does an on-the-fly generation of photons based on the contents in a_source. This routine is primarily
  //       written for fluid methods since all input/output parameters happen on the mesh. Most particle solvers will use a different
  //       approach and will probably fill m_sourcePhotons through a kinetic interface and use advancePhotonsInstantaneous or advancePhotonsTransient.
  //
  //       If you find yourself calling this routine with a pure particle method, you're may be doing something you shouldn't....
  //
  //       This routine is a bit convoluted because it permits sub-sampling of the photons generated in the grid cells. That is, instead of generating
  //       all photons at once and moving them, we divide them into packets and advance the packets independently of one another. This results in additional
  //       MPI calls, but can reduce memory when many photons are generated per cell.
  // clang-format on

  DataOps::setValue(a_phi, 0.0);

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<EBAMRCellData> numPhysPhotonsTotal  = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);
  Scratch<EBAMRCellData> numPhysPhotonsPacket = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                                   m_phase,
                                                                                   m_numSamplingPackets,
                                                                                   ghost);

  // clang-format off
  // Recall: m_photons are 'traveling' photons, m_sourcePhotons are photons to be transferred into m_photons before transport over dt,
  //         and m_ebPhotons and m_domainPhotons are photons that strike the EB or domain boundaries.
  //
  //         If we're doing an instantaneous solver, do a safety cleanout of m_photons first (past photons have been absorbed on the mesh).
  // clang-format on
  if (m_instantaneous) {
    this->clear(m_photons);
  }

  this->clear(m_bulkPhotons);
  this->clear(m_sourcePhotons);
  this->clear(m_ebPhotons);
  this->clear(m_domainPhotons);

  this->computeNumPhysicalPhotons(numPhysPhotonsTotal, numPhysPhotonsPacket, a_source, a_dt);

  // Advance photons either instantaneously or transiently. For transient advances
  if (!m_dirtySampling) {
    // This is the regular code, which works for both EB and non-EB, using instantaneous or transient
    // propagation of the photons
    if (m_instantaneous) {
      const size_t maxPhotonsPerPacket = m_maxPhotonsGeneratedPerCell / m_numSamplingPackets;
      const size_t remainder           = m_maxPhotonsGeneratedPerCell % m_numSamplingPackets;

      ParticleContainer<Photon> scratchPhotons;
      m_amr->allocate(scratchPhotons, m_realm);

      Scratch<EBAMRCellData> phi = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);

      for (int i = 0; i < m_numSamplingPackets; i++) {
        const size_t maxPhotonsPerCell = (i == 0) ? maxPhotonsPerPacket + remainder : maxPhotonsPerPacket;

        const EBAMRCellData& numPhysPhotons = m_amr->slice(*numPhysPhotonsPacket, Interval(i, i));

        this->generateComputationalPhotons(m_photons, numPhysPhotons, maxPhotonsPerCell);
        this->advancePhotonsInstantaneous(scratchPhotons, m_ebPhotons, m_domainPhotons, m_photons);

        // Absorb the bulk photons on the mesh.
        this->depositPhotons(phi, scratchPhotons, m_deposition);
        DataOps::incr(a_phi, phi, 1.0);

        // Store the photons that were absorbed.
        m_bulkPhotons.transferParticles(scratchPhotons.getParticles());
        scratchPhotons.clearParticles();
      }
    }
    else {
      this->generateComputationalPhotons(m_photons, numPhysPhotonsTotal, m_maxPhotonsGeneratedPerCell);
      this->advancePhotonsTransient(m_bulkPhotons, m_ebPhotons, m_domainPhotons, m_photons, a_dt);
      this->remap(m_photons);
      this->depositPhotons(a_phi, m_bulkPhotons, m_deposition);
    }
  }
  else {
    const size_t maxPhotonsPerPacket = m_maxPhotonsGeneratedPerCell / m_numSamplingPackets;
    const size_t remainder           = m_maxPhotonsGeneratedPerCell % m_numSamplingPackets;

    ParticleContainer<NoPayload> pointParticles;
    m_amr->allocate(pointParticles, m_realm);

    for (int i = 0; i < m_numSamplingPackets; i++) {
      const size_t maxPhotonsPerCell = (i == 0) ? maxPhotonsPerPacket + remainder : maxPhotonsPerPacket;

      const EBAMRCellData& numPhysPhotons = m_amr->slice(*numPhysPhotonsPacket, Interval(i, i));

      this->dirtySamplePhotons(pointParticles, a_phi, numPhysPhotons, maxPhotonsPerCell);
    }
  }

  m_amr->conservativeAverage(a_phi, m_realm, m_phase);
  m_amr->interpGhost(a_phi, m_realm, m_phase);

  return true;
}

bool
McPhoto::isInstantaneous()
{
  return m_instantaneous;
}

const Options&
McPhoto::options()
{
  static const Options table = []() {
    Options ret = RtSolver::baseOptions("McPhoto");

    ret
      .add<bool>("instantaneous",
                 "Absorb every photon in the step it is emitted, ignoring the travel time. With false, photons move a "
                 "distance c dt per step and are kept until absorbed")
      .defaultValue(true)
      .runtime()
      .add<int>("max_photons_per_cell",
                "Largest number of computational photons generated in a cell per step; above this the photons carry "
                "weights. 0 or less generates one computational photon per physical photon. Only used when the solver "
                "generates photons from a source term, which ItoKMC does not")
      .defaultValue(32)
      .runtime()
      .add<int>("num_sampling_packets",
                "Generate the photons of a step in this many packets, one after another, to reduce memory when many "
                "photons are generated per cell. Instantaneous mode only; not used in ItoKMC")
      .defaultValue(1)
      .minimum(1)
      .runtime()
      .advanced()
      .add<std::string>("deposition_irreg",
                        "Deposition of photons absorbed in cut cells: 'native' (as on the regular grid), 'ngp' (the "
                        "whole cloud in the photon's own cell), or 'redistribute' or 'redistribute_blended' (the "
                        "excess mass is moved to neighbouring cells, the latter with the blended divergence)")
      .defaultValue(std::string("native"))
      .choices({"native", "ngp", "redistribute", "redistribute_blended"})
      .runtime()
      .add<bool>("transparent_eb",
                 "Let photons pass through the embedded boundary without being absorbed. Instantaneous mode only")
      .defaultValue(false)
      .runtime()
      .add<std::vector<std::string>>("plt_vars",
                                     "Variables written to plot files: 'phi' (absorbed photon density), 'src' (source "
                                     "term), 'phot' (photons in flight), 'bulk_phot' (photons absorbed in the gas), "
                                     "'eb_phot' and 'dom_phot' (photons absorbed on the embedded and domain "
                                     "boundaries) and 'src_phot' (source photons)")
      .defaultValue(std::vector<std::string>{"phi", "src", "phot"})
      .choices({"phi", "src", "phot", "eb_phot", "dom_phot", "bulk_phot", "src_phot"})
      .runtime()
      .add<std::string>("intersection_alg",
                        "How photon paths are intersected with the embedded boundary: 'raycast' steps along the path "
                        "by the distance to the boundary, which needs an implicit function that does not overstate "
                        "the distance; 'bisection' checks the sign of the implicit function every bisect_step along "
                        "the path. Use bisection with geometries such as Perlin noise, which overstate the distance")
      .defaultValue(std::string("raycast"))
      .choices({"raycast", "bisection"})
      .runtime()
      .add<Real>("bisect_step",
                 "Length of the intervals in which the bisection test checks the photon path, relative to the "
                 "smallest grid spacing. Must be smaller than the thinnest body. Only used with intersection_alg "
                 "'bisection'")
      .defaultValue(0.5)
      .minimum(0.0)
      .runtime()
      .advanced()
      .add<std::string>("photon_generation",
                        "How the number of physical photons in a cell is obtained from the source: 'deterministic' "
                        "rounds the expected number, and 'stochastic' draws it from a Poisson distribution. Use "
                        "deterministic if the source already holds sampled photon numbers. Not used in ItoKMC")
      .defaultValue(std::string("deterministic"))
      .choices({"deterministic", "stochastic"})
      .runtime()
      .add<std::string>("source_type",
                        "What the source term holds: 'number' (photons per cell), 'volume' (photons per m^3), "
                        "'volume_rate' (photons per m^3 per s) or 'rate' (photons per s). With CdrPlasmaJSON use "
                        "number if its discrete_photons is true and volume_rate otherwise. Not used in ItoKMC")
      .defaultValue(std::string("number"))
      .choices({"number", "volume", "volume_rate", "rate"})
      .runtime()
      .add<std::string>("deposition",
                        "Deposition kernel for absorbed photons: 'cic' (cloud-in-cell) or 'ngp' (nearest grid point)")
      .defaultValue(std::string("cic"))
      .choices({"cic", "ngp"})
      .add<std::string>("deposition_cf",
                        "Deposition of photons near refinement boundaries: 'interp' (fine mass interpolated from the "
                        "coarser level), 'halo' (coarse-side photons deposited on the finer level with the coarse "
                        "width), 'halo_ngp' (coarse-side photons deposited with NGP) or 'transition'. halo and "
                        "transition do not work with periodic domains")
      .defaultValue(std::string("transition"))
      .choices({"interp", "halo", "halo_ngp", "transition"})
      .add<bool>("dirty_sampling",
                 "Cheap photon sampling that ignores boundary intersections and treats transport as instantaneous. "
                 "For testing only. Not used in ItoKMC")
      .defaultValue(false)
      .runtime()
      .advanced();

    return ret;
  }();

  return table;
}

void
McPhoto::parseOptions()
{
  CH_TIME("McPhoto::parseOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseTransparentBoundaries();
  this->parsePseudoPhotons();
  this->parsePhotoGeneration();
  this->parseSourceType();
  this->parseDeposition();
  this->parseIntersectionEB();
  this->parsePlotVariables();
  this->parseInstantaneous();
  this->parseDivergenceComputation();
  this->parseDirtySampling();
}

void
McPhoto::parseRuntimeOptions()
{
  CH_TIME("McPhoto::parseRuntimeOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseTransparentBoundaries();
  this->parsePseudoPhotons();
  this->parsePhotoGeneration();
  this->parseSourceType();
  this->parseDeposition();
  this->parseIntersectionEB();
  this->parsePlotVariables();
  this->parseInstantaneous();
  this->parseDivergenceComputation();
  this->parseDirtySampling();
}

void
McPhoto::parseTransparentBoundaries()
{
  CH_TIME("McPhoto::parseTransparentBoundaries");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseTransparentBoundaries" << endl;
  }

  m_transparentEB = this->option<bool>("transparent_eb");
}

void
McPhoto::parseDirtySampling()
{
  CH_TIME("McPhoto::parseDirtySampling");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDirtySampling" << endl;
  }

  m_dirtySampling = false;

  m_dirtySampling = this->option<bool>("dirty_sampling");
}

void
McPhoto::parseDivergenceComputation()
{
  CH_TIME("McPhoto::parseDivergenceComputation");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDivergenceComputation" << endl;
  }

  std::string irrStr;
  irrStr                = this->option<std::string>("deposition_irreg");
  m_irregularDeposition = irregularDepositionFromString(irrStr);

  if (m_irregularDeposition == IrregularDeposition::Mirror) {
    MayDay::Error("McPhoto::parseOptions - 'deposition_irreg = mirror' is not supported by McPhoto");
  }
}

void
McPhoto::parseInstantaneous()
{
  CH_TIME("McPhoto::parseInstantaneous");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseInstantaneous" << endl;
  }

  m_instantaneous = this->option<bool>("instantaneous");
}

void
McPhoto::parsePseudoPhotons()
{
  CH_TIME("McPhoto::parsePseudoPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePseudoPhotons" << endl;
  }

  int maxPhotons;

  m_numSamplingPackets = this->option<int>("num_sampling_packets");
  maxPhotons           = this->option<int>("max_photons_per_cell");

  if (maxPhotons <= 0) {
    m_maxPhotonsGeneratedPerCell = std::numeric_limits<size_t>::max();
  }
  else {
    m_maxPhotonsGeneratedPerCell = (size_t)maxPhotons;
  }

  if (m_numSamplingPackets <= 0) {
    m_numSamplingPackets = 1;
  }
}

void
McPhoto::parsePhotoGeneration()
{
  CH_TIME("McPhoto::parsePhotoGeneration");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePhotoGeneration" << endl;
  }

  std::string str;
  str = this->option<std::string>("photon_generation");

  if (str == "deterministic") {
    m_photoGenerationMethod = PhotonGeneration::Deterministic;
  }
  else if (str == "stochastic") {
    m_photoGenerationMethod = PhotonGeneration::Stochastic;
  }
  else {
    MayDay::Error("McPhoto::set_PhotonGeneration - unknown photon generation type requested");
  }
}

void
McPhoto::parseSourceType()
{
  CH_TIME("McPhoto::parseSourceType");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseSourceType" << endl;
  }

  std::string str;
  str = this->option<std::string>("source_type");

  if (str == "number") {
    m_sourceType = SourceType::Number;
  }
  else if (str == "volume") {
    m_sourceType = SourceType::PerVol;
  }
  else if (str == "volume_rate") {
    m_sourceType = SourceType::PerVolSecond;
  }
  else if (str == "rate") {
    m_sourceType = SourceType::PerSecond;
  }
  else {
    MayDay::Error("McPhoto::setSourceType - unknown source type requested");
  }
}

void
McPhoto::parseIntersectionEB()
{
  CH_TIME("McPhoto::parseIntersectionEB");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseIntersectionEB" << endl;
  }

  std::string str;

  str          = this->option<std::string>("intersection_alg");
  m_bisectStep = this->option<Real>("bisect_step");

  if (str == "raycast") {
    m_intersectionEB = IntersectionEB::Raycast;
  }
  else if (str == "bisection") {
    m_intersectionEB = IntersectionEB::Bisection;
  }
  else {
    MayDay::Error("McPhoto::parseIntersectionEB -- logic bust");
  }
}

void
McPhoto::parseDeposition()
{
  CH_TIME("McPhoto::parseDeposition");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDeposition" << endl;
  }

  std::string str;
  str = this->option<std::string>("deposition");

  if (str == "ngp") {
    m_deposition = DepositionType::NGP;
  }
  else if (str == "cic") {
    m_deposition = DepositionType::CIC;
  }
  else {
    MayDay::Error("McPhoto::parseDeposition - unsupported deposition method requested");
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
    MayDay::Error("McPhoto::parseDeposition - unknown coarse-fine deposition method requested.");
  }
}

void
McPhoto::parsePlotVariables()
{
  CH_TIME("McPhoto::parsePlotVariables");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePlotVariables" << endl;
  }

  m_plotPhi           = false;
  m_plotSource        = false;
  m_plotPhotons       = false;
  m_plotBulkPhotons   = false;
  m_plotEBPhotons     = false;
  m_plotDomainPhotons = false;
  m_plotSourcePhotons = false;

  const std::vector<std::string> str = this->option<std::vector<std::string>>("plt_vars");

  const int num = static_cast<int>(str.size());

  for (int i = 0; i < num; i++) {
    if (str[i] == "phi") {
      m_plotPhi = true;
    }
    else if (str[i] == "src") {
      m_plotSource = true;
    }
    else if (str[i] == "phot") {
      m_plotPhotons = true;
    }
    else if (str[i] == "bulk_phot") {
      m_plotBulkPhotons = true;
    }
    else if (str[i] == "eb_phot") {
      m_plotEBPhotons = true;
    }
    else if (str[i] == "dom_phot") {
      m_plotDomainPhotons = true;
    }
    else if (str[i] == "src_phot") {
      m_plotSourcePhotons = true;
    }
  }
}

void
McPhoto::clear(const WhichContainer& a_which)
{
  CH_TIME("McPhoto::clear(WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::clear(WhichContainer)" << endl;
  }

  switch (a_which) {
  case WhichContainer::Photons: {
    m_photons.clearParticles();

    break;
  }
  case WhichContainer::Bulk: {
    m_bulkPhotons.clearParticles();

    break;
  }
  case WhichContainer::EB: {
    m_ebPhotons.clearParticles();

    break;
  }
  case WhichContainer::Domain: {
    m_domainPhotons.clearParticles();

    break;
  }
  case WhichContainer::Source: {
    m_sourcePhotons.clearParticles();

    break;
  }
  default: {
    MayDay::Error("McPhoto::sortPhotonsByCell -- logic bust");

    break;
  }
  }
}

void
McPhoto::clear()
{
  CH_TIME("McPhoto::clear()");
  if (m_verbosity > 5) {
    pout() << m_name + "::clear()" << endl;
  }

  this->clear(m_photons);
}

void
McPhoto::clear(ParticleContainer<Photon>& a_photons)
{
  CH_TIME("McPhoto::clear(ParticleContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::clear(ParticleContainer)" << endl;
  }

  a_photons.clearParticles();
}

void
McPhoto::allocate()
{
  CH_TIME("McPhoto::allocate");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate" << endl;
  }

  // Allocate mesh data
  m_amr->allocate(m_phi, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_source, m_realm, m_phase, m_nComp);

  // Allocate particle data holders
  m_amr->allocate(m_photons, m_realm);
  m_amr->allocate(m_bulkPhotons, m_realm);
  m_amr->allocate(m_ebPhotons, m_realm);
  m_amr->allocate(m_domainPhotons, m_realm);
  m_amr->allocate(m_sourcePhotons, m_realm);
}

void
McPhoto::preRegrid(const int /*a_lmin*/, const int /*a_oldFinestLevel*/)
{
  CH_TIME("McPhoto::preRegrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::pre_grid" << endl;
  }

  m_photons.preRegrid();
  m_bulkPhotons.preRegrid();
  m_ebPhotons.preRegrid();
  m_domainPhotons.preRegrid();
  m_sourcePhotons.preRegrid();

  this->deallocate();
}

void
McPhoto::deallocate()
{
  CH_TIME("McPhoto::deallocate");
  if (m_verbosity > 5) {
    pout() << m_name + "::deallocate" << endl;
  }

  m_phi.clear();
  m_source.clear();
}

void
McPhoto::regrid(const int a_lmin, const int /*a_oldFinestLevel*/, const int a_newFinestLevel)
{
  CH_TIME("McPhoto::regrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid" << endl;
  }

  // Mesh data regrids
  m_amr->allocate(m_phi, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_source, m_realm, m_phase, m_nComp);

  m_amr->remapToNewGrids(m_photons, a_lmin, a_newFinestLevel);
  m_amr->remapToNewGrids(m_bulkPhotons, a_lmin, a_newFinestLevel);
  m_amr->remapToNewGrids(m_ebPhotons, a_lmin, a_newFinestLevel);
  m_amr->remapToNewGrids(m_domainPhotons, a_lmin, a_newFinestLevel);
  m_amr->remapToNewGrids(m_sourcePhotons, a_lmin, a_newFinestLevel);

  // m_phi holds the density of the photons absorbed during the previous advance, i.e. the population in
  // m_bulkPhotons. m_photons holds the photons that are still in flight.
  this->depositPhotons(m_phi, m_bulkPhotons, m_deposition);
}

void
McPhoto::sortPhotonsByCell(const WhichContainer& a_which)
{
  CH_TIME("McPhoto::sortPhotonsByCell(WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::sortPhotonsByCell(WhichContainer)" << endl;
  }

  switch (a_which) {
  case WhichContainer::Photons: {
    m_photons.organizeParticlesByCell();

    break;
  }
  case WhichContainer::Bulk: {
    m_bulkPhotons.organizeParticlesByCell();

    break;
  }
  case WhichContainer::EB: {
    m_ebPhotons.organizeParticlesByCell();

    break;
  }
  case WhichContainer::Domain: {
    m_domainPhotons.organizeParticlesByCell();

    break;
  }
  case WhichContainer::Source: {
    m_sourcePhotons.organizeParticlesByCell();

    break;
  }
  default: {
    MayDay::Error("McPhoto::sortPhotonsByCell -- logic bust");

    break;
  }
  }
}

void
McPhoto::sortPhotonsByPatch(const WhichContainer& a_which)
{
  CH_TIME("McPhoto::sortPhotonsByPatch(WhichContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::sortPhotonsByPatch(WhichContainer)" << endl;
  }

  switch (a_which) {
  case WhichContainer::Photons: {
    m_photons.organizeParticlesByPatch();

    break;
  }
  case WhichContainer::Bulk: {
    m_bulkPhotons.organizeParticlesByPatch();

    break;
  }
  case WhichContainer::EB: {
    m_ebPhotons.organizeParticlesByPatch();

    break;
  }
  case WhichContainer::Domain: {
    m_domainPhotons.organizeParticlesByPatch();

    break;
  }
  case WhichContainer::Source: {
    m_sourcePhotons.organizeParticlesByPatch();

    break;
  }
  default: {
    MayDay::Error("McPhoto::sortPhotonsByPatch -- logic bust");

    break;
  }
  }
}

void
McPhoto::registerOperators()
{
  CH_TIME("McPhoto::registerOperators");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators" << endl;
  }

  if (m_amr.isNull()) {
    MayDay::Error("McPhoto::registerOperators - m_amr is null, need to set AmrMesh.");
  }
  else {
    m_amr->registerOperator(s_eb_coar_ave, m_realm, m_phase);
    m_amr->registerOperator(s_eb_fill_patch, m_realm, m_phase);
    m_amr->registerOperator(s_eb_mass_redist, m_realm, m_phase);
    m_amr->registerOperator(s_particle_mesh, m_realm, m_phase);
    m_amr->registerOperator(s_noncons_div, m_realm, m_phase);
    m_amr->registerParticleDeposition(m_realm, m_deposition, m_coarseFineDeposition);
  }
}

void
McPhoto::computeBoundaryFlux(EBAMRIVData& a_ebFlux, const EBAMRCellData& /*a_phi*/)
{
  CH_TIME("McPhoto::computeBoundaryFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeBoundaryFlux" << endl;
  }

  DataOps::setValue(a_ebFlux, 0.0);
}

void
McPhoto::computeDomainFlux(EBAMRIFData& a_domainFlux, const EBAMRCellData& /*a_phi*/)
{
  CH_TIME("McPhoto::computeDomainFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDomainFlux" << endl;
  }

  DataOps::setValue(a_domainFlux, 0.0);
}

void
McPhoto::computeFlux(EBAMRCellData& /*a_flux*/, const EBAMRCellData& /*a_phi*/)
{
  CH_TIME("McPhoto::computeFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeFlux" << endl;
  }

  const std::string
    str = "McPhoto::computeFlux - Fluid flux can't be computed with discrete photons. Calling this is an error";

  MayDay::Error(str.c_str());
}

void
McPhoto::computeDensity(EBAMRCellData& /*a_isotropic*/, const EBAMRCellData& /*a_phi*/)
{
  CH_TIME("McPhoto::computeDensity");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDensity" << endl;
  }

  MayDay::Error(
    "McPhoto::computeDensity - can't compute density from RTE solution with discrete photons. Maybe you meant to deposit photons?");
}

void
McPhoto::writePlotFile()
{
  CH_TIME("McPhoto::writePlotFile");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotFile" << endl;
  }

  MayDay::Error("McPhoto::writePlotFile - not implemented for McPhoto (yet)");
}

#ifdef CH_USE_HDF5
void
McPhoto::writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const
{
  CH_TIME("McPhoto::writeCheckpointLevel");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointLevel" << endl;
  }

  a_checkpoint.writeVariable(m_name, m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.writeParticles(m_name + "_particles", m_photons[a_level]);
}
#endif

#ifdef CH_USE_HDF5
void
McPhoto::readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level)
{
  CH_TIME("McPhoto::readCheckpointLevel");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointLevel" << endl;
  }

  a_checkpoint.readVariable(m_name, m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.readParticles(m_name + "_particles", m_photons[a_level]);
}
#endif

VariableTable
McPhoto::variables() const
{
  CH_TIME("McPhoto::variables");
  if (m_verbosity > 5) {
    pout() << m_name + "::variables" << endl;
  }

  using Kind = VariableTable::Kind;

  VariableTable table;

  table.add(
    "phi",
    "1/m^3",
    Kind::Cell,
    Location::Cell::Center,
    {},
    m_plotPhi,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeData(a_output, a_comp, m_phi, a_outputRealm, a_level, false, true);
    });
  table.add(
    "src",
    "1/(m^3 s)",
    Kind::Cell,
    Location::Cell::Center,
    {},
    m_plotSource,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeData(a_output, a_comp, m_source, a_outputRealm, a_level, false, true);
    });

  // Photons are deposited on the mesh with NGP for plotting.
  const auto photons = [this](const ParticleContainer<Photon>& a_photons) -> VariableTable::Plot {
    const ParticleContainer<Photon>* photons = &a_photons;

    return [this, photons](LevelData<EBCellFAB>& a_output,
                           int&                  a_comp,
                           const std::string&    a_outputRealm,
                           const int             a_level) -> void {
      Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(m_realm,
                                                                       m_phase,
                                                                       a_level,
                                                                       m_nComp,
                                                                       m_amr->getNumberOfGhostCells());

      this->depositPhotonsNGP(*scratch, *photons, a_level);

      m_amr->copyData(a_output,
                      *scratch,
                      a_level,
                      a_outputRealm,
                      m_realm,
                      Interval(a_comp, a_comp),
                      Interval(0, 0),
                      CopyStrategy::ValidGhost,
                      CopyStrategy::ValidGhost);

      a_comp++;
    };
  };

  table.add("phot", "1", Kind::Cell, Location::Cell::Center, {}, m_plotPhotons, photons(m_photons));
  table.add("bulk_phot", "1", Kind::Cell, Location::Cell::Center, {}, m_plotBulkPhotons, photons(m_bulkPhotons));
  table.add("eb_phot", "1", Kind::Cell, Location::Cell::Center, {}, m_plotEBPhotons, photons(m_ebPhotons));
  table.add("dom_phot", "1", Kind::Cell, Location::Cell::Center, {}, m_plotDomainPhotons, photons(m_domainPhotons));
  table.add("src_phot", "1", Kind::Cell, Location::Cell::Center, {}, m_plotSourcePhotons, photons(m_sourcePhotons));

  return table;
}

int
McPhoto::domainBcMap(const int a_dir, const Side::LoHiSide a_side)
{
  const int iside = (a_side == Side::Lo) ? 0 : 1;

  return 2 * a_dir + iside;
}

Real
McPhoto::randomExponential(const Real a_rate) noexcept
{
  if (a_rate <= 0.0) {
    return std::numeric_limits<Real>::infinity();
  }
  std::exponential_distribution<Real> dist(a_rate);
  return Random::get(dist);
}

void
McPhoto::computeNumPhysicalPhotons(EBAMRCellData&       a_numPhysPhotonsTotal,
                                   EBAMRCellData&       a_numPhysPhotonsPacket,
                                   const EBAMRCellData& a_source,
                                   const Real           a_dt) const noexcept
{
  CH_TIME("McPhoto::computeNumPhysicalPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeNumPhysicalPhotons" << endl;
  }

  CH_assert(a_numPhysPhotonsTotal[0]->nComp() == 1);
  CH_assert(a_numPhysPhotonsPacket[0]->nComp() == m_numSamplingPackets);
  CH_assert(a_source[0]->nComp() == 1);
  CH_assert(a_dt >= 0.0);

  DataOps::setValue(a_numPhysPhotonsTotal, 0.0);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const RealVect           dx    = m_amr->getDx()[lvl];
    const RealVect           lo    = m_amr->getProbLo();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box            cellBox    = dbl[din];
      const EBISBox&       ebisbox    = ebisl[din];
      const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_realm)[lvl])[din];

      const EBCellFAB& source    = (*a_source[lvl])[din];
      const FArrayBox& sourceReg = source.getFArrayBox();

      EBCellFAB& numPhysPhotonsTotal    = (*a_numPhysPhotonsTotal[lvl])[din];
      FArrayBox& numPhysPhotonsTotalReg = numPhysPhotonsTotal.getFArrayBox();

      EBCellFAB& numPhysPhotonsPacket    = (*a_numPhysPhotonsPacket[lvl])[din];
      FArrayBox& numPhysPhotonsPacketReg = numPhysPhotonsPacket.getFArrayBox();

      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisbox.isRegular(iv) && validCells(iv)) {

          const size_t numPhysPhotons = this->drawPhotons(sourceReg(iv, 0), Measure::cellVolume(iv, dx, lo), a_dt);
          const size_t packetSize     = numPhysPhotons / m_numSamplingPackets;
          const size_t remainder      = numPhysPhotons % m_numSamplingPackets;

          numPhysPhotonsTotalReg(iv, 0) = Real(numPhysPhotons);

          for (int i = 0; i < m_numSamplingPackets; i++) {
            numPhysPhotonsPacketReg(iv, i) = Real(packetSize);
          }
          numPhysPhotonsPacketReg(iv, 0) += Real(remainder);
        }
      };

      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect iv = vof.gridIndex();

        if (ebisbox.isIrregular(iv) && validCells(iv)) {
          const size_t numPhysPhotons = this->drawPhotons(source(vof, 0), Measure::cellVolume(iv, dx, lo), a_dt);
          const size_t packetSize     = numPhysPhotons / m_numSamplingPackets;
          const size_t remainder      = numPhysPhotons % m_numSamplingPackets;

          numPhysPhotonsTotal(vof, 0) = Real(numPhysPhotons);

          for (int i = 0; i < m_numSamplingPackets; i++) {
            numPhysPhotonsPacket(vof, i) = Real(packetSize);
          }
          numPhysPhotonsPacket(vof, 0) += Real(remainder);
        }
      };

      VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Not vectorizable: per-cell RNG photon draw (drawPhotons -> Random) + integer div/mod. Multi-cut
      // N/A: regular kernel guards isRegular; cut cells go to the vofit kernel with the per-vof source.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

size_t
McPhoto::drawPhotons(const Real a_source, const Real a_volume, const Real a_dt) const noexcept
{
  if (m_verbosity > 5) {
    pout() << m_name + "::drawPhotons" << endl;
  }

  size_t numPhysicalPhotons = 0;

  // Check if we need any type of source term normalization
  Real factor;
  if (m_sourceType == SourceType::Number) {
    factor = 1.0;
  }
  else if (m_sourceType == SourceType::PerVol) {
    factor = a_volume;
  }
  else if (m_sourceType == SourceType::PerVolSecond) {
    factor = a_volume * a_dt;
  }
  else if (m_sourceType == SourceType::PerSecond) {
    factor = a_dt;
  }
  else {
    MayDay::Error("McPhoto::drawPhotons -- logic bust");
  }

  // Draw a number of Photons with the desired algorithm
  if (m_photoGenerationMethod == PhotonGeneration::Stochastic) {
    const Real mean    = a_source * factor;
    numPhysicalPhotons = Random::getPoisson<size_t>(mean);
  }
  else if (m_photoGenerationMethod == PhotonGeneration::Deterministic) {
    numPhysicalPhotons = static_cast<size_t>(round(a_source * factor));
  }
  else {
    MayDay::Error("mc::drawPhotons - unknown generation requested. Aborting...");
  }

  return numPhysicalPhotons;
}

void
McPhoto::generateComputationalPhotons(ParticleContainer<Photon>& a_photons,
                                      const EBAMRCellData&       a_numPhysPhotons,
                                      const size_t               a_maxPhotonsPerCell) const noexcept
{
  CH_TIME("McPhoto::generateComputationalPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::generateComputationalPhotons" << endl;
  }

  CH_assert(a_numPhysPhotons[0]->nComp() == 1);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const RealVect           probLo = m_amr->getProbLo();
    const RealVect           dx     = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box      cellBox = dbl[din];
      const EBISBox& ebisbox = ebisl[din];

      const EBCellFAB&     numPhysPhotons    = (*a_numPhysPhotons[lvl])[din];
      const FArrayBox&     numPhysPhotonsReg = numPhysPhotons.getFArrayBox();
      const BaseFab<bool>& validCells        = (*m_amr->getValidCells(m_realm)[lvl])[din];

      ParticleSoA<Photon>& leaf = a_photons[lvl][din];

      // Regular cells. Note that we make superphotons if we have to. Also, only draw photons in valid cells,
      // grids that are covered by finer grids don't draw photons.
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisbox.isRegular(iv) && validCells(iv, 0)) {

          const auto num = static_cast<size_t>(numPhysPhotonsReg(iv, 0));

          if (num > 0) {
            const std::vector<size_t> photonWeights = ParticleManagement::partitionParticleWeights(num,
                                                                                                   a_maxPhotonsPerCell);

            const RealVect lo = probLo + RealVect(iv) * dx;
            const RealVect hi = lo + dx;

            for (unsigned long photonWeight : photonWeights) {

              // Determine starting position within cell, propagation direction, absorption
              // length, and weight.
              const RealVect pos    = Random::randomPositionInVolume(lo, hi);
              const Photon   photon = isotropicPhoton([&]() {
                return m_rtSpecies->getAbsorptionCoefficient(pos);
              });
              const Real     weight = (Real)photonWeight;

              leaf.append(pos, weight, photon);
            }
          }
        }
      };

      // Irregular kernel. Same as the above really.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect iv = vof.gridIndex();

        if (validCells(iv, 0)) {

          const auto num = static_cast<size_t>(numPhysPhotons(vof, 0));

          if (num > 0) {
            const std::vector<size_t> photonWeights = ParticleManagement::partitionParticleWeights(num,
                                                                                                   a_maxPhotonsPerCell);

            // These are needed when drawing photon starting positions within cut-cells -- we compute the
            // minimum bounding box when we draw the position within the valid region of the cut-cell.
            const Real     volFrac       = ebisbox.volFrac(vof);
            const RealVect cellPos       = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
            const RealVect bndryCentroid = ebisbox.bndryCentroid(vof);
            const RealVect bndryNormal   = ebisbox.normal(vof);

            RealVect lo = -0.5 * RealVect::Unit;
            RealVect hi = 0.5 * RealVect::Unit;
            if (volFrac < 1.0) {
              DataOps::computeMinValidBox(lo, hi, bndryNormal, bndryCentroid, dx);
            }

            for (unsigned long photonWeight : photonWeights) {

              // Determine starting position within cell, propagation direction, absorption
              // length, and weight.
              const RealVect pos    = Random::randomPosition(cellPos, lo, hi, bndryCentroid, bndryNormal, dx, volFrac);
              const Photon   photon = isotropicPhoton([&]() {
                return m_rtSpecies->getAbsorptionCoefficient(pos);
              });
              const Real     weight = (Real)photonWeight;

              leaf.append(pos, weight, photon);
            }
          }
        }
      };

      // Run the kernels.
      VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Not vectorizable: per-cell variable-length photon generation (partitionParticleWeights alloc, RNG
      // position/direction, getAbsorptionCoefficient std::function, List append). Multi-cut N/A: regular
      // kernel guards isRegular; cut cells go to the vofit kernel (EB-clipped sampling via computeMinValidBox).
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
McPhoto::dirtySamplePhotons(ParticleContainer<NoPayload>& a_photons,
                            EBAMRCellData&                a_phi,
                            const EBAMRCellData&          a_numPhysicalPhotons,
                            const size_t                  a_maxPhotonsPerCell) const noexcept
{
  CH_TIME("McPhoto::dirtySamplePhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::dirtySamplePhotons" << endl;
  }

  a_photons.clearParticles();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const RealVect           probLo = m_amr->getProbLo();
    const RealVect           dx     = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box      cellBox = dbl[din];
      const EBISBox& ebisbox = ebisl[din];

      const EBCellFAB&     numPhysPhotons    = (*a_numPhysicalPhotons[lvl])[din];
      const FArrayBox&     numPhysPhotonsReg = numPhysPhotons.getFArrayBox();
      const BaseFab<bool>& validCells        = (*m_amr->getValidCells(m_realm)[lvl])[din];

      ParticleSoA<NoPayload>& photons = a_photons[lvl][din];

      // Regular cells. Note that we make superphotons if we have to. Also, only draw photons in valid cells,
      // grids that are covered by finer grids don't draw photons.
      auto regularKernel = [&](const IntVect& iv) -> void {
        if (ebisbox.isRegular(iv) && validCells(iv, 0)) {

          const auto num = static_cast<size_t>(numPhysPhotonsReg(iv, 0));

          if (num > 0) {
            const std::vector<size_t> photonWeights = ParticleManagement::partitionParticleWeights(num,
                                                                                                   a_maxPhotonsPerCell);

            const RealVect lo = probLo + RealVect(iv) * dx;
            const RealVect hi = lo + dx;

            for (unsigned long photonWeight : photonWeights) {

              // Determine starting position within cell, propagation direction, absorption
              // length, and weight.
              const RealVect pos = Random::randomPositionInVolume(lo, hi);
#ifdef CD_RZ
              const std::array<Real, 3> direction = Random::getDirection3D();
#else
              const RealVect direction = Random::getDirection();
#endif
              const Real kappa          = m_rtSpecies->getAbsorptionCoefficient(pos);
              const Real travelDistance = ChomboDischarge::McPhoto::randomExponential(kappa);
#ifdef CD_RZ
              const RealVect finalPos = ParticleOps::axisymmetricFlight(pos, direction, travelDistance);
#else
              const RealVect finalPos = pos + travelDistance * direction;
#endif

              photons.append(finalPos, (Real)photonWeight);
            }
          }
        }
      };

      // Irregular kernel. Same as the above really.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const IntVect iv = vof.gridIndex();

        if (validCells(iv, 0)) {

          const auto num = static_cast<size_t>(numPhysPhotons(vof, 0));

          if (num > 0) {
            const std::vector<size_t> photonWeights = ParticleManagement::partitionParticleWeights(num,
                                                                                                   a_maxPhotonsPerCell);

            // These are needed when drawing photon starting positions within cut-cells -- we compute the
            // minimum bounding box when we draw the position within the valid region of the cut-cell.
            const Real     volFrac       = ebisbox.volFrac(vof);
            const RealVect cellPos       = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
            const RealVect bndryCentroid = ebisbox.bndryCentroid(vof);
            const RealVect bndryNormal   = ebisbox.normal(vof);

            RealVect lo = -0.5 * RealVect::Unit;
            RealVect hi = 0.5 * RealVect::Unit;
            if (volFrac < 1.0) {
              DataOps::computeMinValidBox(lo, hi, bndryNormal, bndryCentroid, dx);
            }

            for (unsigned long photonWeight : photonWeights) {

              // Determine starting position within cell, propagation direction, absorption
              // length, and weight.
              const RealVect pos = Random::randomPosition(cellPos, lo, hi, bndryCentroid, bndryNormal, dx, volFrac);
#ifdef CD_RZ
              const std::array<Real, 3> direction = Random::getDirection3D();
#else
              const RealVect direction = Random::getDirection();
#endif
              const Real weight         = (Real)photonWeight;
              const Real kappa          = m_rtSpecies->getAbsorptionCoefficient(pos);
              const Real travelDistance = ChomboDischarge::McPhoto::randomExponential(kappa);
#ifdef CD_RZ
              const RealVect finalPos = ParticleOps::axisymmetricFlight(pos, direction, travelDistance);
#else
              const RealVect finalPos = pos + travelDistance * direction;
#endif

              photons.append(finalPos, weight);
            }
          }
        }
      };

      // Run the kernels.
      VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Not vectorizable: per-cell variable-length photon draw+absorb (partitionParticleWeights alloc, RNG
      // position/direction, getAbsorptionCoefficient std::function, randomExponential, List append).
      // Multi-cut N/A: regular kernel guards isRegular; cut cells go to the vofit kernel (EB-clipped sampling).
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  a_photons.remap();

  // Deposit photons on the mesh. I'm putting in a custom deposition method in case the user wants NGP deposition, which
  // will be faster than the one supplied through AmrMesh.
  if (m_deposition == DepositionType::NGP) {
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const ProblemDomain&     domain = m_amr->getDomains()[lvl];
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
      const DataIterator&      dit    = dbl.dataIterator();
      const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box      cellBox = dbl[din];
        const EBISBox& ebisbox = ebisl[din];

        EBParticleMesh particleMesh(domain, cellBox, ebisbox, dx, probLo);

        EBCellFAB&                    output  = (*a_phi[lvl])[din];
        const ParticleSoA<NoPayload>& photons = a_photons[lvl][din];

        particleMesh.depositWeight(output, photons, DepositionType::NGP, 1.0, true);
      }
    }
  }
  else {
    m_amr
      ->depositWeight(a_phi, m_realm, m_phase, a_photons, m_deposition, m_coarseFineDeposition, m_irregularDeposition);
    this->depositHybridDivergence(a_phi);
  }

  a_photons.clearParticles();
}

void
McPhoto::depositPhotons()
{
  CH_TIME("McPhoto::depositPhotons()");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositPhotons()" << endl;
  }

  this->depositPhotons(m_phi, m_photons, m_deposition);
}

void
McPhoto::depositPhotons(EBAMRCellData&             a_phi,
                        ParticleContainer<Photon>& a_photons,
                        const DepositionType&      a_deposition) const noexcept
{
  CH_TIME("McPhoto::depositPhotons(ParticleContainer)");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositPhotons(ParticleContainer)" << endl;
  }

  CH_assert(a_phi[0]->nComp() == 1);

  // a_phi contains only weights, i.e. not divided by kappa.
  m_amr->depositWeight(a_phi, m_realm, m_phase, a_photons, a_deposition, m_coarseFineDeposition, m_irregularDeposition);

  // Blend with the non-conservative divergence, redistribute, average down, and interpolate ghosts.
  this->depositHybridDivergence(a_phi);
}

void
McPhoto::depositHybridDivergence(EBAMRCellData& a_phi) const noexcept
{
  CH_TIME("McPhoto::depositHybridDivergence");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositHybridDivergence" << endl;
  }

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<EBAMRIVData> depositionNC = m_amr->fetchScratch<EBAMRIVData>(m_realm, m_phase, m_nComp, ghost);
  Scratch<EBAMRIVData> massDiff     = m_amr->fetchScratch<EBAMRIVData>(m_realm, m_phase, m_nComp, ghost);

  // Compute depositionNC = sum(kappa*Wc)/sum(kappa)
  this->depositNonConservative(depositionNC, a_phi);

  // Compute hybrid deposition, including mass difference
  this->depositHybrid(a_phi, massDiff, depositionNC);

  // Redistribute
  if (m_irregularDeposition == IrregularDeposition::Redistribute ||
      m_irregularDeposition == IrregularDeposition::RedistributeBlended) {
    m_amr->redistributeMass(a_phi, massDiff, m_realm, m_phase);
  }

  // Average down and interpolate
  m_amr->conservativeAverage(a_phi, m_realm, m_phase);
  m_amr->interpGhost(a_phi, m_realm, m_phase);
}

void
McPhoto::depositNonConservative(EBAMRIVData& a_depositionNC, const EBAMRCellData& a_depositionKappaC) const noexcept
{
  CH_TIME("McPhoto::depositNonConservative");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositNonConservative" << endl;
  }

  if (m_irregularDeposition == IrregularDeposition::RedistributeBlended) {
    m_amr->nonConservativeDivergence(a_depositionNC, a_depositionKappaC, m_realm, m_phase);
  }
  else {
    DataOps::setValue(a_depositionNC, 0.0);
  }
}

void
McPhoto::depositHybrid(EBAMRCellData&     a_depositionH,
                       EBAMRIVData&       a_massDifference,
                       const EBAMRIVData& a_depositionNC) const noexcept
{
  CH_TIME("McPhoto::depositHybrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositHybrid" << endl;
  }

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB&             divH   = (*a_depositionH[lvl])[din]; // On input, this contains kappa*depositionWeights
      BaseIVFAB<Real>&       deltaM = (*a_massDifference[lvl])[din];
      const BaseIVFAB<Real>& divNC  = (*a_depositionNC[lvl])[din];

      const EBISBox& ebisbox = ebisl[din];

      // Iteration space for kernel.
      VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Kernel
      auto kernel = [&](const VolIndex& vof) -> void {
        const Real kappa = ebisbox.volFrac(vof);
        const Real dc    = divH(vof, m_comp);
        const Real dnc   = divNC(vof, m_comp);

        // Note that if dc - kappa*dnc can be negative, i.e. we may end up STEALING mass
        // from other cells. This is why there is a RedistributeBlended selector which always
        // gives positive definite results.
        divH(vof, m_comp)   = dc + (1 - kappa) * dnc;           // On output, contains hybrid divergence
        deltaM(vof, m_comp) = (1 - kappa) * (dc - kappa * dnc); // Remember, dc already scaled by kappa.
      };

      BoxLoops::loop(vofit, kernel);
    }
  }
}

void
McPhoto::depositPhotonsNGP(LevelData<EBCellFAB>&            a_output,
                           const ParticleContainer<Photon>& a_photons,
                           const int                        a_level) const noexcept
{
  CH_TIME("McPhoto::depositPhotonsNGP");
  if (m_verbosity > 5) {
    pout() << m_name + "::depositPhotonsNGP" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  const ProblemDomain&     domain = m_amr->getDomains()[a_level];
  const DisjointBoxLayout& dbl    = m_amr->getGrids(a_photons.getRealm())[a_level];
  const DataIterator&      dit    = dbl.dataIterator();
  const EBISLayout&        ebisl  = m_amr->getEBISLayout(a_photons.getRealm(), m_phase)[a_level];
  const RealVect           dx     = m_amr->getDx()[a_level];
  const RealVect           probLo = m_amr->getProbLo();

  CH_assert(a_output.disjointBoxLayout() == dbl);

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box      cellBox = dbl[din];
    const EBISBox& ebisbox = ebisl[din];

    EBParticleMesh particleMesh(domain, cellBox, ebisbox, dx, probLo);

    EBCellFAB&                 output = a_output[din];
    const ParticleSoA<Photon>& leaf   = a_photons[a_level][din];

    output.setVal(0.0);

    particleMesh.depositWeight(output, leaf, DepositionType::NGP, 1.0, true);
  }

  a_output.exchange();
}

void
McPhoto::advancePhotonsInstantaneous(ParticleContainer<Photon>& a_bulkPhotons,
                                     ParticleContainer<Photon>& a_ebPhotons,
                                     ParticleContainer<Photon>& a_domainPhotons,
                                     ParticleContainer<Photon>& a_photons)
{
  CH_TIMERS("McPhoto::advancePhotonsInstantaneous");
  CH_TIMER("McPhoto::advancePhotonsInstantaneous::amr_loop", t1);
  CH_TIMER("McPhoto::advancePhotonsInstantaneous::remap", t2);
  if (m_verbosity > 5) {
    pout() << m_name + "::advancePhotonsInstantaneous" << endl;
  }

  // TLDR: This routine iterates over the levels and boxes and does the following
  //
  //       Forall photons in a_photons: {
  //          1. Draw random absorption position
  //          2. Determine if path intersected boundary, either EB or domain
  //          3. Move the photon to appropriate data holder:
  //                 Path crossed EB   => a_ebPhotons
  //                 Path cross domain => a_domainPhotons
  //                 Absorbed in bulk  => a_bulkPhotons
  //       }
  //
  //       Remap a_bulkPhotons, a_ebPhotons, a_domainPhotons

  CH_START(t1);
  // Low and high corners
  const RealVect probLo = m_amr->getProbLo();
  const RealVect probHi = m_amr->getProbHi();

  // Safety factor -- weird thing but if particles lie EXACTLY on the high side of the domain boundary they map to the
  // outside of the computational domain (for exactly the same reason that a photon on the interface between two cells
  // map to the "upper one"). Adding a negligible safety factor to prevent that from happening.
  constexpr Real SAFETY = 1.E-6;

  // This is the implicit function used for intersection tests
  const RefCountedPtr<BaseIF>& impFunc = m_computationalGeometry->getImplicitFunction(m_phase);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      ParticleSoA<Photon>& bulkPhotons = a_bulkPhotons[lvl][din];
      ParticleSoA<Photon>& ebPhotons   = a_ebPhotons[lvl][din];
      ParticleSoA<Photon>& domPhotons  = a_domainPhotons[lvl][din];
      ParticleSoA<Photon>& allPhotons  = a_photons[lvl][din];

      // Iterate over the Photons that will be moved.
      for (std::size_t i = 0; i < allPhotons.size(); i++) {

        // Read this photon's state from the SoA columns.
        const RealVect oldPos   = allPhotons.position(i);
        const Real     weight   = allPhotons.weight(i);
        const Real     kappa    = allPhotons.template get<&Photon::kappa>(i);
        const RealVect velocity = RealVect(D_DECL(allPhotons.template get<&Photon::v_x>(i),
                                                  allPhotons.template get<&Photon::v_y>(i),
                                                  allPhotons.template get<&Photon::v_z>(i)));

        // Draw a new random absorption position
        CH_assert(velocity.vectorLength() > 0.0);

#ifdef CD_RZ
        // The photon leaves its ring in three dimensions, along a straight path that projects onto a curve in (r, z).
        // The domain and the EB are bodies of revolution, crossed where that path crosses them.
        const Real vTheta = allPhotons.template get<&Photon::v_t>(i);
        const Real speed  = std::sqrt(velocity[0] * velocity[0] + vTheta * vTheta + velocity[1] * velocity[1]);

        const std::array<Real, 3> direction3D = {velocity[0] / speed, vTheta / speed, velocity[1] / speed};
        const Real                distance    = ChomboDischarge::McPhoto::randomExponential(kappa);
        const RealVect            newPos      = ParticleOps::axisymmetricFlight(oldPos, direction3D, distance);

        // The absorbed photon retains its kappa and velocity; only its position changes.
        const Photon payload{static_cast<ParticleReal>(kappa),
                             static_cast<ParticleReal>(velocity[0]),
                             static_cast<ParticleReal>(velocity[1]),
                             static_cast<ParticleReal>(vTheta)};
#else
        const RealVect direction = velocity / (velocity.vectorLength());
        const RealVect newPos    = oldPos + direction * ChomboDischarge::McPhoto::randomExponential(kappa);

        // The absorbed photon retains its kappa and velocity; only its position changes.
        const Photon payload{static_cast<ParticleReal>(kappa),
                             D_DECL(static_cast<ParticleReal>(velocity[0]),
                                    static_cast<ParticleReal>(velocity[1]),
                                    static_cast<ParticleReal>(velocity[2]))};
#endif

        // Check if we should check of different types of boundary intersections. These are cheap initial tests that
        // allow us to skip intersection tests for some photons.
        bool checkEB  = false;
        bool checkDom = false;

        if (!impFunc.isNull() && !m_transparentEB) {
          checkEB = true;
        }
        for (int dir = 0; dir < SpaceDim; dir++) {
          if (newPos[dir] < probLo[dir] || newPos[dir] > probHi[dir]) {
            checkDom = true;
          }
        }

#ifdef CD_RZ
        // a hollow domain is not convex, and a path can leave it through the hole and come back
        if (probLo[0] > 0.0) {
          checkDom = true;
        }
#endif

        if (!checkEB && !checkDom) {
          bulkPhotons.append(newPos, weight, payload);
        }
        else {
          // Must do an intersection test (with either EB or domain). These tests work such that we parametrize the
          // photon path as
          //
          // x(s) = x0 + s*(x1-x0), s = [0,1]
          //
          // where x0 is the starting position (oldPos) and x1 is the new position (newPos).
          //
          // We determine s for the domain boundaries and EBs. If the photon path cross both, smallest s takes
          // precedence.

          Real sDom = std::numeric_limits<Real>::max();
          Real sEB  = std::numeric_limits<Real>::max();

          bool contactDomain = false;
          bool contactEB     = false;

          // Do intersection tests. These return true/false if the path crossed an object. If it returned true, the
          // s-parameter will have been defined as well.
#ifdef CD_RZ
          if (checkDom) {
            contactDomain = ParticleOps::axisymmetricDomainIntersection(oldPos,
                                                                        direction3D,
                                                                        distance,
                                                                        probLo,
                                                                        probHi,
                                                                        sDom);
          }

          if (checkEB) {
            switch (m_intersectionEB) {
            case IntersectionEB::Raycast: {
              contactEB = ParticleOps::axisymmetricEBIntersectionRaycast(impFunc,
                                                                         oldPos,
                                                                         direction3D,
                                                                         distance,
                                                                         1.E-3 * dx[dx.minDir(false)],
                                                                         sEB);

              break;
            }
            case IntersectionEB::Bisection: {
              contactEB = ParticleOps::axisymmetricEBIntersectionBisect(impFunc,
                                                                        oldPos,
                                                                        direction3D,
                                                                        distance,
                                                                        m_bisectStep * dx[dx.minDir(false)],
                                                                        sEB);

              break;
            }
            default: {
              MayDay::Error("McPhoto::advancePhotonsInstantaneous -- logic bust in eb intersection");

              break;
            }
            }
          }

          // the photon is absorbed where its three-dimensional path first crosses a boundary
          if (!contactEB && !contactDomain) {
            bulkPhotons.append(newPos, weight, payload);
          }
          else if (sEB < sDom) {
            ebPhotons.append(ParticleOps::axisymmetricFlight(oldPos, direction3D, sEB * distance), weight, payload);
          }
          else {
            domPhotons.append(
              ParticleOps::axisymmetricFlight(oldPos, direction3D, std::max((Real)0.0, sDom - SAFETY) * distance),
              weight,
              payload);
          }
#else
          if (checkDom) {
            contactDomain = ParticleOps::domainIntersection(oldPos, newPos, probLo, probHi, sDom);
          }

          if (checkEB) {
            switch (m_intersectionEB) {
            case IntersectionEB::Raycast: {
              contactEB = ParticleOps::ebIntersectionRaycast(impFunc,
                                                             oldPos,
                                                             newPos,
                                                             1.E-3 * dx[dx.minDir(false)],
                                                             sEB);

              break;
            }
            case IntersectionEB::Bisection: {
              contactEB = ParticleOps::ebIntersectionBisect(impFunc,
                                                            oldPos,
                                                            newPos,
                                                            m_bisectStep * dx[dx.minDir(false)],
                                                            sEB);

              break;
            }
            default: {
              MayDay::Error("McPhoto::advancePhotonsInstantenous -- logic bust in eb intersection");

              break;
            }
            }
          }

          // Move the photon to the appropriate data holder
          if (!contactEB && !contactDomain) {
            bulkPhotons.append(newPos, weight, payload);
          }
          else {
            const RealVect path = newPos - oldPos;

            if (sEB < sDom) {
              ebPhotons.append(oldPos + sEB * path, weight, payload);
            }
            else {
              domPhotons.append(oldPos + std::max((Real)0.0, sDom - SAFETY) * path, weight, payload);
            }
          }
#endif
        }
      }

      // Everything will have been absorbed into the bulk/EB/domain holders, so just clear out the starting photons.
      allPhotons.clear();
    }
  }
  CH_STOP(t1);

  // Need to remap because photons may/will have moved off the processor.
  CH_START(t2);
  a_bulkPhotons.remap();
  a_ebPhotons.remap();
  a_domainPhotons.remap();
  CH_STOP(t2);
}

void
McPhoto::advancePhotonsTransient(ParticleContainer<Photon>& a_bulkPhotons,
                                 ParticleContainer<Photon>& a_ebPhotons,
                                 ParticleContainer<Photon>& a_domainPhotons,
                                 ParticleContainer<Photon>& a_photons,
                                 const Real                 a_dt)
{
  CH_TIME("McPhoto::advancePhotonsTransient");
  if (m_verbosity > 5) {
    pout() << m_name + "::advancePhotonsTransient" << endl;
  }

  // TLDR: This routine iterates over the levels and boxes and does the following
  //
  //       Forall photons in a_photons: {
  //          1. Check new photon position
  //          2. Check if the photon was absorbed on the interval
  //          3. Check if path intersects boundary, either EB or domain
  //          4. Move the photon to appropriate data holder:
  //                 Path crossed EB   => a_ebPhotons
  //                 Path cross domain => a_domainPhotons
  //                 Absorbed in bulk  => a_bulkPhotons
  //       }
  //
  //       Remap a_bulkPhotons, a_ebPhotons, a_domainPhotons, a_photons

  // Low and high corners
  const RealVect probLo = m_amr->getProbLo();
  const RealVect probHi = m_amr->getProbHi();

  // Safety factor -- weird thing but if particles lie EXACTLY on the high side of the domain boundary they map to the
  // outside of the computational domain (for exactly the same reason that a photon on the interface between two cells
  // map to the "upper one"). Adding a negligible safety factor to prevent that from happening.
  constexpr Real SAFETY = 1.E-8;

  // This is the implicit function used for intersection tests
  const RefCountedPtr<BaseIF>& impFunc = m_computationalGeometry->getImplicitFunction(m_phase);

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = m_amr->getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      ParticleSoA<Photon>& bulkPhotons = a_bulkPhotons[lvl][din];
      ParticleSoA<Photon>& ebPhotons   = a_ebPhotons[lvl][din];
      ParticleSoA<Photon>& domPhotons  = a_domainPhotons[lvl][din];
      ParticleSoA<Photon>& allPhotons  = a_photons[lvl][din];

      // Iterate over the photons that will be moved. Absorbed photons are removed via swap-and-pop (do not
      // advance the index in that case); surviving photons have their position updated in place.
      std::size_t i = 0;
      while (i < allPhotons.size()) {

        // Read this photon's state from the SoA columns.
        const RealVect oldPos = allPhotons.position(i);
        const Real     weight = allPhotons.weight(i);
        const Real     kappa  = allPhotons.template get<&Photon::kappa>(i);
        const RealVect v      = RealVect(D_DECL(allPhotons.template get<&Photon::v_x>(i),
                                           allPhotons.template get<&Photon::v_y>(i),
                                           allPhotons.template get<&Photon::v_z>(i)));

#ifdef CD_RZ
        // The photon flies in a straight line in three dimensions, starting at (r, 0, z) with the velocity
        // (v_r, v_theta, v_z). Its path projects onto a curve in (r, z).
        const Real vTheta = allPhotons.template get<&Photon::v_t>(i);

        const std::array<Real, 3> velocity3D = {v[0], vTheta, v[1]};

        const Real speed = std::sqrt(v[0] * v[0] + vTheta * vTheta + v[1] * v[1]);

        CH_assert(speed > 0.0);

        const std::array<Real, 3> direction3D = {v[0] / speed, vTheta / speed, v[1] / speed};

        const Real     pathLen = speed * a_dt;
        const RealVect newPos  = ParticleOps::axisymmetricFlight(oldPos, direction3D, pathLen);

        // The position at the fraction s of the path.
        auto positionAt = [&](const Real s) -> RealVect {
          return ParticleOps::axisymmetricFlight(oldPos, direction3D, s * pathLen);
        };

        // The absorbed photon retains its kappa and velocity; only its position changes.
        const Photon payload{static_cast<ParticleReal>(kappa),
                             static_cast<ParticleReal>(v[0]),
                             static_cast<ParticleReal>(v[1]),
                             static_cast<ParticleReal>(vTheta)};
#else
        // Move the Photon
        const RealVect newPos  = oldPos + v * a_dt;
        const RealVect path    = newPos - oldPos;
        const Real     pathLen = path.vectorLength();

        // The position at the fraction s of the path.
        auto positionAt = [&](const Real s) -> RealVect {
          return oldPos + s * path;
        };

        // The absorbed photon retains its kappa and velocity; only its position changes.
        const Photon payload{
          static_cast<ParticleReal>(kappa),
          D_DECL(static_cast<ParticleReal>(v[0]), static_cast<ParticleReal>(v[1]), static_cast<ParticleReal>(v[2]))};
#endif

        // Check if we should check of different types of boundary intersections. These are checp initial tests that
        // allow us to skip more expensive intersection tests for some Photons.
        bool checkEB  = false;
        bool checkDom = false;

        if (!impFunc.isNull()) {
          checkEB = true;
        }
        for (int dir = 0; dir < SpaceDim; dir++) {
          if (newPos[dir] <= probLo[dir] || newPos[dir] >= probHi[dir]) {
            checkDom = true;
          }
        }

#ifdef CD_RZ
        // a hollow domain is not convex, and a path can leave it through the hole and come back
        if (probLo[0] > 0.0) {
          checkDom = true;
        }
#endif

        // Return flags for particle intersection tests.
        bool absorbedBulk   = false;
        bool absorbedEB     = false;
        bool absorbedDomain = false;

        // Below, we do an intersection test (with either EB or domain). These tests work such that we parametrize the
        // photon path as
        //
        // x(s) = x0 + s*(x1-x0), s = [0,1]
        //
        // where x0 is the starting position (oldPos) and x1 is the new position (newPos).
        //
        // We determine s for the domain boundaries and EBs. If the photon path cross both, smallest s takes precedence.

        // The s-parameters for various absorption scenarios.
        Real sBulk   = std::numeric_limits<Real>::max();
        Real sEB     = std::numeric_limits<Real>::max();
        Real sDomain = std::numeric_limits<Real>::max();

        // Check absorption in the bulk. We draw a propagation distance, if the photon propagates longer
        // than this distance the photon is absorbed.
        const Real travelLen = ChomboDischarge::McPhoto::randomExponential(kappa);
        if (travelLen < pathLen) {
          absorbedBulk = true;
          sBulk        = travelLen / pathLen;
        }

        // Check absorption on EBs and domain
#ifdef CD_RZ
        if (checkDom) {
          absorbedDomain = ParticleOps::axisymmetricDomainIntersection(oldPos,
                                                                       direction3D,
                                                                       pathLen,
                                                                       probLo,
                                                                       probHi,
                                                                       sDomain);
          sDomain        = (absorbedDomain) ? std::max((Real)0.0, sDomain - SAFETY) : sDomain;
        }

        if (checkEB) {
          switch (m_intersectionEB) {
          case IntersectionEB::Raycast: {
            absorbedEB = ParticleOps::axisymmetricEBIntersectionRaycast(impFunc,
                                                                        oldPos,
                                                                        direction3D,
                                                                        pathLen,
                                                                        1.E-3 * dx[dx.minDir(false)],
                                                                        sEB);

            break;
          }
          case IntersectionEB::Bisection: {
            absorbedEB = ParticleOps::axisymmetricEBIntersectionBisect(impFunc,
                                                                       oldPos,
                                                                       direction3D,
                                                                       pathLen,
                                                                       m_bisectStep * dx[dx.minDir(false)],
                                                                       sEB);

            break;
          }
          default: {
            MayDay::Error("McPhoto::advancePhotonsTransient -- logic bust in eb intersection");

            break;
          }
          }
        }
#else
        if (checkDom) {
          absorbedDomain = ParticleOps::domainIntersection(oldPos, newPos, probLo, probHi, sDomain);
          sDomain        = (absorbedDomain) ? std::max((Real)0.0, sDomain - SAFETY) : sDomain;
        }

        if (checkEB) {
          switch (m_intersectionEB) {
          case IntersectionEB::Raycast: {
            absorbedEB = ParticleOps::ebIntersectionRaycast(impFunc, oldPos, newPos, 1.E-3 * dx[dx.minDir(false)], sEB);

            break;
          }
          case IntersectionEB::Bisection: {
            absorbedEB = ParticleOps::ebIntersectionBisect(impFunc,
                                                           oldPos,
                                                           newPos,
                                                           m_bisectStep * dx[dx.minDir(false)],
                                                           sEB);

            break;
          }
          default: {
            MayDay::Error("McPhoto::advancePhotonsTransient -- logic bust in eb intersection");

            break;
          }
          }
        }
#endif

        // True if the photon was absorbed (on anything) and false otherwise.
        const bool absorb = absorbedBulk || absorbedEB || absorbedDomain;

        if (!absorb) {
          // Photon survives -- update its position in place and advance to the next one.
          allPhotons.setPosition(i, newPos);

#ifdef CD_RZ
          // The photon is placed at azimuth zero again, so its velocity is resolved along the new radial and
          // azimuthal directions.
          const std::array<Real, 3> newVelocity = ParticleOps::axisymmetricFlightVelocity(oldPos, velocity3D, a_dt);

          allPhotons.template get<&Photon::v_x>(i) = static_cast<ParticleReal>(newVelocity[0]);
          allPhotons.template get<&Photon::v_y>(i) = static_cast<ParticleReal>(newVelocity[2]);
          allPhotons.template get<&Photon::v_t>(i) = static_cast<ParticleReal>(newVelocity[1]);
#endif

          i++;
        }
        else { // Determine scenarios -- if the photon was absorbed the smallest s-parameter takes precedence.
          const Real     s         = std::min(sBulk, std::min(sEB, sDomain));
          const RealVect absorbPos = positionAt(s);

          // Now check where it was actually absorbed and move it there.
          if (absorbedBulk && sBulk < std::min(sEB, sDomain)) {
            bulkPhotons.append(absorbPos, weight, payload);
          }
          else if (absorbedEB && sEB < std::min(sBulk, sDomain)) {
            ebPhotons.append(absorbPos, weight, payload);
          }
          else if (absorbedDomain && sDomain < std::min(sBulk, sEB)) {
            domPhotons.append(absorbPos, weight, payload);
          }
          else {
            MayDay::Error("McPhoto::advancePhotonsTransient - logic bust");
          }

          // Remove the absorbed photon via swap-and-pop (do not advance the index).
          allPhotons.remove(i);
        }
      }
    }
  }

  // Photons will have moved off the MPI ranks so we need to remap.
  a_bulkPhotons.remap();
  a_ebPhotons.remap();
  a_domainPhotons.remap();
  a_photons.remap();
}

void
McPhoto::remap()
{
  CH_TIME("McPhoto::remap()");
  if (m_verbosity > 5) {
    pout() << m_name + "::remap()" << endl;
  }

  this->remap(m_photons);
}

void
McPhoto::remap(ParticleContainer<Photon>& a_photons)
{
  CH_TIME("McPhoto::remap(ParticleContainer<Photon>)");
  if (m_verbosity > 5) {
    pout() << m_name + "::remap(ParticleContainer<Photon>)" << endl;
  }

  a_photons.remap();
}

int
McPhoto::countPhotons(const ParticleContainer<Photon>& a_photons) const
{
  CH_TIME("McPhoto::countPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::countPhotons" << endl;
  }

  return static_cast<int>(a_photons.getNumberOfValidParticlesLocal());
}

ParticleContainer<Photon>&
McPhoto::getPhotons()
{
  CH_TIME("McPhoto::getPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPhotons" << endl;
  }

  return m_photons;
}

ParticleContainer<Photon>&
McPhoto::getBulkPhotons()
{
  CH_TIME("McPhoto::getBulkPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::getBulkPhotons" << endl;
  }

  return m_bulkPhotons;
}

ParticleContainer<Photon>&
McPhoto::getEbPhotons()
{
  CH_TIME("McPhoto::getEbPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::getEbPhotons" << endl;
  }

  return m_ebPhotons;
}

ParticleContainer<Photon>&
McPhoto::getDomainPhotons()
{
  CH_TIME("McPhoto::getDomainPhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::getDomainPhotons" << endl;
  }

  return m_domainPhotons;
}

ParticleContainer<Photon>&
McPhoto::getSourcePhotons()
{
  CH_TIME("McPhoto::getSourcePhotons");
  if (m_verbosity > 5) {
    pout() << m_name + "::getSourcePhotons" << endl;
  }

  return m_sourcePhotons;
}

int
McPhoto::getMaxPhotonsPerCell() const noexcept
{
  CH_TIME("McPhoto::getMaxPhotonsPerCell");
  if (m_verbosity > 5) {
    pout() << m_name + "::getMaxPhotonsPerCell" << endl;
  }

  return (int)m_maxPhotonsGeneratedPerCell;
}

int
McPhoto::getNumSamplingPackets() const noexcept
{
  CH_TIME("McPhoto::getNumSamplingPackets");
  if (m_verbosity > 5) {
    pout() << m_name + "::getNumSamplingPackets" << endl;
  }

  return m_numSamplingPackets;
}

void
McPhoto::computeLoads(Vector<long long>& a_loads, const DisjointBoxLayout& a_dbl, const int a_level) const noexcept
{
  CH_TIME("McPhoto::computeLoads");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeLoads" << endl;
  }

  a_loads.resize(a_dbl.size(), 0LL);

  const DataIterator& dit = a_dbl.dataIterator();

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_loads[din.intCode()] += static_cast<long long>(m_bulkPhotons[a_level][din].size());
  }
}

const Registry<McPhoto>&
McPhoto::registry()
{
  static const Registry<McPhoto> table = []() {
    Registry<McPhoto> ret("Monte Carlo photon solver");

    ret.add<McPhoto>();

    return ret;
  }();

  return table;
}

#include <CD_NamespaceFooter.H>
