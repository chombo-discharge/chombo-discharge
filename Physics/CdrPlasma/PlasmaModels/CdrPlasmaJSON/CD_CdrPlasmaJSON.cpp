/*
 * SPDX-FileCopyrightText: 2022-2026 SINTEF Energy Research
 * SPDX-FileCopyrightText: 2022-2026 NTNU
 * SPDX-FileCopyrightText: 2022-2026 Fanny Skirbekk
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaJSON.cpp
 * @brief  Implementation of CD_CdrPlasmaJSON.H
 * @author Robert Marskar, Fanny Skirbekk
 */

// Std includes
#include <iostream>
#include <fstream>
#include <memory>
#include <sstream>
#include <algorithm>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_CdrPlasmaJSON.H>
#include <CD_ParticleManagement.H>
#include <CD_DataParser.H>
#include <CD_Random.H>
#include <CD_Units.H>
#include <CD_Measure.H>
#include <CD_OperatorTable.H>
#include <CD_JsonChecks.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::CdrPlasma;

namespace {
/**
 * @brief Set entry a_index of a vector indexed by reaction or species, growing the vector if needed.
 * @details Reactions are numbered as they are parsed, so the number of reactions is not known in advance.
 * @param[in,out] a_vector Vector indexed by reaction or species index.
 * @param[in]     a_index  Reaction or species index.
 * @param[in]     a_value  Value to store. Must be convertible to T.
 */
template <typename T, typename U>
void
setIndexedEntry(std::vector<T>& a_vector, const int a_index, const U& a_value)
{
  CH_assert(a_index >= 0);

  if (a_index >= static_cast<int>(a_vector.size())) {
    a_vector.resize(a_index + 1);
  }

  a_vector[a_index] = a_value;
}
} // namespace

CdrPlasmaJSON::CdrPlasmaJSON()
{
  CH_TIME("CdrPlasmaJSON::CdrPlasmaJSON()");

  // Parse options and read JSON file.
  this->parseOptions();
  this->parseJSON();

  this->parseChemistry();
}

CdrPlasmaJSON::CdrPlasmaJSON(const json& a_chemistry)
{
  CH_TIME("CdrPlasmaJSON::CdrPlasmaJSON(json)");

  this->parseOptions();

  m_json = a_chemistry;

  this->parseChemistry();
}

void
CdrPlasmaJSON::parseChemistry()
{
  CH_TIME("CdrPlasmaJSON::parseChemistry()");

  checkKeys(m_json,
            {"gas",
             "plasma species",
             "photon species",
             "sigma",
             "alpha",
             "eta",
             "plasma reactions",
             "photo reactions",
             "electrode reactions",
             "dielectric reactions",
             "domain reactions"},
            "chemistry");

  // Parse initial data.
  this->initializeNeutralSpecies();
  this->initializePlasmaSpecies();
  this->initializePhotonSpecies();
  this->initializeSigma();

  // Do a sanity check of the species.
  this->sanityCheckSpecies();

  // Parse the Townsend ionization and attachment coefficients.
  this->parseAlpha();
  this->parseEta();

  // Parse CDR mobilities and diffusion coefficients.
  this->parseMobilities();
  this->parseDiffusion();
  this->parseTemperatures();

  // Parse plasma-reactions and photo-reactions
  this->parsePlasmaReactions();
  this->parsePhotoReactions();

  // Parse secondary emission on electrodes and dielectrics
  this->parseElectrodeReactions();
  this->parseDielectricReactions();
  this->parseDomainReactions();

  m_numCdrSpecies = static_cast<int>(m_cdrSpecies.size());
  m_numRtSpecies  = static_cast<int>(m_rtSpecies.size());

  this->initializeEvaluationFlags();
}

void
CdrPlasmaJSON::initializeEvaluationFlags() noexcept
{
  CH_TIME("CdrPlasmaJSON::initializeEvaluationFlags");

  m_transportNeedsEnergies  = false;
  m_reactionsNeedEnergies   = false;
  m_reactionsNeedMobilities = false;
  m_reactionsNeedDiffusion  = false;
  m_reactionsNeedAlpha      = false;
  m_reactionsNeedEta        = false;

  for (int i = 0; i < static_cast<int>(m_mobilityLookup.size()); i++) {
    const bool isMobile = (i < static_cast<int>(m_cdrSpecies.size())) && m_cdrSpecies[i]->isMobile();

    m_transportNeedsEnergies = m_transportNeedsEnergies ||
                               (isMobile && m_mobilityLookup[i] == LookupMethod::TableEnergy);
  }

  for (int i = 0; i < static_cast<int>(m_diffusionLookup.size()); i++) {
    const bool isDiffusive = (i < static_cast<int>(m_cdrSpecies.size())) && m_cdrSpecies[i]->isDiffusive();

    m_transportNeedsEnergies = m_transportNeedsEnergies ||
                               (isDiffusive && m_diffusionLookup[i] == LookupMethod::TableEnergy);
  }

  m_plasmaReactionDensityIndependent.assign(m_plasmaReactionLookup.size(), false);

  for (int reactionIndex = 0; reactionIndex < static_cast<int>(m_plasmaReactionLookup.size()); reactionIndex++) {
    const LookupMethod method = m_plasmaReactionLookup[reactionIndex];

    m_plasmaReactionDensityIndependent[reactionIndex] = (method == LookupMethod::Constant) ||
                                                        (method == LookupMethod::FunctionEN) ||
                                                        (method == LookupMethod::TableEN);

    switch (m_plasmaReactionLookup[reactionIndex]) {
    case LookupMethod::TableEnergy: {
      m_reactionsNeedEnergies = true;

      break;
    }
    case LookupMethod::FunctionT: {
      m_reactionsNeedEnergies = m_reactionsNeedEnergies || (m_plasmaReactionFunctionsT.at(reactionIndex).first >= 0);

      break;
    }
    case LookupMethod::FunctionTT: {
      const auto& tup = m_plasmaReactionFunctionsTT.at(reactionIndex);

      m_reactionsNeedEnergies = m_reactionsNeedEnergies || (std::get<0>(tup) >= 0) || (std::get<1>(tup) >= 0);

      break;
    }
    case LookupMethod::AlphaV: {
      m_reactionsNeedAlpha      = true;
      m_reactionsNeedMobilities = true;

      break;
    }
    case LookupMethod::EtaV: {
      m_reactionsNeedEta        = true;
      m_reactionsNeedMobilities = true;

      break;
    }
    default: {
      break;
    }
    }
  }

  for (const auto& soloviev : m_plasmaReactionSolovievCorrection) {
    if (soloviev.first) {
      m_reactionsNeedMobilities = true;
      m_reactionsNeedDiffusion  = true;
    }
  }

  // Energy solvers use the energies in the reactive energy losses, and the mobilities and diffusion coefficients in the
  // energy source term. Compute everything for them.
  if (!m_cdrTransportEnergyMap.empty()) {
    m_reactionsNeedEnergies   = true;
    m_reactionsNeedMobilities = true;
    m_reactionsNeedDiffusion  = true;
  }

  // Mobilities and diffusion coefficients that are looked up from the energy need the energies.
  if ((m_reactionsNeedMobilities || m_reactionsNeedDiffusion) && m_transportNeedsEnergies) {
    m_reactionsNeedEnergies = true;
  }
}

CdrPlasmaJSON::CdrPlasmaJSON(const int /*a_dummy*/)
{
  CH_TIME("CdrPlasmaJSON::CdrPlasmaJSON(int)");
}

CdrPlasmaJSON::~CdrPlasmaJSON()
{
  CH_TIME("CdrPlasmaJSON::~CdrPlasmaJSON()");
}

const Options&
CdrPlasmaJSON::options()
{
  static const Options
    table = Options("CdrPlasmaJSON", "Plasma model read from a chemistry specification")
              .add<bool>("verbose",
                         "Print the names of the setup and parsing functions of the plasma model to the pout files. "
                         "Debugging only")
              .defaultValue(false)
              .advanced()
              .add<bool>(
                "discrete_photons",
                "Poisson-sample the number of photons produced in each cell and step, and give that number to the "
                "radiative transfer solver. Use only with McPhoto and source_type 'number', photon_generation "
                "'deterministic'. With false, the source is a volumetric rate")
              .defaultValue(false)
              .add<bool>(
                "skip_reactions",
                "Set all reaction and photoionization source terms to zero, leaving pure transport. Debugging only")
              .defaultValue(false)
              .advanced()
              .add<std::string>(
                "integrator",
                "Integrator of the reaction ODEs over each time step: 'explicit_euler', 'explicit_midpoint' "
                "or 'explicit_trapezoidal' (second order), or 'explicit_rk4', with substeps of at most "
                "chemistry_dt. 'none' evaluates the reaction rates once at the start of the step")
              .choices({"none", "explicit_euler", "explicit_trapezoidal", "explicit_midpoint", "explicit_rk4"})
              .defaultValue(std::string("explicit_midpoint"))
              .runtime()
              .add<Real>(
                "chemistry_dt",
                "Largest substep of the reaction integrator. Each time step is split into equal substeps no longer "
                "than this. A large value such as 1e99 gives one substep per time step")
              .defaultValue(1.E99)
              .unit("s")
              .minimum(0.0)
              .runtime()
              .add<std::string>(
                "chemistry_file",
                "JSON file holding the chemistry, relative to the run directory. Used only when chemistry is "
                "not given")
              .optional()
              .object(
                "chemistry",
                "The chemistry: gas, species, transport data, reactions, photoionization and boundary reactions. It "
                "can also be given as a separate file with chemistry_file")
              .optional();

  return table;
}

void
CdrPlasmaJSON::parseOptions()
{
  CH_TIME("CdrPlasmaJSON::parseOptions");

  const Options&   options = CdrPlasmaJSON::options();
  const Case::Json block   = Case::active().block("stepper.physics", options, "CdrPlasmaJSON");

  m_verbose         = options.value<bool>(block, "verbose");
  m_discretePhotons = options.value<bool>(block, "discrete_photons");
  m_skipReactions   = options.value<bool>(block, "skip_reactions");

  this->parseIntegrator();
}

void
CdrPlasmaJSON::parseRuntimeOptions()
{
  CH_TIME("CdrPlasmaJSON::parseRuntimeOptions");

  this->parseIntegrator();
}

void
CdrPlasmaJSON::parseIntegrator()
{
  CH_TIME("CdrPlasmaJSON::parseIntegrator");

  const Options&   options = CdrPlasmaJSON::options();
  const Case::Json block   = Case::active().block("stepper.physics", options, "CdrPlasmaJSON");

  std::string str;

  str           = options.value<std::string>(block, "integrator");
  m_chemistryDt = options.value<Real>(block, "chemistry_dt");

  if (m_chemistryDt <= 0.0) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      "CdrPlasmaJSON::parseIntegrator -- chemistry_dt must be > 0");
  }

  if (str == "none") {
    m_reactionIntegrator = ReactionIntegrator::None;
  }
  else if (str == "explicit_euler") {
    m_reactionIntegrator = ReactionIntegrator::ExplicitEuler;
  }
  else if (str == "explicit_trapezoidal") {
    m_reactionIntegrator = ReactionIntegrator::ExplicitTrapezoidal;
  }
  else if (str == "explicit_midpoint") {
    m_reactionIntegrator = ReactionIntegrator::ExplicitMidpoint;
  }
  else if (str == "explicit_rk4") {
    m_reactionIntegrator = ReactionIntegrator::ExplicitRK4;
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{"CdrPlasmaJSON::parseIntegrator -- I do not know the integrator '"}.append(str).append("'"));
  }
}

void
CdrPlasmaJSON::parseJSON()
{
  CH_TIME("CdrPlasmaJSON::parseJSON()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseJSON()" << endl;
  }

  const Options&   options = CdrPlasmaJSON::options();
  const Case::Json block   = Case::active().block("stepper.physics", options, "CdrPlasmaJSON");

  m_jsonFile = options.value<std::string>(block, "chemistry_file");

  if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(m_jsonFile))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{"CdrPlasmaJSON::parseJSON -- file '"}.append(m_jsonFile).append("' does not exist"));
  }

  // Parse the JSON file
  std::ifstream f(m_jsonFile);
  m_json = json::parse(f, nullptr, true, true);
}

void
CdrPlasmaJSON::throwParserError(const std::string& a_error)
{
  pout() << a_error << endl;

  MayDay::Error(a_error.c_str());
}

void
CdrPlasmaJSON::checkSpeciesName(const std::string& a_name, const std::string& a_error)
{
  if (!(OperatorTable::isValidName(a_name))) {
    throwParserError(a_error + " -- species '" + a_name +
                     "' is not a valid name: use letters, digits and _, not starting with a digit, e.g. N2_plus for "
                     "N2+ and O2_minus for O2-");
  }
}

void
CdrPlasmaJSON::checkKeys(const json& a_object, const std::set<std::string>& a_allowed, const std::string& a_context)
{
  const std::vector<std::string> unknown = JsonChecks::unknownKeys(a_object, a_allowed, a_context);

  if (!(unknown.empty())) {
    std::string error = "CdrPlasmaJSON::checkKeys --";

    for (const std::string& message : unknown) {
      error += " " + message;
    }

    throwParserError(error);
  }
}

void
CdrPlasmaJSON::throwParserWarning(const std::string& a_warning)
{
  pout() << a_warning << endl;

  MayDay::Warning(a_warning.c_str());
}

bool
CdrPlasmaJSON::containsWildcard(const std::string& a_str)
{
  return (a_str.find('@') != std::string::npos);
}

bool
CdrPlasmaJSON::containsBracket(const std::string& a_str)
{
  const std::list<char> bracketList{'(', ')', '[', ']', '{', '}'};

  bool containsBracket = false;

  for (const auto& b : bracketList) {
    if (a_str.find(b) != std::string::npos) {
      containsBracket = true;

      break;
    }
  }

  return containsBracket;
}

bool
CdrPlasmaJSON::isBracketed(const std::string& a_str)
{
  return (a_str.front() == '(' && a_str.back() == ')');
}

void
CdrPlasmaJSON::sanityCheckSpecies() const
{
  CH_TIME("CdrPlasmaJSON::sanityCheckSpecies()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::sanityCheckSpecies()" << endl;
  }

  std::string baseError = "CdrPlasmaJSON::sanityCheckSpecies";

  std::vector<std::string> allSpecies;

  allSpecies.reserve(m_neutralSpeciesMap.size());
  for (const auto& s : m_neutralSpeciesMap) {
    allSpecies.emplace_back(s.first);
  }

  for (const auto& s : m_cdrSpeciesMap) {
    allSpecies.emplace_back(s.first);
  }

  for (const auto& s : m_rteSpeciesMap) {
    allSpecies.emplace_back(s.first);
  }

  // Sort the container.
  std::sort(allSpecies.begin(), allSpecies.end());
  for (int i = 0; i < allSpecies.size() - 1; i++) {
    if (allSpecies[i] == allSpecies[i + 1]) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}
          .append(" -- species '")
          .append(allSpecies[i])
          .append("' was defined more than once. Double-check your neutral, plasma, and photon species"));
    }
  }
}

std::string
CdrPlasmaJSON::trim(const std::string& a_string)
{
  auto ltrim = [](const std::string& a_s) -> std::string {
    std::string s = a_s;
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), std::not1(std::ptr_fun<int, int>(std::isspace))));
    return s;
  };

  auto rtrim = [](std::string a_s) -> std::string {
    std::string s = std::move(a_s);
    s.erase(std::find_if(s.rbegin(), s.rend(), std::not1(std::ptr_fun<int, int>(std::isspace))).base(), s.end());
    return s;
  };

  return ltrim(rtrim(a_string));
}

void
CdrPlasmaJSON::parseReactionString(std::vector<std::string>& a_reactants,
                                   std::vector<std::string>& a_products,
                                   const std::string&        a_reaction) const
{
  CH_TIME("CdrPlasmaJSON::parseReactionString()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseReactionString()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::parseReactionString";

  // Parse the string into segments. We split on white-space.
  std::stringstream        ss(a_reaction);
  std::string              segment;
  std::vector<std::string> segments;

  while (std::getline(ss, segment, ' ')) {
    segments.push_back(segment);
  }

  // Discard all whitespace and solitary + from input string
  segments.erase(std::remove(segments.begin(), segments.end(), ""), segments.end());
  segments.erase(std::remove(segments.begin(), segments.end(), "+"), segments.end());

  // Find the element containing "->"
  const auto& it = std::find(segments.begin(), segments.end(), "->");

  // Make sure that -> is in the reaction string.
  if (it == segments.end()) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{baseError}.append(" -- Reaction '").append(a_reaction).append("' does not contain '->"));
  }

  // Left of "->" are reactants and right of "->" are products
  a_reactants = std::vector<std::string>(segments.begin(), it);
  a_products  = std::vector<std::string>(it + 1, segments.end());
}

void
CdrPlasmaJSON::getReactionSpecies(std::list<int>&                 a_plasmaReactants,
                                  std::list<int>&                 a_neutralReactants,
                                  std::list<int>&                 a_photonReactants,
                                  std::list<int>&                 a_plasmaProducts,
                                  std::list<int>&                 a_neutralProducts,
                                  std::list<int>&                 a_photonProducts,
                                  const std::vector<std::string>& a_reactants,
                                  const std::vector<std::string>& a_products) const
{
  CH_TIME("CdrPlasmaJSON::getReactionSpecies()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::getReactionSpecies()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::getReactionSpecies ";

  a_plasmaReactants.clear();
  a_neutralReactants.clear();
  a_photonReactants.clear();

  a_plasmaProducts.clear();
  a_neutralProducts.clear();
  a_photonProducts.clear();

  // Figure out the reactants.
  for (const auto& r : a_reactants) {

    // Figure out if the reactants is a plasma species or a neutral species.
    const bool isPlasma  = this->isPlasmaSpecies(r);
    const bool isNeutral = this->isNeutralSpecies(r);
    const bool isPhoton  = this->isPhotonSpecies(r);

    if (isPlasma && !(isNeutral || isPhoton)) {
      a_plasmaReactants.emplace_back(m_cdrSpeciesMap.at(r));
    }
    else if (isNeutral && !(isPlasma || isPhoton)) {
      a_neutralReactants.emplace_back(m_neutralSpeciesMap.at(r));
    }
    else if (isPhoton && !(isPlasma || isNeutral)) {
      a_photonReactants.emplace_back(m_rteSpeciesMap.at(r));
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "-- logic bust 1");
    }
  }

  // Figure out the reactants.
  for (const auto& p : a_products) {

    // Figure out if the reactants is a plasma species or a neutral species.
    const bool isPlasma  = this->isPlasmaSpecies(p);
    const bool isNeutral = this->isNeutralSpecies(p);
    const bool isPhoton  = this->isPhotonSpecies(p);

    if (isPlasma && !(isNeutral || isPhoton)) {
      a_plasmaProducts.emplace_back(m_cdrSpeciesMap.at(p));
    }
    else if (isNeutral && !(isPlasma || isPhoton)) {
      a_neutralProducts.emplace_back(m_neutralSpeciesMap.at(p));
    }
    else if (isPhoton && !(isPlasma || isNeutral)) {
      a_photonProducts.emplace_back(m_rteSpeciesMap.at(p));
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "-- logic bust 2");
    }
  }
}

void
CdrPlasmaJSON::initializeNeutralSpecies()
{
  CH_TIME("CdrPlasmaJSON::initializeNeutralSpecies()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::initializeNeutralSpecies()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::initializeNeutralSpecies";

  // This field is ALWAYS required
  if (!(m_json["gas"].contains("neutral species"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                         " but field 'neutral species' is missing");
  }

  // JSON entry
  const auto gasJSON = m_json["gas"];

  // Get the gas law, which defaults to an ideal gas.
  const auto gasLaw = trim(JsonChecks::value<std::string>(gasJSON, "law", std::string("ideal"), "gas"));

  std::set<std::string> gasKeys = {"law", "neutral species", "plot", "temperature", "pressure"};

  if (gasLaw == "troposphere") {
    gasKeys.insert({"molar mass", "gravity", "lapse rate"});
  }
  else if (gasLaw == "table") {
    gasKeys.insert({"file", "height", "density", "molar mass", "min height", "max height", "res height"});
  }

  checkKeys(gasJSON, gasKeys, "gas");

  // For converting grams to kilograms
  constexpr Real g2kg = 1.E-3;

  // Instantiate the pressure, density, and temperature of the gas. Note: The density  is the NUMBER density.
  if (gasLaw == "ideal") {

    // Set the gas temperature, density, and pressure from the ideal gas law, by default at 300 K and 1 atm. No extra
    // parameters needed and no variation in space either.
    const Real T0   = JsonChecks::value<Real>(gasJSON, "temperature", 300.0, "gas");
    const Real P0   = JsonChecks::value<Real>(gasJSON, "pressure", 1.0, "gas");
    const Real P    = P0 * Units::atm2pascal;
    const Real Rho0 = (P * Units::Na) / (T0 * Units::R);

    m_gasTemperature = [T0](const RealVect& /*a_position*/) -> Real {
      return T0;
    };
    m_gasPressure = [P](const RealVect& /*a_position*/) -> Real {
      return P;
    };
    m_gasDensity = [Rho0](const RealVect& /*a_position*/) -> Real {
      return Rho0;
    };
  }
  else if (gasLaw == "troposphere") {

    // These fields are required.
    if (!(gasJSON.contains("temperature"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got troposphere gas law but field 'temperature' is missing");
    }
    if (!(gasJSON.contains("pressure"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got troposphere gas law but field 'pressure' is missing");
    }
    if (!(gasJSON.contains("molar mass"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got troposphere gas law but field 'molar mass' is missing");
    }
    if (!(gasJSON.contains("gravity"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got troposphere gas law but field 'gravity' is missing");
    }
    if (!(gasJSON.contains("lapse rate"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got troposphere gas law but field 'lapse rate' is missing");
    }

    const Real T0   = JsonChecks::get<Real>(gasJSON["temperature"], "gas/temperature");
    const Real P0   = JsonChecks::get<Real>(gasJSON["pressure"], "gas/pressure");
    const Real g    = JsonChecks::get<Real>(gasJSON["gravity"], "gas/gravity");
    const Real L    = JsonChecks::get<Real>(gasJSON["lapse rate"], "gas/lapse rate");
    const Real M    = JsonChecks::get<Real>(gasJSON["molar mass"], "gas/molar mass");
    const Real gMRL = (g * g2kg * M) / (Units::R * L);
    const Real P    = P0 * Units::atm2pascal;

    // Temperature is T = T0 - L*(z-h0)
    m_gasTemperature = [T0, L](const RealVect& a_position) -> Real {
      return T0 - L * a_position[SpaceDim - 1];
    };

    // Pressure is p = p0 * (1 - L*h/T0)^(g*M/(R*L)
    m_gasPressure = [T0, P, L, gMRL](const RealVect& a_position) -> Real {
      return P * std::pow((1 - L * a_position[SpaceDim - 1] / T0), gMRL);
    };

    // Density is rho = P*Na/(T*R)
    m_gasDensity = [&p = this->m_gasPressure, &T = this->m_gasTemperature](const RealVect& a_position) -> Real {
      return (p(a_position) * Units::atm2pascal * Units::Na) / (T(a_position) * Units::R);
    };
  }
  else if (gasLaw == "table") {
    // These fields are required

    if (!gasJSON.contains("file")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'file' is not specified");
    }
    if (!gasJSON.contains("height")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'height' is not specified");
    }
    if (!gasJSON.contains("temperature")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'temperature' is not specified");
    }
    if (!gasJSON.contains("pressure")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'pressure' is not specified");
    }
    if (!gasJSON.contains("density")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'density' is not specified");
    }
    if (!gasJSON.contains("molar mass")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'molar mass' is not specified");
    }
    if (!gasJSON.contains("min height")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'min height' is not specified");
    }
    if (!gasJSON.contains("max height")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'max height' is not specified");
    }
    if (!gasJSON.contains("res height")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'table' gas law but field 'res height' is not specified");
    }

    // Get the file name
    const auto filename = trim(JsonChecks::get<std::string>(gasJSON["file"], "gas/file"));

    // Get columns where height, temperature, pressure, and density are specified.
    const auto height = JsonChecks::get<int>(gasJSON["height"], "gas/height");
    const auto T      = JsonChecks::get<int>(gasJSON["temperature"], "gas/temperature");
    const auto P      = JsonChecks::get<int>(gasJSON["pressure"], "gas/pressure");
    const auto Rho    = JsonChecks::get<int>(gasJSON["density"], "gas/density");

    // Get molar mass
    const auto M = JsonChecks::get<Real>(gasJSON["molar mass"], "gas/molar mass");

    // Get table format specifications.
    const auto minHeight = JsonChecks::get<Real>(gasJSON["min height"], "gas/min height");
    const auto maxHeight = JsonChecks::get<Real>(gasJSON["max height"], "gas/max height");
    const auto resHeight = JsonChecks::get<Real>(gasJSON["res height"], "gas/res height");

    // It's an error if max height < min height
    if (maxHeight < minHeight) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got tabulated gas law but can't have 'max height' < 'min height'");
    }

    // Throw an error if the file does not exist.
    if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}
          .append(" and got tabulated gas law but file = '")
          .append(filename)
          .append("' was not found"));
    }

    // Let the data parser read the input.
    LookupTable1D<Real, 1> temperatureTable = DataParser::simpleFileReadASCII(filename, height, T);
    LookupTable1D<Real, 1> pressureTable    = DataParser::simpleFileReadASCII(filename, height, P);
    LookupTable1D<Real, 1> densityTable     = DataParser::simpleFileReadASCII(filename, height, Rho);

    // Compute the number of points in the table
    const int numPoints = std::ceil((maxHeight - minHeight) / resHeight);

    // The input density was in kg/m^3 but we want the number density.
    densityTable.scale<1>(Units::Na / (M * g2kg));

    // Make the tables uniform
    temperatureTable.truncate(minHeight, maxHeight, 0);
    pressureTable.truncate(minHeight, maxHeight, 0);
    densityTable.truncate(minHeight, maxHeight, 0);

    temperatureTable.prepareTable(0, numPoints, LookupTable::Spacing::Uniform);
    pressureTable.prepareTable(0, numPoints, LookupTable::Spacing::Uniform);
    densityTable.prepareTable(0, numPoints, LookupTable::Spacing::Uniform);

    // Now create the temperature, pressure, and density functions.
    m_gasTemperature = [table = temperatureTable](const RealVect& a_position) -> Real {
      return table.interpolate<1>(a_position[SpaceDim - 1]);
    };

    m_gasPressure = [table = pressureTable](const RealVect& a_position) -> Real {
      return table.interpolate<1>(a_position[SpaceDim - 1]);
    };

    m_gasDensity = [table = densityTable](const RealVect& a_position) -> Real {
      return table.interpolate<1>(a_position[SpaceDim - 1]);
    };
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- logic bust");
  }

  // Instantiate the species densities. Note that we need to go through this twice because we need to normalize the
  // molar fractions in case users were a bit inconsiderate when setting them.
  Real molarSum = 0.0;
  for (const auto& species : gasJSON["neutral species"]) {
    if (!(species.contains("name"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " in the array 'neutral species' the field 'name' is also required");
    }

    checkKeys(species,
              {"name", "molar fraction"},
              "gas/neutral species/" + JsonChecks::get<std::string>(species["name"], "gas/neutral species/name"));

    if (!(species.contains("molar fraction"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " in the array 'neutral species' the field 'molar fraction' is also required");
    }

    molarSum += JsonChecks::get<Real>(species["molar fraction"], "molar fraction");
  }

  // Initialize the species. This will iterate through the neutral species in the JSON input file.
  for (const auto& species : gasJSON["neutral species"]) {
    const std::string speciesName     = trim(JsonChecks::get<std::string>(species["name"], "name"));
    const Real        speciesFraction = JsonChecks::get<Real>(species["molar fraction"], "molar fraction") / molarSum;

    // Names can not contain the at letter.
    if (containsWildcard(speciesName)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " -- species name must not contain '@' letter");
    }

    // Names can not contain parenthesis either
    if (containsBracket(speciesName)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}.append("but species '").append(speciesName).append("' can not contain brackets"));
    }

    // It's an error if a species was defined twice.
    if (isNeutralSpecies(speciesName)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}
                                                                             .append(" -- Neutral species '")
                                                                             .append(speciesName)
                                                                             .append("' was defined more than once"));
    }

    // Set the species density function.
    const std::function<Real(const RealVect)> speciesDensity = [f  = speciesFraction,
                                                                &N = this->m_gasDensity](const RealVect& a_position) {
      return f * N(a_position);
    };

    // Add the species. Make sure the maps are consist.
    const int idx = static_cast<int>(m_neutralSpecies.size());

    // Create the neutral species (and the mapped background density).
    m_neutralSpecies.push_back(std::make_shared<NeutralSpeciesJSON>(speciesName, speciesFraction, speciesDensity));
    m_neutralSpeciesDensities.push_back(speciesDensity);

    // Create the string-int maps
    m_neutralSpeciesMap.insert(std::make_pair(speciesName, idx));
    m_neutralSpeciesInverseMap.insert(std::make_pair(idx, speciesName));
  }

  // Figure out if we should plot the gas quantities
  m_plotGas = false;
  if (gasJSON.contains("plot")) {
    m_plotGas = JsonChecks::get<bool>(gasJSON["plot"], "gas/plot");
  }
}

void
CdrPlasmaJSON::initializePlasmaSpecies()
{
  CH_TIME("CdrPlasmaJSON::initializePlasmaSpecies");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::initializePlasmaSpecies()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::initializePlasmaSpecies ";

  if (!(m_json.contains("plasma species"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserWarning(baseError +
                                                                           " -- did not find any plasma species");
  }

  // Iterate through all species defined in the JSON file.
  for (const auto& species : m_json["plasma species"]) {
    if (!(species.contains("name"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "-- all entries in the  'plasma species' array must have field 'name'");
    }
    if (!(species.contains("Z"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "-- all entries in the  'plasma species' array must have field 'Z'");
    }

    const auto name = trim(JsonChecks::get<std::string>(species["name"], "name"));

    checkKeys(species,
              {"name",
               "Z",
               "mobile",
               "diffusive",
               "mass",
               "energy transport",
               "initial energy",
               "energy params",
               "initial data",
               "initial particles",
               "mobility",
               "diffusion",
               "temperature"},
              "plasma species/" + name);
    const auto Z         = JsonChecks::get<int>(species["Z"], "plasma species/" + name + "/Z");
    const auto mobile    = JsonChecks::value<bool>(species, "mobile", false, "plasma species/" + name);
    const auto diffusive = JsonChecks::value<bool>(species, "diffusive", false, "plasma species/" + name);

    // Names are identifiers, so they contain no wildcards or brackets, and do not replicate former species names.
    checkSpeciesName(name, baseError);

    if (containsWildcard(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}.append("but species '").append(name).append("' can not contain the '@' letter"));
    }
    if (containsBracket(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}.append("but species '").append(name).append("' can not contain brackets"));
    }
    if (this->isPlasmaSpecies(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}.append("but plasma species '").append(name).append("' was defined more than once"));
    }

    // Get the initial data.
    const std::function<Real(const RealVect, const Real)> initFunc = this->parsePlasmaSpeciesInitialData(species);
    ParticleSoA<NoPayload> initParticles                           = this->parsePlasmaSpeciesInitialParticles(species);

    // Initialize the species.
    const int transportIdx = static_cast<int>(m_cdrSpecies.size());

    // Make the string-int map encodings.
    m_cdrSpeciesMap.emplace(name, transportIdx);
    m_cdrSpeciesInverseMap.emplace(transportIdx, name);
    setIndexedEntry(m_cdrIsEnergySolver, transportIdx, false);

    // Push the JSON entry and the new CdrSpecies to corresponding vectors.
    m_cdrSpecies.push_back(RefCountedPtr<CdrSpecies>(new CdrSpeciesJSON(name, Z, diffusive, mobile, initFunc)));
    m_cdrSpeciesJSON.push_back(species);

    m_cdrSpecies[m_cdrSpecies.size() - 1]->getInitialParticles() = std::move(initParticles);

    if (species.contains("mass")) {
      const json& m = species["mass"];

      if (m.type() == json::value_t::string) {
        const std::string str = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
          JsonChecks::get<std::string>(m, "plasma species/" + name + "/mass"));

        if (str == "electron") {
          setIndexedEntry(m_cdrMasses, transportIdx, Units::me);
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            std::string{baseError}
              .append("and got field 'mass' but species mass '")
              .append(str)
              .append("' is not implemented (yet)"));
        }
      }
      else {
        setIndexedEntry(m_cdrMasses, transportIdx, JsonChecks::get<Real>(m, "plasma species/" + name + "/mass"));
      }
    }
    else {
      setIndexedEntry(m_cdrMasses, transportIdx, std::numeric_limits<Real>::infinity());
    }

    // Now check if we should augment this species with an energy transport model.
    bool energyTransport = false;
    if (species.contains("energy transport")) {
      energyTransport = JsonChecks::get<bool>(species["energy transport"],
                                              "plasma species/" + name + "/energy transport");

      if (energyTransport) {
        if (!(species.contains("initial energy"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got energy transport but 'initial energy' is not specified");
        }
        if (!(species.contains("mass"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got energy transport but 'mass' is not specified");
        }
        if (!(species.contains("energy params"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got energy transport but 'energy params' is not specified");
        }

        // Set the initial energy function. I could easily think of more complex ways of doing this, but for now we just
        // support a constant initial energy.
        const Real initialEnergy = JsonChecks::get<Real>(species["initial energy"],
                                                         "plasma species/" + name + "/initial energy");

        const json& energyParams = species["energy params"];

        checkKeys(energyParams, {"min", "max", "safety"}, "plasma species/" + name + "/energy params");

        if (!(energyParams.contains("min"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got 'energy params' but 'min' is not specified");
        }
        if (!(energyParams.contains("max"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got 'energy params' but 'max' is not specified");
        }
        if (!(energyParams.contains("safety"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and got 'energy params' but 'safety' is not specified");
        }

        const Real minEnergy = JsonChecks::get<Real>(energyParams["min"],
                                                     "plasma species/" + name + "/energy params/min");
        const Real maxEnergy = JsonChecks::get<Real>(energyParams["max"],
                                                     "plasma species/" + name + "/energy params/max");
        const Real safety    = JsonChecks::get<Real>(energyParams["safety"],
                                                  "plasma species/" + name + "/energy params/safety");

        auto initEnergy = [E = initialEnergy, f = initFunc](const RealVect& a_point, const Real a_time) -> Real {
          return E * f(a_point, a_time);
        };

        const std::string energyName = name + " energy_density";
        const int         energyIdx  = static_cast<int>(m_cdrSpecies.size());

        m_cdrSpeciesMap.emplace(energyName, energyIdx);
        m_cdrSpeciesInverseMap.emplace(energyIdx, energyName);
        setIndexedEntry(m_cdrIsEnergySolver, energyIdx, true);
        setIndexedEntry(m_cdrEnergyComputation, transportIdx, std::make_tuple(minEnergy, maxEnergy, safety));

        // Push the new CdrSpecies to our the list of species.
        m_cdrSpecies.push_back(
          RefCountedPtr<CdrSpecies>(new CdrSpeciesJSON(energyName, 0, diffusive, mobile, initEnergy)));
      }
    }

    // If we had energy transport we must let our associative containers know where the solvers live.
    if (energyTransport) {
      m_cdrTransportEnergyMap.emplace(transportIdx, transportIdx + 1);
      setIndexedEntry(m_cdrHasEnergySolver, transportIdx, true);
    }
    else {
      setIndexedEntry(m_cdrHasEnergySolver, transportIdx, false);
    }

    // Print out a message if we're verbose.
    // clang-format off
    if (m_verbose) {
      pout() << "CdrPlasmaJSON::initializePlasmaSpecies: instantiating species" << "\n"
             << "\tName             = " << name << "\n"
             << "\tZ                = " << Z << "\n"
             << "\tMobile           = " << mobile << "\n"
             << "\tDiffusive        = " << diffusive << "\n"
             << "\tEnergy transport = " << energyTransport << "\n";
    }
    // clang-format on
  }
}

CdrPlasmaJSON::InitialDataFunction
CdrPlasmaJSON::parsePlasmaSpeciesInitialData(const json& a_json) const
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaSpeciesInitialData()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaSpeciesInitialData()" << endl;
  }

  const std::string species   = JsonChecks::get<std::string>(a_json["name"], "name");
  const std::string baseError = "CdrPlasmaJSON::parsePlasmaSpeciesInitialData for species '" + species + "' ";

  // This is the returned data function.
  InitialDataFunction initFunc = [](const RealVect& /*a_position*/, const Real /*a_time*/) {
    return 0.0;
  };

  // JSON object for the initial data field.
  json initData;
  if (a_json.contains("initial data")) {
    initData = a_json["initial data"];

    checkKeys(initData,
              {"uniform", "gauss2", "gauss4", "height profile"},
              "plasma species/" + species + "/initial data");

    // Uniform density
    Real uniformDensity = 0.0;

    // Gaussian seeds
    std::vector<FunctionX> gauss2Functions;
    std::vector<FunctionX> gauss4Functions;

    // Pointer to height profile table
    LookupTable1D<Real, 1> heightProfile;

    // Set the uniform density
    if (initData.contains("uniform")) {
      uniformDensity = JsonChecks::get<Real>(initData["uniform"], "initial data/uniform");
    }

    // Add Gaussian seeds
    if (initData.contains("gauss2")) {
      const json& gauss2Array = initData["gauss2"];

      for (const auto& gauss2 : gauss2Array) {
        checkKeys(gauss2, {"radius", "amplitude", "position"}, "plasma species/" + species + "/initial data/gauss2");

        // These fields are required
        if (!(gauss2.contains("radius"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss2' array in initial data but 'radius' was not specified");
        }
        if (!(gauss2.contains("amplitude"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss2' array in initial data but 'amplitude' was not specified");
        }
        if (!(gauss2.contains("position"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss2' array in initial data but 'position' was not specified");
        }

        // Get the parameters
        const Real     radius    = JsonChecks::get<Real>(gauss2["radius"], "gauss2/radius");
        const Real     amplitude = JsonChecks::get<Real>(gauss2["amplitude"], "gauss2/amplitude");
        const RealVect center    = RealVect(D_DECL(JsonChecks::get<Real>(gauss2["position"][0], "gauss2/position/0"),
                                                JsonChecks::get<Real>(gauss2["position"][1], "gauss2/position/1"),
                                                JsonChecks::get<Real>(gauss2["position"][2], "gauss2/position/2")));

        // Add a Gaussian seed function
        const Real radius2 = 2 * radius * radius;

        auto gaussianFunction = [radius2, amplitude, center](const RealVect& a_position) -> Real {
          const RealVect delta = center - a_position;

          return amplitude * exp(-delta.dotProduct(delta) / radius2);
        };

        gauss2Functions.emplace_back(gaussianFunction);
      }
    }

    // Add super-Gaussian seeds
    if (initData.contains("gauss4")) {
      const json& gauss4Array = initData["gauss4"];

      for (const auto& gauss4 : gauss4Array) {
        checkKeys(gauss4, {"radius", "amplitude", "position"}, "plasma species/" + species + "/initial data/gauss4");

        // These fields are required
        if (!(gauss4.contains("radius"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss4' array in initial data but 'radius' was not specified");
        }
        if (!(gauss4.contains("amplitude"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss4' array in initial data but 'amplitude' was not specified");
        }
        if (!(gauss4.contains("position"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "and found 'gauss4' array in initial data but 'position' was not specified");
        }

        // Get the parameters
        const Real     radius    = JsonChecks::get<Real>(gauss4["radius"], "gauss4/radius");
        const Real     amplitude = JsonChecks::get<Real>(gauss4["amplitude"], "gauss4/amplitude");
        const RealVect center    = RealVect(D_DECL(JsonChecks::get<Real>(gauss4["position"][0], "gauss4/position/0"),
                                                JsonChecks::get<Real>(gauss4["position"][1], "gauss4/position/1"),
                                                JsonChecks::get<Real>(gauss4["position"][2], "gauss4/position/2")));

        // Add a Gaussian seed function
        const Real radius4 = 2 * std::pow(radius, 4);

        auto gaussianFunction = [radius4, amplitude, center](const RealVect& a_position) -> Real {
          const RealVect delta  = center - a_position;
          const Real     delta2 = delta.dotProduct(delta);

          return amplitude * exp(-delta2 * delta2 / (radius4));
        };

        gauss4Functions.emplace_back(gaussianFunction);
      }
    }

    if (initData.contains("height profile")) {
      const json& heightProfileJSON = initData["height profile"];

      checkKeys(
        heightProfileJSON,
        {"file", "height", "density", "min height", "max height", "res height", "scale height", "scale density"},
        "plasma species/" + species + "/initial data/height profile");

      // These fields are required
      if (!(heightProfileJSON.contains("file"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'file' was not specified");
      }
      if (!(heightProfileJSON.contains("height"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'height' was not specified");
      }
      if (!(heightProfileJSON.contains("density"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'density' was not specified");
      }
      if (!(heightProfileJSON.contains("min height"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'min height' was not specified");
      }
      if (!(heightProfileJSON.contains("max height"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'max height' was not specified");
      }
      if (!(heightProfileJSON.contains("res height"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "and found 'height profile' in initial data but 'res height' was not specified");
      }

      // Get the file name
      const auto filename = trim(JsonChecks::get<std::string>(heightProfileJSON["file"], "height profile/file"));

      const auto heightColumn  = JsonChecks::get<int>(heightProfileJSON["height"], "height profile/height");
      const auto densityColumn = JsonChecks::get<int>(heightProfileJSON["density"], "height profile/density");

      const auto minHeight = JsonChecks::get<Real>(heightProfileJSON["min height"], "height profile/min height");
      const auto maxHeight = JsonChecks::get<Real>(heightProfileJSON["max height"], "height profile/max height");
      const auto resHeight = JsonChecks::get<Real>(heightProfileJSON["res height"], "height profile/res height");

      // Fetch a scaling factor if it exists.
      Real scaleX = 1.0;
      Real scaleY = 1.0;

      if (heightProfileJSON.contains("scale height")) {
        scaleX = JsonChecks::get<Real>(heightProfileJSON["scale height"], "height profile/scale height");
      }
      if (heightProfileJSON.contains("scale density")) {
        scaleY = JsonChecks::get<Real>(heightProfileJSON["scale density"], "height profile/scale density");
      }

      // Can't have max height < min height.
      if (maxHeight < minHeight) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + " and found 'height profile' in initial data but can't have 'max height' < 'min height'");
      }

      // Throw a warning if the input file does not exist.
      if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}
            .append(" and found 'height profile' in initial data but file = '")
            .append(filename)
            .append("' was not found"));
      }

      // Compute the number of points for the table
      const int numPoints = std::ceil((maxHeight - minHeight) / resHeight);

      // Parse input file into our nifty little LookupTable1D.
      heightProfile = DataParser::simpleFileReadASCII(filename, heightColumn, densityColumn);

      // Sort the table along the first column. This is the height above ground.
      heightProfile.truncate(minHeight, maxHeight, 0);

      // Scale the table by the desired factors.
      heightProfile.scale<0>(scaleX);
      heightProfile.scale<1>(scaleY);

      // Set range and make the table uniform so we can use fast lookup.
      heightProfile.prepareTable(0, numPoints, LookupTable::Spacing::Uniform);
    }

    // Set the friggin function.
    initFunc = [uniformDensity, gauss2Functions, gauss4Functions, heightProfile](const RealVect& a_position,
                                                                                 const Real /*a_time*/) {
      Real retVal = uniformDensity;

      // Add contribution from Gaussian seeds
      for (const auto& f : gauss2Functions) {
        retVal += f(a_position);
      }

      // Add contribution from super-Gaussian seeds
      for (const auto& f : gauss4Functions) {
        retVal += f(a_position);
      }

      // Add contribution from height profile.
      if (!heightProfile.getStructuredData().empty()) {
        retVal += heightProfile.interpolate<1>(a_position[SpaceDim - 1]);
      }

      return retVal;
    };
  }

  return initFunc;
}

ParticleSoA<NoPayload>
CdrPlasmaJSON::parsePlasmaSpeciesInitialParticles(const json& a_json) const
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaSpeciesInitialParticles()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaSpeciesInitialParticles()" << endl;
  }

  ParticleSoA<NoPayload> initParticles;

  const std::string species   = JsonChecks::get<std::string>(a_json["name"], "name");
  const std::string baseError = "CdrPlasmaJSON::parsePlasmaSpeciesInitialParticles for species '" + species + "' ";

  // JSON object for the initial data field.
  json initData;
  if (a_json.contains("initial particles")) {
    initData = a_json["initial particles"];

    checkKeys(initData, {"copy", "uniform", "sphere", "gaussian"}, "plasma species/" + species + "/initial particles");

    // Copy particles from another species
    if (initData.contains("copy")) {
      const std::string copySpecies = JsonChecks::get<std::string>(initData["copy"], "initial particles/copy");

      if (m_cdrSpeciesMap.find(copySpecies) == m_cdrSpeciesMap.end()) {

        // clang-format off
	const std::string err = ":Found 'copy' but species '" + copySpecies + "' not defined in JSON file (or defined below)";
	// clang-format on	
	
	ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + err);
      }

      initParticles.append(m_cdrSpecies[m_cdrSpeciesMap.at(copySpecies)]->getInitialParticles());
    }

    // Uniformly distributed particles.
    if (initData.contains("uniform")) {
      const json& uniformArray = initData["uniform"];

      checkKeys(uniformArray, {"lo corner", "hi corner", "number", "weight"}, "plasma species/" + species + "/initial particles/uniform");

      if (!(uniformArray.contains("lo corner"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'uniform' in initial particles but 'lo corner' was not specified");
      }
      if (!(uniformArray.contains("hi corner"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'uniform' in initial particles but 'hi corner' was not specified");
      }
      if (!(uniformArray.contains("number"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'uniform' in initial particles but 'number' was not specified");
      }
      if (!(uniformArray.contains("weight"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'uniform' in initial particles but 'weight' was not specified");
      }

      const RealVect loCorner = RealVect(D_DECL(JsonChecks::get<Real>(uniformArray["lo corner"][0], "uniform/lo corner/0"),
                                                JsonChecks::get<Real>(uniformArray["lo corner"][1], "uniform/lo corner/1"),
                                                JsonChecks::get<Real>(uniformArray["lo corner"][2], "uniform/lo corner/2")));
      const RealVect hiCorner = RealVect(D_DECL(JsonChecks::get<Real>(uniformArray["hi corner"][0], "uniform/hi corner/0"),
                                                JsonChecks::get<Real>(uniformArray["hi corner"][1], "uniform/hi corner/1"),
                                                JsonChecks::get<Real>(uniformArray["hi corner"][2], "uniform/hi corner/2")));

      const long long numCompPart = JsonChecks::get<long long>(uniformArray["number"], "uniform/number");
      const Real      weight      = JsonChecks::get<Real>(uniformArray["weight"], "uniform/weight");

      // Draw the particles and add them to initParticles
      if (numCompPart > 0) {
        ParticleSoA<NoPayload> uniformParticles;
        ParticleManagement::drawBoxParticles(uniformParticles, numCompPart, loCorner, hiCorner);
        for (std::size_t i = 0; i < uniformParticles.size(); i++) {
          uniformParticles.weight(i) = weight;
        }

        initParticles.catenate(uniformParticles);
      }
    }

    // Uniformly distributed particles.
    if (initData.contains("sphere")) {
      const json& uniformArray = initData["sphere"];

      checkKeys(uniformArray, {"center", "radius", "number", "weight"}, "plasma species/" + species + "/initial particles/sphere");

      if (!(uniformArray.contains("center"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'sphere' in initial particles but 'center' was not specified");
      }
      if (!(uniformArray.contains("radius"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'sphere' in initial particles but 'radius' was not specified");
      }
      if (!(uniformArray.contains("number"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'sphere' in initial particles but 'number' was not specified");
      }
      if (!(uniformArray.contains("weight"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'sphere' in initial particles but 'weight' was not specified");
      }

      const RealVect center = RealVect(D_DECL(JsonChecks::get<Real>(uniformArray["center"][0], "sphere/center/0"),
                                              JsonChecks::get<Real>(uniformArray["center"][1], "sphere/center/1"),
                                              JsonChecks::get<Real>(uniformArray["center"][2], "sphere/center/2")));

      const long long numCompPart = JsonChecks::get<long long>(uniformArray["number"], "sphere/number");
      const Real      weight      = JsonChecks::get<Real>(uniformArray["weight"], "sphere/weight");
      const Real      radius      = JsonChecks::get<Real>(uniformArray["radius"], "sphere/radius");

      // Draw the particles and add them to initParticles
      if (numCompPart > 0) {
        ParticleSoA<NoPayload> sphereParticles;
        ParticleManagement::drawSphereParticles(sphereParticles, numCompPart, center, radius);
        for (std::size_t i = 0; i < sphereParticles.size(); i++) {
          sphereParticles.weight(i) = weight;
        }

        initParticles.catenate(sphereParticles);
      }
    }

    // Gaussian-distributed particles.
    if (initData.contains("gaussian")) {
      const json& gaussianArray = initData["gaussian"];

      checkKeys(gaussianArray, {"center", "radius", "number", "weight"}, "plasma species/" + species + "/initial particles/gaussian");

      if (!(gaussianArray.contains("center"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'gaussian' in initial particles but 'center' was not specified");
      }
      if (!(gaussianArray.contains("radius"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'gaussian' in initial particles but 'radius' was not specified");
      }
      if (!(gaussianArray.contains("number"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'gaussian' in initial particles but 'number' was not specified");
      }
      if (!(gaussianArray.contains("weight"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + ": Found 'gaussian' in initial particles but 'weight' was not specified");
      }

      const RealVect center = RealVect(D_DECL(JsonChecks::get<Real>(gaussianArray["center"][0], "gaussian/center/0"),
                                              JsonChecks::get<Real>(gaussianArray["center"][1], "gaussian/center/1"),
                                              JsonChecks::get<Real>(gaussianArray["center"][2], "gaussian/center/2")));

      const long long numCompPart = JsonChecks::get<long long>(gaussianArray["number"], "gaussian/number");
      const Real      weight      = JsonChecks::get<Real>(gaussianArray["weight"], "gaussian/weight");
      const Real      radius      = JsonChecks::get<Real>(gaussianArray["radius"], "gaussian/radius");

      // Draw the particles and add them to initParticles
      if (numCompPart > 0) {
        ParticleSoA<NoPayload> gaussianParticles;
        ParticleManagement::drawGaussianParticles(gaussianParticles, numCompPart, center, radius);

        for (std::size_t i = 0; i < gaussianParticles.size(); i++) {
          gaussianParticles.weight(i) = weight;
        }

        initParticles.catenate(gaussianParticles);
      }
    }
  }

  return initParticles;
}

void
CdrPlasmaJSON::initializePhotonSpecies()
{
  CH_TIME("CdrPlasmaJSON::initializePhotonSpecies()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::initializePhotonSpecies()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::initializePhotonSpecies ";

  if (!(m_json.contains("photon species"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserWarning(baseError + " -- did not find any photon species");
}

  for (const auto& species : m_json["photon species"]) {
    if (!(species.contains("name"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "-- every entry in 'photon species' must have field 'name'");
}
    if (!(species.contains("kappa"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "-- every entry in 'photon species' must have field 'kappa'");
}

    const auto name  = trim(JsonChecks::get<std::string>(species["name"], "name"));
    const auto kappa = trim(JsonChecks::get<std::string>(species["kappa"], "photon species/" + name + "/kappa"));

    std::set<std::string> photonKeys = {"name", "kappa"};

    if (kappa == "constant") {
      photonKeys.insert("value");
    }
    else if (kappa == "helmholtz") {
      photonKeys.insert({"lambda", "neutral"});
    }
    else if (kappa == "stochastic A") {
      photonKeys.insert({"f1", "f2", "chi min", "chi max", "neutral"});
    }

    checkKeys(species, photonKeys, "photon species/" + name);

    checkSpeciesName(name, baseError);

    // Does not get to contain at letter.
    if (containsWildcard(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but photon species '").append(name).append("' cannot contain '@'"));
}

    // Names can not contain parenthesis either
    if (containsBracket(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but photon species '").append(name).append("' can not contain brackets"));
}

    // It's an error if the species is already defined.
    if (this->isPhotonSpecies(name)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("photon species '").append(name).append("' was defined more than once"));
}

    // Set the kappa-function needed by RteSpeciesJSON.
    std::function<Real(const RealVect a_position)> kappaFunction = [](const RealVect&  /*a_position*/) -> Real {
      return 1.0;
    };

    if (kappa == "constant") {
      if (!(species.contains("value"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'constant' kappa but field 'value' is missing");
}

      const Real value = JsonChecks::get<Real>(species["value"], "photon species/" + name + "/value");

      kappaFunction = [value](const RealVect&  /*a_position*/) {
        return value;
      };
    }
    else if (kappa == "helmholtz") {
      // For the Bourdon model the translation between the Eddington and Bourdon model is
      //
      //    kappa = pX*lambda/sqrt(3).
      //
      // where pX is the partial pressure for a species. This requires that we are able to compute the partial pressure. Fortunately, we have m_gasPressure
      // which computes the pressure, and m_neutralSpecies also stores the molar fraction for each species so this is comparatively easy to reconstruct.

      // Make sure that 'lambda' is found in the photon species and that O2 is found in the neutral species.
      if (!(species.contains("lambda"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'helmholtz' kappa but field 'lambda' is missing");
}
      if (!(species.contains("neutral"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'helmholtz' kappa but field 'neutral' is missing");
}

      // Get lambda and the neutral species that we base the partial pressure upon.
      const auto neutral = trim(JsonChecks::get<std::string>(species["neutral"], "photon species/" + name + "/neutral"));
      const auto lambda  = JsonChecks::get<Real>(species["lambda"], "photon species/" + name + "/lambda");

      // Make sure that the neutral is in the list of species.
      if (m_neutralSpeciesMap.find(neutral) == m_neutralSpeciesMap.end()) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" -- got 'helmholtz' kappa but '").append(neutral).append("' is not in the list of neutral species"));
      }

      // Get the molar fraction for this specific neutral
      const Real molarFraction = m_neutralSpecies[m_neutralSpeciesMap.at(neutral)]->getMolarFraction();

      kappaFunction = [lambda, P = this->m_gasPressure, m = molarFraction](const RealVect& a_position) -> Real {
        return m * P(a_position) * lambda / sqrt(3.0);
      };
    }
    else if (kappa == "stochastic A") {
      // For the Chanrion stochastic model we compute the absorption length as
      //
      //    kappa = k1 * (k2/k1)^((f-f1)/(f2-f1))
      //
      // where k1 = chi min * p(neutral) and p(neutral) is the partial pressure (in Pa) for some species.
      //
      // Note that the frequency f is sampled stochastically.
      //
      // This requires that we are able to compute the partial pressure.
      // Fortunately, we have m_gasPressure which computes the pressure, and m_neutralSpecies also stores the molar fraction for each species so this is comparatively
      // easy to reconstruct.

      if (!(species.contains("f1"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'stochastic A' but field 'f1' is missing");
}
      if (!(species.contains("f2"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'stochastic A' but field 'f2' is missing");
}
      if (!(species.contains("chi max"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'stochastic A' but field 'chi max' is missing");
}
      if (!(species.contains("chi min"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'stochastic A' but field 'chi min' is missing");
}
      if (!(species.contains("neutral"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- got 'stochastic A' but field 'neutral' is missing");
}

      const auto f1      = JsonChecks::get<Real>(species["f1"], "photon species/" + name + "/f1");
      const auto f2      = JsonChecks::get<Real>(species["f2"], "photon species/" + name + "/f2");
      const auto chi_min = JsonChecks::get<Real>(species["chi min"], "photon species/" + name + "/chi min");
      const auto chi_max = JsonChecks::get<Real>(species["chi max"], "photon species/" + name + "/chi max");
      const auto neutral = trim(JsonChecks::get<std::string>(species["neutral"], "photon species/" + name + "/neutral"));

      // Make sure that the neutral is in the list of species.
      if (m_neutralSpeciesMap.find(neutral) == m_neutralSpeciesMap.end()) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" -- got 'bourdon' but '").append(neutral).append("' is not in the list of neutral species"));
      }

      // Get the molar fraction for the specified species.
      const Real molarFraction = m_neutralSpecies[m_neutralSpeciesMap.at(neutral)]->getMolarFraction();

      std::uniform_real_distribution<Real> udist = std::uniform_real_distribution<Real>(f1, f2);

      // Create the absorption function.
      kappaFunction = [f1, f2, udist, x1 = chi_min, x2 = chi_max, m = molarFraction, &P = this->m_gasPressure](
                                                                                                               const RealVect& a_position) mutable -> Real {
        // Create a uniform distribution on the range [f1,f2]
        const Real f = Random::get(udist);
        const Real a = (f - f1) / (f2 - f1);

        const Real p  = m * P(a_position);
        const Real K1 = x1 * p;
        const Real K2 = x2 * p;

        return K1 * std::pow(K2 / K1, a);
      };
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- logic bust");
    }

    // Initialize the species.
    const int num = static_cast<int>(m_rtSpecies.size());

    // Make the string-int map encodings.
    m_rteSpeciesMap.emplace(name, num);
    m_rteSpeciesInverseMap.emplace(num, name);

    // Push the JSON entry and the new CdrSpecies to corresponding vectors.
    m_rtSpecies.push_back(RefCountedPtr<RtSpecies>(new RteSpeciesJSON(name, kappaFunction)));
    m_rteSpeciesJSON.push_back(species);
  }
}

void
CdrPlasmaJSON::initializeSigma()
{
  CH_TIME("CdrPlasmaJSON::initializeSigma()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::initializeSigma()" << endl;
  }

  m_initialSigma = [](const RealVect&  /*a_pos*/, const Real  /*a_time*/) -> Real {
    return 0.0;
  };

  if (m_json.contains("sigma")) {
    checkKeys(m_json["sigma"], {"initial density"}, "sigma");

    if (m_json["sigma"].contains("initial density")) {
      const Real sigma = JsonChecks::get<Real>(m_json["sigma"]["initial density"], "sigma/initial density");

      m_initialSigma = [sigma](const RealVect&  /*a_position*/, const Real  /*a_time*/) -> Real {
        return sigma;
      };
    }
  }
}

void
CdrPlasmaJSON::parseAlpha()
{
  CH_TIME("CdrPlasmaJSON::parseAlpha()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseAlpha()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::parseAlpha";

  // We must have a field 'alpha'
  if (!(m_json.contains("alpha"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " - input file does not contain field 'alpha'");
  }

  const json& alpha = m_json["alpha"];

  if (!alpha.contains("lookup")) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " field 'lookup' not specified");
  }

  const std::string lookup = JsonChecks::get<std::string>(alpha["lookup"], "alpha/lookup");

  std::set<std::string> alphaKeys = {"lookup", "plot"};

  if (lookup == "table E/N") {
    alphaKeys.insert({"file", "header", "E/N", "alpha/N", "min E/N", "max E/N", "spacing", "points", "dump"});
  }

  checkKeys(alpha, alphaKeys, "alpha");

  // If we made it here we're good.
  if (lookup == "table E/N") {
    if (!(alpha.contains("file"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'file' is missing");
}
    if (!(alpha.contains("header"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'header' is missing");
}
    if (!(alpha.contains("E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'E/N' is missing");
}
    if (!(alpha.contains("alpha/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'alpha/N' is missing");
}
    if (!(alpha.contains("min E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'min E/N' is missing");
}
    if (!(alpha.contains("max E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'max E/N' is missing");
}

    const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(alpha["file"], "alpha/file"));
    const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(alpha, "spacing", std::string("exponential"), "alpha"));
    const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(alpha["header"], "alpha/header"));
    const std::string stopRead;

    const int  xColumn   = JsonChecks::get<int>(alpha["E/N"], "alpha/E/N");
    const int  yColumn   = JsonChecks::get<int>(alpha["alpha/N"], "alpha/alpha/N");
    const int  numPoints = JsonChecks::value<int>(alpha, "points", 1000, "alpha");
    const Real minEN     = JsonChecks::get<Real>(alpha["min E/N"], "alpha/min E/N");
    const Real maxEN     = JsonChecks::get<Real>(alpha["max E/N"], "alpha/max E/N");

    // I can't have maxEN < minEN. Throw an error.
    if (maxEN < minEN) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

    // Throw an error if the file does not exist.
    if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got 'table E/N' but file '").append(filename).append("' does not exist"));
}

    // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
    // the user specified the correct E/N column then that data will be put in the first column. The data for mu*N will be in the
    // second column.
    m_alphaTableEN = DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

    // If the table is empty then it's an error.
    if (m_alphaTableEN.getRawData().size() <= 1) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but table is empty. This is probably an error");
    }

    // Figure out the table spacing
    LookupTable::Spacing tableSpacing;
    if (spacing == "uniform") {
      tableSpacing = LookupTable::Spacing::Uniform;
    }
    else if (spacing == "exponential") {
      tableSpacing = LookupTable::Spacing::Exponential;
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' but 'spacing' field = '").append(spacing).append("' which is not supported"));
    }

    // Format the table
    m_alphaTableEN.truncate(minEN, maxEN, 0);
    m_alphaTableEN.prepareTable(0, numPoints, tableSpacing);

    // Check if we should dump the table to file so that users can debug.
    if (alpha.contains("dump")) {
      const std::string dumpFile = JsonChecks::get<std::string>(alpha["dump"], "alpha/dump");
      m_alphaTableEN.writeStructuredData(dumpFile);
    }

    m_alphaLookup = LookupMethod::TableEN;
  }
  else if (lookup == "morrow-lowke") {

    // This is the Morrow-Lowke Townsend ionization coefficient.
    m_alphaFunctionEN = [](const Real E, const Real N) -> Real {
      // Because Morrow and Lowke want E/N given as V cm^2.
      const Real EN = E / N * 1E4;

      // Compute alpha/N.
      Real alpha = 0.0;
      if (EN <= 1.5E-15) {
        alpha = 6.619E-17 * exp(-5.593E-15 / EN);
      }
      else {
        alpha = 2.0E-16 * exp(-7.248E-15 / EN);
      }

      // Morrow-Lowke expression for alpha/N, which is in units of cm^2. Convert to m^2.
      alpha *= 1E-4;

      // Actual alpha in sane units.
      alpha *= N;

      return alpha;
    };

    m_alphaLookup = LookupMethod::FunctionEN;
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" but lookup specification '").append(lookup).append("' is not supported."));
  }

  // Check if we should plot alpha.
  m_plotAlpha = false;
  if (alpha.contains("plot")) {
    m_plotAlpha = JsonChecks::get<bool>(alpha["plot"], "alpha/plot");
  }
}

void
CdrPlasmaJSON::parseEta()
{
  CH_TIME("CdrPlasmaJSON::parseEta()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseEta()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::parseEta";

  // We must have a field 'eta'
  if (!(m_json.contains("eta"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " - input file does not contain field 'eta'");
  }

  const json& eta = m_json["eta"];

  if (!eta.contains("lookup")) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " field 'lookup' not specified");
  }

  // Get the lookup method.
  const std::string lookup = JsonChecks::get<std::string>(eta["lookup"], "eta/lookup");

  std::set<std::string> etaKeys = {"lookup", "plot"};

  if (lookup == "table E/N") {
    etaKeys.insert({"file", "header", "E/N", "eta/N", "min E/N", "max E/N", "spacing", "points", "dump"});
  }
  else if (lookup == "constant") {
    etaKeys.insert("value");
  }

  checkKeys(eta, etaKeys, "eta");

  // If we made it here we're good.
  if(lookup == "constant") {
    if(!(eta.contains("value"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'constant' but field 'value' is missing");
    }

    m_etaConstant = JsonChecks::get<Real>(eta["value"], "eta/value");

    m_etaLookup = LookupMethod::Constant;
  }
  else if (lookup == "table E/N") {
    if (!(eta.contains("file"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'file' is missing");
    }
    if (!(eta.contains("header"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'header' is missing");
    }
    if (!(eta.contains("E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'E/N' is missing");
    }
    if (!(eta.contains("eta/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'eta/N' is missing");
    }
    if (!(eta.contains("min E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'min E/N' is missing");
    }
    if (!(eta.contains("max E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but field 'max E/N' is missing");
    }

    const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(eta["file"], "eta/file"));
    const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(eta, "spacing", std::string("exponential"), "eta"));
    const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(eta["header"], "eta/header"));
    const std::string stopRead;

    const int  xColumn   = JsonChecks::get<int>(eta["E/N"], "eta/E/N");
    const int  yColumn   = JsonChecks::get<int>(eta["eta/N"], "eta/eta/N");
    const int  numPoints = JsonChecks::value<int>(eta, "points", 1000, "eta");
    const Real minEN     = JsonChecks::get<Real>(eta["min E/N"], "eta/min E/N");
    const Real maxEN     = JsonChecks::get<Real>(eta["max E/N"], "eta/max E/N");

    // Can't have maxEN < min EN
    if (maxEN < minEN) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

    // Throw an error if the file does not exist.
    if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got 'table E/N' but file '").append(filename).append("' does not exist"));
}

    // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
    // the user specified the correct E/N column then that data will be put in the first column. The data for mu*N will be in the
    // second column.
    m_etaTableEN = DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

    // If the table is empty then it's an error.
    if (m_etaTableEN.getRawData().empty()) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'table E/N' but table is empty. This is probably an error");
    }

    // Figure out the table spacing
    LookupTable::Spacing tableSpacing;
    if (spacing == "uniform") {
      tableSpacing = LookupTable::Spacing::Uniform;
    }
    else if (spacing == "exponential") {
      tableSpacing = LookupTable::Spacing::Exponential;
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' but 'spacing' field = '").append(spacing).append("' which is not supported"));
    }

    // Format the table
    m_etaTableEN.truncate(minEN, maxEN, 0);
    m_etaTableEN.prepareTable(0, numPoints, tableSpacing);

    // Check if we should dump the table to file so that users can debug.
    if (eta.contains("dump")) {
      const std::string dumpFile = JsonChecks::get<std::string>(eta["dump"], "eta/dump");
      m_etaTableEN.writeStructuredData(dumpFile);
    }

    m_etaLookup = LookupMethod::TableEN;
  }
  else if (lookup == "morrow-lowke") {

    // This is the Morrow-Lowke Townsend attachment coefficient.
    m_etaFunctionEN = [](const Real E, const Real N) -> Real {
      // Because Morrow and Lowke want E/N given as V cm^2.
      const Real EN = E / N * 1E4;

      // Compute the two-body attachment coefficient.
      Real eta2 = 0.0;
      if (EN <= 1.05E-15) {
        eta2 = 6.089E-4 * EN - 2.893E-19;
      }
      else {
        eta2 = 8.889E-5 * EN + 2.567E-19;
      }

      // Morrow-Lowke expression for eta/N, which is in units of cm^2. Convert to m^2.
      eta2 *= 1E-4;

      // Actual alpha in sane units.
      eta2 *= N;

      // Three-body attachment coefficient.
      Real eta3 = 4.7778E-59 * std::pow(EN, 1.2749); // In cm^5. Convert to m^5.

      // Convert to m^5
      eta3 *= 1.E-10;

      //
      eta3 *= N * N;

      return eta2 + eta3;
    };

    m_etaLookup = LookupMethod::FunctionEN;
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" but lookup specification '").append(lookup).append("' is not supported."));
  }

  // Check if we should plot eta.
  m_plotEta = false;
  if (eta.contains("plot")) {
    m_plotEta = JsonChecks::get<bool>(eta["plot"], "eta/plot");
  }
}

void
CdrPlasmaJSON::parseMobilities()
{
  CH_TIME("CdrPlasmaJSON::parseMobilities");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseMobilities" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::parseMobilities ";

  // Iterate through all tracked species.
  for (const auto& species : m_cdrSpeciesJSON) {
    const std::string name = trim(JsonChecks::get<std::string>(species["name"], "name"));
    const int         idx  = m_cdrSpeciesMap.at(name);

    if (m_cdrSpecies[idx]->isMobile()) {

      // This is a required field. We use it for specifying the mobility.
      if (!(species.contains("mobility"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and species '").append(name).append("' is mobile but JSON file does not contain field 'mobility'"));
}
      const json& mobilityJSON = species["mobility"];

      // Get the mobility lookup method. This must either be a constant, a function, or a table. We parse these cases differently.
      const std::string lookup = trim(JsonChecks::get<std::string>(mobilityJSON["lookup"], "mobility/lookup"));

      std::set<std::string> keys = {"lookup"};

      if (lookup == "constant") {
        keys.insert("value");
      }
      else if (lookup == "table E/N") {
        keys.insert({"file", "header", "spacing", "points", "scale", "dump", "E/N", "mu*N", "min E/N", "max E/N"});
      }
      else if (lookup == "table energy") {
        keys.insert({"file", "header", "spacing", "points", "scale", "dump", "eV", "mu*N", "min energy", "max energy"});
      }
      else if (lookup == "functionEN A") {
        keys.insert({"c1", "c2", "c3"});
      }

      checkKeys(mobilityJSON, keys, "plasma species/" + name + "/mobility");

      if (lookup == "constant") {
        // User specified a constant mobility. We look for a field 'value' in the JSON file and set the mobility from that. If the
        // field does not exist then it's an error.
        if (!(mobilityJSON.contains("value"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got constant mobility but field 'value' was not specified");
}

        const Real value = JsonChecks::get<Real>(mobilityJSON["value"], "mobility/value");

        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::Constant);
        setIndexedEntry(m_mobilityConstants, idx, value);
      }
      else if (lookup == "table E/N") {
        if (!(mobilityJSON.contains("file"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'file' was not specified");
}
        if (!(mobilityJSON.contains("header"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'header' was not specified");
}
        if (!(mobilityJSON.contains("E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'E/N' was not specified");
}
        if (!(mobilityJSON.contains("mu*N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'mu*N' was not specified");
}
        if (!(mobilityJSON.contains("min E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'min E/N' was not specified");
}
        if (!(mobilityJSON.contains("max E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated mobility but field 'max E/N' was not specified");
}

        const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(mobilityJSON["file"], "mobility/file"));
        const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(mobilityJSON["header"], "mobility/header"));
        const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(mobilityJSON, "spacing", std::string("exponential"), "mobility"));
        const std::string stopRead;

        const int  xColumn   = JsonChecks::get<int>(mobilityJSON["E/N"], "mobility/E/N");
        const int  yColumn   = JsonChecks::get<int>(mobilityJSON["mu*N"], "mobility/mu*N");
        const int  numPoints = JsonChecks::value<int>(mobilityJSON, "points", 1000, "mobility");
        const Real minEN     = JsonChecks::get<Real>(mobilityJSON["min E/N"], "mobility/min E/N");
        const Real maxEN     = JsonChecks::get<Real>(mobilityJSON["max E/N"], "mobility/max E/N");

        // Check if we should scale the table.
        Real scale = 1.0;
        if (mobilityJSON.contains("scale")) {
          scale = JsonChecks::get<Real>(mobilityJSON["scale"], "mobility/scale");
        }

        // Can't have maxEN < minEN
        if (maxEN < minEN) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

        // Issue an error if the file does not exist at all!
        if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' with file = '").append(filename).append("' but file was not found"));
}

        // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
        // the user specified the correct E/N column then that data will be put in the first column. The data for mu*N will be in the
        // second column.
        LookupTable1D<Real, 1> mobilityTable =
          DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

        // If the table is empty then it's an error.
        if (mobilityTable.getRawData().empty()) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got tabulated mobility but mobility table '").append(startRead).append("' in file '").append(filename).append("'is empty"));
        }

        // Figure out the table spacing
        LookupTable::Spacing tableSpacing;
        if (spacing == "uniform") {
          tableSpacing = LookupTable::Spacing::Uniform;
        }
        else if (spacing == "exponential") {
          tableSpacing = LookupTable::Spacing::Exponential;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' but 'spacing' field = '").append(spacing).append("' which is not supported"));
        }

        // Format the table appropriately.
        mobilityTable.scale<1>(scale);
        mobilityTable.truncate(minEN, maxEN, 0);
	mobilityTable.prepareTable(0, numPoints, tableSpacing);

        // Check if we should dump the table to file so that users can debug.
        if (mobilityJSON.contains("dump")) {
          const std::string dumpFile = JsonChecks::get<std::string>(mobilityJSON["dump"], "mobility/dump");
          mobilityTable.writeStructuredData(dumpFile);
        }

        // Ok, put the table where it belongs.
        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::TableEN);
        setIndexedEntry(m_mobilityTablesEN, idx, mobilityTable);
      }
      else if (lookup == "table energy") {
        if (!(mobilityJSON.contains("file"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' mobility but field 'file' was not specified");
}
        if (!(mobilityJSON.contains("header"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' mobility but field 'header' was not specified");
}
        if (!(mobilityJSON.contains("eV"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' mobility but field 'eV' was not specified");
}
        if (!(mobilityJSON.contains("mu*N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' mobility but field 'mu*N' was not specified");
}
        if (!(mobilityJSON.contains("min energy"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 "and got 'table energy' mobility but field 'min energy' was not specified");
}
        if (!(mobilityJSON.contains("max energy"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 "and got 'table energy' mobility but field 'max energy' was not specified");
}

        const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(mobilityJSON["file"], "mobility/file"));
        const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(mobilityJSON["header"], "mobility/header"));
        const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(mobilityJSON, "spacing", std::string("exponential"), "mobility"));
        const std::string stopRead;

        const int  xColumn   = JsonChecks::get<int>(mobilityJSON["eV"], "mobility/eV");
        const int  yColumn   = JsonChecks::get<int>(mobilityJSON["mu*N"], "mobility/mu*N");
        const int  numPoints = JsonChecks::value<int>(mobilityJSON, "points", 1000, "mobility");
        const Real minEnergy = JsonChecks::get<Real>(mobilityJSON["min energy"], "mobility/min energy");
        const Real maxEnergy = JsonChecks::get<Real>(mobilityJSON["max energy"], "mobility/max energy");

        // Check if we should scale the table.
        Real scale = 1.0;
        if (mobilityJSON.contains("scale")) {
          scale = JsonChecks::get<Real>(mobilityJSON["scale"], "mobility/scale");
        }

        // Can't have maximum energy < minimum energy
        if (maxEnergy < minEnergy) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but can't have 'max eV' < 'min eV'");
}

        // Issue an error if the file does not exist at all!
        if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' with file = '").append(filename).append("' but file was not found"));
}

        // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
        // the user specified the correct eV column then that data will be put in the first column. The data for mu*N will be in the
        // second column.
        LookupTable1D<Real, 1> mobilityTable =
          DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

        // If the table is empty then it's an error.
        if (mobilityTable.getRawData().empty()) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got 'table energy' but mobility table '").append(startRead).append("' in file '").append(filename).append("'is empty"));
        }

        // Figure out the table spacing
        LookupTable::Spacing tableSpacing;
        if (spacing == "uniform") {
          tableSpacing = LookupTable::Spacing::Uniform;
        }
        else if (spacing == "exponential") {
          tableSpacing = LookupTable::Spacing::Exponential;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' but 'spacing' field = '").append(spacing).append("' which is not supported"));
        }

        // Format the table appropriately.
        mobilityTable.scale<1>(scale);
        mobilityTable.truncate(minEnergy, maxEnergy, 0);
	mobilityTable.prepareTable(0, numPoints, tableSpacing);

        // Check if we should dump the table to file so that users can debug.
        if (mobilityJSON.contains("dump")) {
          const std::string dumpFile = JsonChecks::get<std::string>(mobilityJSON["dump"], "mobility/dump");
          mobilityTable.writeStructuredData(dumpFile);
        }

        // Ok, put the table where it belongs.
        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::TableEnergy);
        setIndexedEntry(m_mobilityTablesEnergy, idx, mobilityTable);
      }
      else if (lookup == "functionEN A") {
        FunctionEN func;

        if (!(mobilityJSON.contains("c1"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the mobility but field 'c1' was not specified");
}
        if (!(mobilityJSON.contains("c2"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the mobility but field 'c2' was not specified");
}
        if (!(mobilityJSON.contains("c3"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the mobility but field 'c3' was not specified");
}

        const Real A = JsonChecks::get<Real>(mobilityJSON["c1"], "mobility/c1");
        const Real B = JsonChecks::get<Real>(mobilityJSON["c2"], "mobility/c2");
        const Real C = JsonChecks::get<Real>(mobilityJSON["c3"], "mobility/c3");

        func = [A, B, C](const Real a_E, const Real a_N) -> Real {
          return A * std::pow(a_E, B) / std::pow(a_N, C);
        };

        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::FunctionEN);
        setIndexedEntry(m_mobilityFunctionsEN, idx, func);
      }
      else if (lookup == "morrow-lowke e") {
        // This is a hook for fetching the electron mobility from the Morrow-Lowke model. The expression
        // is found in 'Streamer propagation in air', J. Phys. D: Appl. Phys. 30 614

        auto func = [](const Real E, const Real N) -> Real {
          const Real EN = E / N * 1E4;

          const Real Einv = 1. / E;

          constexpr Real lim0 = 2.6E-17;
          constexpr Real lim1 = 1.E-16;
          constexpr Real lim2 = 2.0E-15;

          Real mu = 0.0;

          if (EN <= lim0) {
            mu = Einv * (6.87E22 * EN +
                         0.0 * 3.38E4); // I'm turning off the constant term because otherwise mu -> infty as E -> 0!
          }
          else if (EN > lim0 && EN <= lim1) {
            mu = Einv * (7.293E21 * EN + 1.63E6);
          }
          else if (EN > lim1 && EN <= lim2) {
            mu = Einv * (1.03E22 * EN + 1.3E6);
          }
          else if (EN > lim2) {
            mu = Einv * (7.4E21 * EN + 7.1E6);
          }

          mu *= 1E-2;

          return mu;
        };

        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::FunctionEN);
        setIndexedEntry(m_mobilityFunctionsEN, idx, func);
      }
      else if (lookup == "morrow-lowke +") {
        // This is a hook for fetching the positive ion from the Morrow-Lowke model. The expression
        // is found in 'Streamer propagation in air', J. Phys. D: Appl. Phys. 30 614

        auto func = [&P = this->m_gasPressure](const Real  /*E*/, const RealVect& x) -> Real {
          constexpr Real P0 = Units::atm2pascal; // One atmosphere in Pascal.

          return 2.34E-4 * P0 / P(x);
        };

        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::FunctionEX);
        setIndexedEntry(m_mobilityFunctionsEX, idx, func);
      }
      else if (lookup == "morrow-lowke -") {
        // This is a hook for fetching the negative ion from the Morrow-Lowke model. The expression
        // is found in 'Streamer propagation in air', J. Phys. D: Appl. Phys. 30 614

        auto func = [&N = this->m_gasDensity, &P = this->m_gasPressure](const Real E, const RealVect& x) -> Real {
          const Real EN = E / N(x) * 1E4;

          constexpr Real P0 = Units::atm2pascal; // One atmosphere in Pascal.

          Real mu = 0.0;
          if (EN < 5.0E-16) {
            mu = 1.86 * P0 / P(x);
          }
          else {
            mu = 2.87 * P0 / P(x);
          }

          mu *= 1.E-4;

          return mu;
        };

        setIndexedEntry(m_mobilityLookup, idx, LookupMethod::FunctionEX);
        setIndexedEntry(m_mobilityFunctionsEX, idx, func);
      }
      else {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- logic bust");
      }
    }
  }
}

void
CdrPlasmaJSON::parseDiffusion()
{
  CH_TIME("CdrPlasmaJSON::parseDiffusion");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDiffusion" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::parseDiffusion ";

  // Iterate through all tracked species.
  for (const auto& species : m_cdrSpeciesJSON) {
    const std::string name = trim(JsonChecks::get<std::string>(species["name"], "name"));
    const int         idx  = m_cdrSpeciesMap.at(name);

    if (m_cdrSpecies[idx]->isDiffusive()) {

      // This is a required field. We use it for specifying the mobility.
      if (!(species.contains("diffusion"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and species '").append(name).append("' is diffusive but JSON file does not contain field 'diffusion'"));
}
      const json& diffusionJSON = species["diffusion"];

      // Get the mobility lookup method. This must either be a constant, a function, or a table. We parse these cases differently.
      const std::string lookup = trim(JsonChecks::get<std::string>(diffusionJSON["lookup"], "diffusion/lookup"));

      std::set<std::string> keys = {"lookup"};

      if (lookup == "constant") {
        keys.insert("value");
      }
      else if (lookup == "table E/N") {
        keys.insert({"file", "header", "spacing", "points", "scale", "dump", "E/N", "D*N", "min E/N", "max E/N"});
      }
      else if (lookup == "table energy") {
        keys.insert({"file", "header", "spacing", "points", "scale", "dump", "eV", "D*N", "min energy", "max energy"});
      }
      else if (lookup == "functionEN A") {
        keys.insert({"c1", "c2", "c3"});
      }

      checkKeys(diffusionJSON, keys, "plasma species/" + name + "/diffusion");

      if (lookup == "constant") {
        // User specified a constant mobility. We look for a field 'value' in the JSON file and set the mobility from that. If the
        // field does not exist then it's an error.
        if (!(diffusionJSON.contains("value"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got constant diffusion but field 'value' was not specified");
}

        const Real value = JsonChecks::get<Real>(diffusionJSON["value"], "diffusion/value");

        setIndexedEntry(m_diffusionLookup, idx, LookupMethod::Constant);
        setIndexedEntry(m_diffusionConstants, idx, value);
      }
      else if (lookup == "table E/N") {
        if (!(diffusionJSON.contains("file"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'file' was not specified");
}
        if (!(diffusionJSON.contains("header"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'header' was not specified");
}
        if (!(diffusionJSON.contains("E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'E/N' was not specified");
}
        if (!(diffusionJSON.contains("D*N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'D*N' was not specified");
}
        if (!(diffusionJSON.contains("min E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'min E/N' was not specified");
}
        if (!(diffusionJSON.contains("max E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got tabulated diffusion but field 'max E/N' was not specified");
}

        const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(diffusionJSON["file"], "diffusion/file"));
        const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(diffusionJSON["header"], "diffusion/header"));
        const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(diffusionJSON, "spacing", std::string("exponential"), "diffusion"));
        const std::string stopRead;

        const int  xColumn   = JsonChecks::get<int>(diffusionJSON["E/N"], "diffusion/E/N");
        const int  yColumn   = JsonChecks::get<int>(diffusionJSON["D*N"], "diffusion/D*N");
        const int  numPoints = JsonChecks::value<int>(diffusionJSON, "points", 1000, "diffusion");
        const Real minEN     = JsonChecks::get<Real>(diffusionJSON["min E/N"], "diffusion/min E/N");
        const Real maxEN     = JsonChecks::get<Real>(diffusionJSON["max E/N"], "diffusion/max E/N");

        // Can't have maxEN < minEN
        if (maxEN < minEN) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

        // Issue an error if the file does not exist at all!
        if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' with file = '").append(filename).append("' but file was not found"));
}

        // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
        // the user specified the correct E/N column then that data will be put in the first column. The data for D*N will be in the
        // second column.
        LookupTable1D<Real, 1> diffusionTable =
          DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

        // If the table is empty then it's an error.
        if (diffusionTable.getRawData().empty()) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got tabulated diffusion but diffusion table '").append(startRead).append("' in file '").append(filename).append("'is empty"));
        }

        // Check if we should scale the table.
        Real scale = 1.0;
        if (diffusionJSON.contains("scale")) {
          scale = JsonChecks::get<Real>(diffusionJSON["scale"], "diffusion/scale");
        }

        // Figure out the table spacing
        LookupTable::Spacing tableSpacing;
        if (spacing == "uniform") {
          tableSpacing = LookupTable::Spacing::Uniform;
        }
        else if (spacing == "exponential") {
          tableSpacing = LookupTable::Spacing::Exponential;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got tabulated diffusion but 'spacing' field = '").append(spacing).append("' which is not supported"));
        }

        // Format the table
        diffusionTable.scale<1>(scale);
        diffusionTable.truncate(minEN, maxEN, 0);
	diffusionTable.prepareTable(0, numPoints, tableSpacing);

        // Check if we should dump the table to file so that users can debug.
        if (diffusionJSON.contains("dump")) {
          const std::string dumpFile = JsonChecks::get<std::string>(diffusionJSON["dump"], "diffusion/dump");
          diffusionTable.writeStructuredData(dumpFile);
        }

        setIndexedEntry(m_diffusionLookup, idx, LookupMethod::TableEN);
        setIndexedEntry(m_diffusionTablesEN, idx, diffusionTable);
      }
      else if (lookup == "table energy") {
        if (!(diffusionJSON.contains("file"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' for diffusion but field 'file' was not specified");
}
        if (!(diffusionJSON.contains("header"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 "and got 'table energy' for diffusion but field 'header' was not specified");
}
        if (!(diffusionJSON.contains("eV"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' for diffusion but field 'eV' was not specified");
}
        if (!(diffusionJSON.contains("D*N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' for diffusion but field 'D*N' was not specified");
}
        if (!(diffusionJSON.contains("min energy"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 "and got 'table energy' for diffusion but field 'min energy' was not specified");
}
        if (!(diffusionJSON.contains("max energy"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 "and got 'table energy' for diffusion but field 'max energy' was not specified");
}

        const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(diffusionJSON["file"], "diffusion/file"));
        const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(diffusionJSON["header"], "diffusion/header"));
        const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(diffusionJSON, "spacing", std::string("exponential"), "diffusion"));
        const std::string stopRead;

        const int  xColumn   = JsonChecks::get<int>(diffusionJSON["eV"], "diffusion/eV");
        const int  yColumn   = JsonChecks::get<int>(diffusionJSON["D*N"], "diffusion/D*N");
        const int  numPoints = JsonChecks::value<int>(diffusionJSON, "points", 1000, "diffusion");
        const Real minEnergy = JsonChecks::get<Real>(diffusionJSON["min energy"], "diffusion/min energy");
        const Real maxEnergy = JsonChecks::get<Real>(diffusionJSON["max energy"], "diffusion/max energy");

        // Can't have maximum energy < minimum energy
        if (maxEnergy < minEnergy) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' for diffusion but can't have 'max eV' < 'min eV'");
}

        // Issue an error if the file does not exist at all!
        if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' for diffusion with file = '").append(filename).append("' but file was not found"));
}

        // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
        // the user specified the correct E/N column then that data will be put in the first column. The data for D*N will be in the
        // second column.
        LookupTable1D<Real, 1> diffusionTable =
          DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

        // If the table is empty then it's an error.
        if (diffusionTable.getRawData().empty()) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got 'table energy' for diffusion but diffusion table '").append(startRead).append("' in file '").append(filename).append("'is empty"));
        }

        // Check if we should scale the table.
        Real scale = 1.0;
        if (diffusionJSON.contains("scale")) {
          scale = JsonChecks::get<Real>(diffusionJSON["scale"], "diffusion/scale");
        }

        // Figure out the table spacing
        LookupTable::Spacing tableSpacing;
        if (spacing == "uniform") {
          tableSpacing = LookupTable::Spacing::Uniform;
        }
        else if (spacing == "exponential") {
          tableSpacing = LookupTable::Spacing::Exponential;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" and got 'table energy' for diffusion but 'spacing' field = '").append(spacing).append("' which is not supported"));
        }

        // Format the table
        diffusionTable.scale<1>(scale);
        diffusionTable.truncate(minEnergy, maxEnergy, 0);
	diffusionTable.prepareTable(0, numPoints, tableSpacing);

        // Check if we should dump the table to file so that users can debug.
        if (diffusionJSON.contains("dump")) {
          const std::string dumpFile = JsonChecks::get<std::string>(diffusionJSON["dump"], "diffusion/dump");
          diffusionTable.writeStructuredData(dumpFile);
        }

        setIndexedEntry(m_diffusionLookup, idx, LookupMethod::TableEnergy);
        setIndexedEntry(m_diffusionTablesEnergy, idx, diffusionTable);
      }
      else if (lookup == "functionEN A") {
        FunctionEN func;

        if (!(diffusionJSON.contains("c1"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the diffusion but field 'c1' was not specified");
}
        if (!(diffusionJSON.contains("c2"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the diffusion but field 'c2' was not specified");
}
        if (!(diffusionJSON.contains("c3"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                 " and got 'functionEN A' for the diffusion but field 'c3' was not specified");
}

        const Real A = JsonChecks::get<Real>(diffusionJSON["c1"], "diffusion/c1");
        const Real B = JsonChecks::get<Real>(diffusionJSON["c2"], "diffusion/c2");
        const Real C = JsonChecks::get<Real>(diffusionJSON["c3"], "diffusion/c3");

        func = [A, B, C](const Real a_E, const Real a_N) -> Real {
          return A * std::pow(a_E, B) / std::pow(a_N, C);
        };

        setIndexedEntry(m_diffusionLookup, idx, LookupMethod::FunctionEN);
        setIndexedEntry(m_diffusionFunctionsEN, idx, func);
      }
      else if (lookup == "morrow-lowke e") {
        // This is a hook for fetching the electron diffusion from the Morrow-Lowke model. The expression
        // is found in 'Streamer propagation in air', J. Phys. D: Appl. Phys. 30 614

        auto electronMobility = [](const Real E, const Real N) -> Real {
          const Real EN = E / N * 1E4;

          const Real Einv = 1. / E;

          constexpr Real lim0 = 2.6E-17;
          constexpr Real lim1 = 1.E-16;
          constexpr Real lim2 = 2.0E-15;

          Real mu = 0.0;

          if (EN <= lim0) {
            mu = Einv * (6.87E22 * EN +
                         0.0 * 3.38E4); // I'm turning off the constant term because otherwise mu -> infty as E -> 0!
          }
          else if (EN > lim0 && EN <= lim1) {
            mu = Einv * (7.293E21 * EN + 1.63E6);
          }
          else if (EN > lim1 && EN <= lim2) {
            mu = Einv * (1.03E22 * EN + 1.3E6);
          }
          else if (EN > lim2) {
            mu = Einv * (7.4E21 * EN + 7.1E6);
          }

          mu *= 1E-2;

          return mu;
        };

        auto electronDiffusion = [electronMobility](const Real E, const Real N) -> Real {
          const Real EN = E / N * 1E4;
          const Real mu = electronMobility(E, N);

          return 0.3341E9 * std::pow(EN, 0.54069) * mu;
        };

        setIndexedEntry(m_diffusionLookup, idx, LookupMethod::FunctionEN);
        setIndexedEntry(m_diffusionFunctionsEN, idx, electronDiffusion);
      }
      else {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- logic bust");
      }
    }
  }
}

void
CdrPlasmaJSON::parseTemperatures()
{
  CH_TIME("CdrPlasmaJSON::parseTemperatures");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseTemperatures" << endl;
  }

  // Go through each species and check if the temperature was specified.
  for (const auto& species : m_cdrSpeciesJSON) {
    const std::string name = trim(JsonChecks::get<std::string>(species["name"], "name"));
    const int         idx  = m_cdrSpeciesMap.at(name);

    // If temperature is not specified -- we use the background gas temperature.
    if (!(species.contains("temperature"))) {
      setIndexedEntry(m_temperatureLookup, idx, LookupMethod::FunctionX);
      setIndexedEntry(m_temperatureConstants, idx, m_gasTemperature);
    }
    else {
      const json& S = species["temperature"];

      const std::string baseError = "CdrPlasmaJSON::parseTemperatures -- temperature for species '" + name + "' ";

      // We MUST have a lookup field in order to determine how we compute the temperature for a species.
      if (!(S.contains("lookup"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified but field 'lookup' is missing");
}

      // Figure out the lookup method.
      const std::string lookup = trim(JsonChecks::get<std::string>(S["lookup"], "temperature/lookup"));

      std::set<std::string> keys = {"lookup"};

      if (lookup == "constant") {
        keys.insert("value");
      }
      else if (lookup == "table E/N") {
        keys.insert({"file", "header", "spacing", "points", "scale", "dump", "E/N", "eV", "min E/N", "max E/N"});
      }

      checkKeys(S, keys, "plasma species/" + name + "/temperature");
      if (lookup == "constant") {
        if (!(S.contains("value"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'constant' but field 'value' is missing");
}

        const Real value = JsonChecks::get<Real>(S["value"], "temperature/value");

        // Create a function which returns a constant value everywhere.
        setIndexedEntry(m_temperatureLookup, idx, LookupMethod::FunctionX);
        setIndexedEntry(m_temperatureConstants, idx, [value](const RealVect&  /*a_psition*/) -> Real {
          return value;
        });
      }
      else if (lookup == "table E/N") {
        if (!(S.contains("file"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'file' is missing");
}
        if (!(S.contains("header"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'header' is missing");
}
        if (!(S.contains("E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'E/N' is missing");
}
        if (!(S.contains("eV"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'eV' is missing");
}
        if (!(S.contains("min E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'min E/N' is missing");
}
        if (!(S.contains("max E/N"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "was specified as 'table E/N' but field 'max E/N' is missing");
}

        const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(S["file"], "temperature/file"));
        const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(S["header"], "temperature/header"));
        const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(S, "spacing", std::string("exponential"), "temperature"));
        const std::string stopRead;

        const int  xColumn   = JsonChecks::get<int>(S["E/N"], "temperature/E/N");
        const int  yColumn   = JsonChecks::get<int>(S["eV"], "temperature/eV");
        const int  numPoints = JsonChecks::value<int>(S, "points", 1000, "temperature");
        const Real minEN     = JsonChecks::get<Real>(S["min E/N"], "temperature/min E/N");
        const Real maxEN     = JsonChecks::get<Real>(S["max E/N"], "temperature/max E/N");

        // Can't have maxEN < minEN
        if (maxEN < minEN) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

        // Issue an error if the file does not exist at all!
        if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("was specified as 'table E/N' but got file = '").append(filename).append("' was not found"));
}

        // Check if we should scale the table.
        Real scale = 1.0;
        if (S.contains("scale")) {
          scale = JsonChecks::get<Real>(S["scale"], "temperature/scale");
        }

        // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
        // the user specified the correct E/N column then that data will be put in the first column. The data for D*N will be in the
        // second column.
        LookupTable1D<Real, 1> temperatureTable =
          DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

        // If the table is empty then it's an error.
        if (temperatureTable.getRawData().empty()) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append(" but temperature table '").append(startRead).append("' in file '").append(filename).append("'is empty. This is probably an error"));
        }

        // Figure out the table spacing
        LookupTable::Spacing tableSpacing;
        if (spacing == "uniform") {
          tableSpacing = LookupTable::Spacing::Uniform;
        }
        else if (spacing == "exponential") {
          tableSpacing = LookupTable::Spacing::Exponential;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got tabulated mobility but 'spacing' field = '").append(spacing).append("' which is not supported"));
        }

        // Format the table
        temperatureTable.scale<1>(scale);
        temperatureTable.truncate(minEN, maxEN, 0);
	temperatureTable.prepareTable(0, numPoints, tableSpacing);

        // Conversion factor is eV to Kelvin.
        temperatureTable.scale<1>((2.0 * Units::Qe) / (3.0 * Units::kb));

        // Check if we should dump the table to file so that users can debug.
        if (S.contains("dump")) {
          const std::string dumpFile = JsonChecks::get<std::string>(S["dump"], "temperature/dump");
          temperatureTable.writeStructuredData(dumpFile);
        }

        setIndexedEntry(m_temperatureLookup, idx, LookupMethod::TableEN);
        setIndexedEntry(m_temperatureTablesEN, idx, temperatureTable);
      }
      else {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " -- logic bust");
      }
    }
  }
}

void
CdrPlasmaJSON::parsePlasmaReactions()
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactions()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactions()" << endl;
  }

  for (const auto& R : m_json["plasma reactions"]) {
    if (!(R.contains("reaction"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
                             "CdrPlasmaJSON::parsePlasmaReactions -- field 'reaction' is missing from one of the reactions");
}
    if (!(R.contains("lookup"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
                             "CdrPlasmaJSON::parsePlasmaReactions -- field 'lookup' is missing from one of the reactions");
}

    const std::string reaction = trim(JsonChecks::get<std::string>(R["reaction"], "reaction"));

    // Parse the reaction string to figure out the species involved in the reaction. Note that this CAN involve the species
    // wildcard @, in which case we need need to build a superset of reaction strings that we parse. We do that below.
    std::vector<std::string> reactants;
    std::vector<std::string> products;

    this->parseReactionString(reactants, products, reaction);

    // Parse wildcards and make the reaction sets. std::list<std::pair<std::vector<std::string>, std::vector<std::string> > >
    const auto reactionSets = this->parseReactionWildcards(reactants, products, R);

    // Now run through the superset of reactions encoded by the input string. Because of the @ character some of the rate functions
    // need special handling.
    for (const auto& curReaction : reactionSets) {
      const std::string              wildcard     = std::get<0>(curReaction);
      const std::vector<std::string> curReactants = std::get<1>(curReaction);
      const std::vector<std::string> curProducts  = std::get<2>(curReaction);

      // This is the reaction index for the current index. The reaction we are currently
      // dealing with is put in m_plasmaReactions[reactionIdex].
      const int reactionIndex = static_cast<int>(m_plasmaReactions.size());

      // Go through the right-hand side of the reaction and ignore any species that are bracketed.
      std::vector<std::string> trimmedProducts;
      for (const auto& p : curProducts) {
        if (!(isBracketed(p))) {
          trimmedProducts.emplace_back(p);
        }
      }

      // Make sure reaction string makes sense.
      this->sanctifyPlasmaReaction(curReactants, trimmedProducts, reaction);

      // Parse the reaction parameters.
      this->parsePlasmaReactionRate(reactionIndex, R);
      this->parsePlasmaReactionScaling(reactionIndex, R);
      this->parsePlasmaReactionPlot(reactionIndex, R);
      this->parsePlasmaReactionDescription(reactionIndex, R, wildcard);
      this->parsePlasmaReactionSoloviev(reactionIndex, R);
      this->parsePlasmaReactionEnergyLosses(reactionIndex, R);

      // Make the string-int encoding so we can encode the reaction properly. Then add the reaction to the pile.
      std::list<int> plasmaReactants;
      std::list<int> neutralReactants;
      std::list<int> photonReactants;
      std::list<int> plasmaProducts;
      std::list<int> neutralProducts;
      std::list<int> photonProducts;

      this->getReactionSpecies(plasmaReactants,
                               neutralReactants,
                               photonReactants,
                               plasmaProducts,
                               neutralProducts,
                               photonProducts,
                               curReactants,
                               trimmedProducts);

      // Now create the reaction -- note that plasma reactions don't use photon species on the left hand side of the
      // reaction, and it ignores neutral species on the right-hand side of the reaction.
      m_plasmaReactions.emplace_back(plasmaReactants, neutralReactants, plasmaProducts, photonProducts);
    }
  }
}

std::list<std::tuple<std::string, std::vector<std::string>, std::vector<std::string>>>
CdrPlasmaJSON::parseReactionWildcards(const std::vector<std::string>& a_reactants,
                                      const std::vector<std::string>& a_products,
                                      const json&                     a_R)
{
  CH_TIME("CdrPlasmaJSON::parseReactionWildcards()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseReactionWildcards()" << endl;
  }

  // This is what we return. A horrific creature.
  std::list<std::tuple<std::string, std::vector<std::string>, std::vector<std::string>>> reactionSets;

  // This is the reaction name.
  const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
  const std::string baseError = "CdrPlasmaJSON::parseReactionWildcards for reaction '" + reaction + "'";

  // Check if reaction string had a wildcard '@'. If it did we replace the wildcard with the corresponding species. This means that we need to
  // build additional reactions.
  const bool containsWildcard = CdrPlasmaJSON::containsWildcard(reaction);

  if (containsWildcard) {
    if (!(a_R.contains("@"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "got reaction wildcard '@' but array '@:' was not specified");
    }

    // Get the wildcards array.
    const std::vector<std::string> wildcards = JsonChecks::get<std::vector<std::string>>(a_R["@"], "@");

    // Go through the wildcards and replace appropriately.
    for (const auto& w : wildcards) {
      std::vector<std::string> curReactants;
      std::vector<std::string> curProducts;

      // Replace by wildcard in reactants.
      for (const auto& r : a_reactants) {
        if (CdrPlasmaJSON::containsWildcard(r)) {
          curReactants.emplace_back(w);
        }
        else {
          curReactants.emplace_back(r);
        }
      }

      // Replace by wildcard in reactants.
      for (const auto& p : a_products) {
        if (CdrPlasmaJSON::containsWildcard(p)) {
          curProducts.emplace_back(w);
        }
        else {
          curProducts.emplace_back(p);
        }
      }

      reactionSets.emplace_back(w, curReactants, curProducts);
    }
  }
  else {
    reactionSets.emplace_back("", a_reactants, a_products);
  }

  return reactionSets;
}

void
CdrPlasmaJSON::sanctifyPlasmaReaction(const std::vector<std::string>& a_reactants,
                                      const std::vector<std::string>& a_products,
                                      const std::string&              a_reaction) const
{
  CH_TIME("CdrPlasmaJSON::sanctifyPlasmaReaction()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::sanctifyPlasmaReaction()" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::sanctifyPlasmaReaction ";

  // All reactants must be in the list of neutral species or in the list of plasma species
  for (const auto& r : a_reactants) {
    if (!isPlasmaSpecies(r) && !isNeutralSpecies(r)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but I do not know reacting species '").append(r).append("' for reaction '").append(a_reaction).append("'"));
}
  }

  // All products should be in the list of plasma or photon species. It's ok if users include a neutral species -- we will ignore it (but tell the user about it).
  for (const auto& p : a_products) {
    if (!isPlasmaSpecies(p) && !isPhotonSpecies(p) && !isNeutralSpecies(p)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but I do not know product species '").append(p).append("' for reaction '").append(a_reaction).append("'."));
    }
  }

  // Check for charge conservation
  int sumCharge = 0;
  for (const auto& r : a_reactants) {
    if (m_cdrSpeciesMap.find(r) != m_cdrSpeciesMap.end()) {
      sumCharge -= m_cdrSpecies[m_cdrSpeciesMap.at(r)]->getChargeNumber();
    }
  }
  for (const auto& p : a_products) {
    if (m_cdrSpeciesMap.find(p) != m_cdrSpeciesMap.end()) {
      sumCharge += m_cdrSpecies[m_cdrSpeciesMap.at(p)]->getChargeNumber();
    }
  }

  if (sumCharge != 0) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserWarning(std::string{"CdrPlasmaJSON::sanctifyPlasmaReaction -- charge not conserved for reaction '"}.append(a_reaction).append("'."));
  }
}

void
CdrPlasmaJSON::sanctifyPhotoReaction(const std::vector<std::string>& a_reactants,
                                     const std::vector<std::string>& a_products,
                                     const std::string&              a_reaction) const
{
  CH_TIME("CdrPlasmaJSON::sanctifyPhotoReaction");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::sanctifyPhotoReaction" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::sanctifyPhotoReaction for reaction '" + a_reaction + "' ";

  // All reactants must be in the list of neutral species or in the list of photon species
  int numPhotonSpecies = 0;
  for (const auto& r : a_reactants) {
    const bool isPlasma  = this->isPlasmaSpecies(r);
    const bool isNeutral = this->isNeutralSpecies(r);
    const bool isPhoton  = this->isPhotonSpecies(r);

    if (isNeutral) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("neutral species (").append(r).append(") not allowed on left-hand side"));
}
    if (isPlasma) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("plasma species (").append(r).append(") not allowed on left-hand side"));
}
    if (!isPhoton) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("I do not know species species '").append(r).append("' on left hand side"));
}
    if (isPhoton) {
      numPhotonSpecies++;
}
  }

  // There can only be one photon species on the left-hand side of the reaction.
  if (numPhotonSpecies != 1) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{"CdrPlasmaJSON::sanctifyPhotoReaction -- only one photon species allowed on left-hand side of photo-reaction '"}.append(a_reaction).append("'"));
  }

  // All products should be in the list of plasma, neutral, or photon species.
  for (const auto& p : a_products) {
    const bool isPlasma  = this->isPlasmaSpecies(p);
    const bool isNeutral = this->isNeutralSpecies(p);
    const bool isPhoton  = this->isPhotonSpecies(p);

    if (isPhoton) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("photon species '").append(p).append("' not allowed on right hand side"));
}
    if (!isPlasma && !isNeutral) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("I do not know species '").append(p).append("' on right hand side"));
}
  }

  // Check for charge conservation
  int sumCharge = 0;
  for (const auto& r : a_reactants) {
    if (this->isPlasmaSpecies(r)) {
      sumCharge -= m_cdrSpecies[m_cdrSpeciesMap.at(r)]->getChargeNumber();
}
  }
  for (const auto& p : a_products) {
    if (this->isPlasmaSpecies(p)) {
      sumCharge += m_cdrSpecies[m_cdrSpeciesMap.at(p)]->getChargeNumber();
}
  }

  if (sumCharge != 0) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "charge is not conserved!");
  }
}

void
CdrPlasmaJSON::sanctifySurfaceReaction(const std::vector<std::string>& a_reactants,
                                       const std::vector<std::string>& a_products,
                                       const std::string&              a_reaction) const
{
  CH_TIME("CdrPlasmaJSON::sanctifySurfaceReaction");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::sanctifySurfaceReaction" << endl;
  }

  const std::string baseError = "CdrPlasmaJSON::sanctifySurfaceReaction for reaction '" + a_reaction + "' ";

  // Only plasma and RTE species allowed on the left hand side of the reaction.
  for (const auto& r : a_reactants) {
    const bool isPlasma  = this->isPlasmaSpecies(r);
    const bool isNeutral = this->isNeutralSpecies(r);
    const bool isPhoton  = this->isPhotonSpecies(r);

    // No neutrals allowed.
    if (isNeutral) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("neutral species (").append(r).append(") not allowed on left-hand side"));
    }

    // Unknown species not allowed either.
    if (!isPlasma && !isNeutral && !isPhoton) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but I do not know species '").append(r).append("' on left hand side"));
    }
  }

  // All products should be in the list of plasma, neutral, or photon species.
  for (const auto& p : a_products) {
    const bool isPlasma  = this->isPlasmaSpecies(p);
    const bool isNeutral = this->isNeutralSpecies(p);
    const bool isPhoton  = this->isPhotonSpecies(p);

    if (isPhoton) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("photon species '").append(p).append("' not allowed on right hand side"));
}
    if (isNeutral) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("neutral species '").append(p).append("' not allowed on right hand side"));
}

    // Unknown species not allowed either.
    if (!isPlasma && !isNeutral && !isPhoton) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but I do not know species '").append(p).append("' on right hand side"));
    }
  }
}

void
CdrPlasmaJSON::parsePlasmaReactionRate(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionRate");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionRate" << endl;
  }

  // These MUST exist because they are checked for in parsePlasmaReactions().
  const std::string reaction  = trim(JsonChecks::get<std::string>(a_R["reaction"], "reaction"));
  const std::string lookup    = trim(JsonChecks::get<std::string>(a_R["lookup"], "lookup"));
  const std::string baseError = "CdrPlasmaJSON::parsePlasmaReactionRate for reaction '" + reaction + "' ";

  std::set<std::string> keys = {"reaction",
                                "lookup",
                                "@",
                                "scale",
                                "quenching pressure",
                                "photoionization",
                                "plot",
                                "description",
                                "soloviev",
                                "energy losses"};

  if (lookup == "constant") {
    keys.insert("rate");
  }
  else if (lookup == "alpha*v" || lookup == "eta*v") {
    keys.insert("species");
  }
  else if (lookup == "functionT A") {
    keys.insert({"T", "c1", "c2"});
  }
  else if (lookup == "functionT1T2 A") {
    keys.insert({"T1", "T2", "c1", "c2"});
  }
  else if (lookup == "table E/N") {
    keys.insert({"file", "header", "spacing", "points", "dump", "E/N", "rate", "min E/N", "max E/N"});
  }
  else if (lookup == "table energy") {
    keys.insert({"file", "header", "spacing", "points", "dump", "species", "eV", "rate", "min energy", "max energy"});
  }
  else if (lookup == "functionEN expA") {
    keys.insert({"c1", "c2", "c3", "c4", "c5"});
  }

  checkKeys(a_R, keys, "plasma reactions/" + reaction);

  // Figure out how we compute the reaction rate for this reaction.
  if (lookup == "constant") {

    // Constant reaction rates are easy, just fetch it and put it where it belongs.
    if (!(a_R.contains("rate"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + " and got 'constant' but did not get 'rate'");
    }

    const Real k = JsonChecks::get<Real>(a_R["rate"], "rate");

    /// Add the rate and lookup method.
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::Constant);
    setIndexedEntry(m_plasmaReactionConstants, a_reactionIndex, k);
  }
  else if (lookup == "alpha*v") { 
    if (!(a_R.contains("species"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'alpha*v' but field 'species' was not found");
    }

    const std::string species = trim(JsonChecks::get<std::string>(a_R["species"], "species"));

    if (!(this->isPlasmaSpecies(species))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'alpha*v' but species '").append(species).append("' is not a plasma species"));
    }

    setIndexedEntry(m_plasmaReactionAlphaV, a_reactionIndex, m_cdrSpeciesMap.at(species));
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::AlphaV);
  }
  else if (lookup == "eta*v") {
    if (!(a_R.contains("species"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'eta*v' but field 'species' was not found");
}

    const std::string species = trim(JsonChecks::get<std::string>(a_R["species"], "species"));

    if (!(this->isPlasmaSpecies(species))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'eta*v' but species '").append(species).append("' is not a plasma species"));
    }

    setIndexedEntry(m_plasmaReactionEtaV, a_reactionIndex, m_cdrSpeciesMap.at(species));
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::EtaV);
  }
  else if(lookup == "functionT A") {
    if(!(a_R.contains("T"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT A' but field 'T' was not found");
    }
    if(!(a_R.contains("c1"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT A' but field 'c2' was not found");
    }
    if(!(a_R.contains("c2"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT A' but field 'c2' was not found");
    }        

    const std::string speciesT = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["T"], "T"));

    const bool isPlasmaT = this->isPlasmaSpecies(speciesT);
    const bool isNeutralT = this->isNeutralSpecies(speciesT);

    if(!(isPlasmaT || isNeutralT)) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got ''functionT' but do not know species '").append(speciesT));
    }

    const Real c1 = JsonChecks::get<Real>(a_R["c1"], "c1");
    const Real c2 = JsonChecks::get<Real>(a_R["c2"], "c2");

    FunctionT functionT = [=](const Real a_T) -> Real {
      return c1 * std::pow(a_T, c2);
    };

    int index = -1;
    if(isPlasmaT) {
      index = m_cdrSpeciesMap.at(speciesT);
      
    }
    setIndexedEntry(m_plasmaReactionFunctionsT, a_reactionIndex, std::make_pair(index, functionT));
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::FunctionT);
    
  }
  else if (lookup == "functionT1T2 A") {
    if (!(a_R.contains("T1"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT1T2 A' but field 'T1' was not found");
    }
    if (!(a_R.contains("T2"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT1T2 A' but field 'T2' was not found");
    }
    if (!(a_R.contains("c1"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT1T2 A' but field 'c1' was not found");
    }
    if (!(a_R.contains("c2"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionT1T2 A' but field 'c2' was not found");
    }

    const std::string speciesT1 = trim(JsonChecks::get<std::string>(a_R["T1"], "T1"));
    const std::string speciesT2 = trim(JsonChecks::get<std::string>(a_R["T2"], "T2"));

    const bool isPlasmaT1 = this->isPlasmaSpecies(speciesT1);
    const bool isPlasmaT2 = this->isPlasmaSpecies(speciesT2);

    const bool isNeutralT1 = this->isNeutralSpecies(speciesT1);
    const bool isNeutralT2 = this->isNeutralSpecies(speciesT2);

    // Make sure that the specified species exist.
    if (!isPlasmaT1 && !isNeutralT1) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got function 'functionT1T2 A' but do not know species '").append(speciesT1).append("'"));
}
    if (!isPlasmaT2 && !isNeutralT2) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got function 'functionT1T2 A' but do not know species '").append(speciesT2).append("'"));
}

    // This syntax may look weird, but we need to know precisely which temperatures are involved in the reaction. In general the reaction rate
    // is just a function k = f(T1, T2) but T1 and T2 could be the temperatures for either a plasma or a neutral species. So, the plasmaReactionFunctionsT1T2 map
    // is a very weird one because only the temperatures are passed into the functions and not the species themselves. This also happens to be the correct
    // design because the temperatures themselves can be computed in many formats, and we just don't have a way of reconstructing them here.
    int firstIndex  = -1;
    int secondIndex = -1;

    if (isPlasmaT1) {
      firstIndex = m_cdrSpeciesMap.at(speciesT1);
    }
    if (isPlasmaT2) {
      secondIndex = m_cdrSpeciesMap.at(speciesT2);
    }

    const Real c1 = JsonChecks::get<Real>(a_R["c1"], "c1");
    const Real c2 = JsonChecks::get<Real>(a_R["c2"], "c2");

    FunctionTT functionT1T2 = [=](const Real a_T1, const Real a_T2) -> Real {
      return c1 * std::pow(a_T1 / a_T2, c2);
    };

    setIndexedEntry(m_plasmaReactionFunctionsTT, a_reactionIndex, std::make_tuple(firstIndex, secondIndex, functionT1T2));
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::FunctionTT);
  }
  else if (lookup == "table E/N") {
    if (!(a_R.contains("file"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'file' was not found");
    }
    if (!(a_R.contains("header"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'header' was not found");
    }
    if (!(a_R.contains("E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'E/N' was not found");
    }
    if (!(a_R.contains("rate"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'rate' was not found");
    }
    if (!(a_R.contains("min E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'min E/N' was not found");
    }
    if (!(a_R.contains("max E/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but field 'max E/N' was not found");
    }

    const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["file"], "file"));
    const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(a_R, "spacing", std::string("exponential"), "reaction"));
    const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["header"], "header"));
    const std::string stopRead;

    const int  xColumn   = JsonChecks::get<int>(a_R["E/N"], "E/N");
    const int  yColumn   = JsonChecks::get<int>(a_R["rate"], "rate");
    const int  numPoints = JsonChecks::value<int>(a_R, "points", 1000, "reaction");
    const Real minEN     = JsonChecks::get<Real>(a_R["min E/N"], "min E/N");
    const Real maxEN     = JsonChecks::get<Real>(a_R["max E/N"], "max E/N");

    // It's an error if max E/N < min E/N
    if (maxEN < minEN) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but can't have 'max E/N' < 'min E/N'");
}

    // Throw an error if the input file does not exist.
    if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' but file '").append(filename).append("' does not exist"));
}

    // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
    // the user specified the correct E/N column then that data will be put in the first column. The data for D*N will be in the
    // second column.
    LookupTable1D<Real, 1> reactionTable =
      DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

    // If the table is empty then it's an error.
    if (reactionTable.getRawData().empty()) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table E/N' but table is empty. This is probably an error");
    }

    // Figure out the table spacing
    LookupTable::Spacing tableSpacing;
    if (spacing == "uniform") {
      tableSpacing = LookupTable::Spacing::Uniform;
    }
    else if (spacing == "exponential") {
      tableSpacing = LookupTable::Spacing::Exponential;
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table E/N' but 'spacing' field = '").append(spacing).append("' which is not supported"));
    }

    // Format the table.
    reactionTable.truncate(minEN, maxEN, 0);
    reactionTable.prepareTable(0, numPoints, tableSpacing);

    // Check if we should dump the table to file so that users can debug.
    if (a_R.contains("dump")) {
      const std::string dumpFile = JsonChecks::get<std::string>(a_R["dump"], "dump");
      reactionTable.writeStructuredData(dumpFile);
    }

    // Add the tabulated rate and identifier.
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::TableEN);
    setIndexedEntry(m_plasmaReactionTablesEN, a_reactionIndex, reactionTable);
  }
  else if (lookup == "table energy") {
    if (!(a_R.contains("file"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'file' was not found");
}
    if (!(a_R.contains("header"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'header' was not found");
}
    if (!(a_R.contains("eV"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'eV' was not found");
}
    if (!(a_R.contains("rate"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'rate' was not found");
}
    if (!(a_R.contains("min energy"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'min energy' was not found");
}
    if (!(a_R.contains("max energy"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'max energy' was not found");
}
    if (!(a_R.contains("species"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but field 'species' was not found");
}

    const std::string species   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["species"], "species"));
    const std::string filename  = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["file"], "file"));
    const std::string spacing   = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::value<std::string>(a_R, "spacing", std::string("exponential"), "reaction"));
    const std::string startRead = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(JsonChecks::get<std::string>(a_R["header"], "header"));
    const std::string stopRead;

    const int  xColumn   = JsonChecks::get<int>(a_R["eV"], "eV");
    const int  yColumn   = JsonChecks::get<int>(a_R["rate"], "rate");
    const int  numPoints = JsonChecks::value<int>(a_R, "points", 1000, "reaction");
    const Real minEnergy = JsonChecks::get<Real>(a_R["min energy"], "min energy");
    const Real maxEnergy = JsonChecks::get<Real>(a_R["max energy"], "max energy");

    // It's an error if max energy < min energy
    if (maxEnergy < minEnergy) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but can't have 'max energy' < 'min energy'");
}

    // Throw an error if the input file does not exist.
    if (!(ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::doesFileExist(filename))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' but file '").append(filename).append("' does not exist"));
}

    // Read the table and format it. We happen to know that this function reads data into the appropriate columns. So if
    // the user specified the correct E/N column then that data will be put in the first column. The data for D*N will be in the
    // second column.
    LookupTable1D<Real, 1> reactionTable =
      DataParser::fractionalFileReadASCII(filename, startRead, stopRead, xColumn, yColumn);

    // If the table is empty then it's an error.
    if (reactionTable.getRawData().empty()) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'table energy' but table is empty. This is probably an error");
    }

    // Figure out the table spacing
    LookupTable::Spacing tableSpacing;
    if (spacing == "uniform") {
      tableSpacing = LookupTable::Spacing::Uniform;
    }
    else if (spacing == "exponential") {
      tableSpacing = LookupTable::Spacing::Exponential;
    }
    else {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' but 'spacing' field = '").append(spacing).append("' which is not supported"));
    }

    // Format the table.
    reactionTable.truncate(minEnergy, maxEnergy, 0);
    reactionTable.prepareTable(0, numPoints, tableSpacing);

    // Check if we should dump the table to file so that users can debug.
    if (a_R.contains("dump")) {
      const std::string dumpFile = JsonChecks::get<std::string>(a_R["dump"], "dump");
      reactionTable.writeStructuredData(dumpFile);
    }

    // Now figure out the species whose energy determines the reaction rate. This MUST be a transport solver
    const bool isPlasma = this->isPlasmaSpecies(species);
    if (!isPlasma) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("and got 'table energy' for reaction rate but species '").append(species).append("' is not a plasma species"));
    }

    const int speciesIdx = m_cdrSpeciesMap.at(species);

    // Add the tabulated rate and identifier.
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::TableEnergy);
    setIndexedEntry(m_plasmaReactionTablesEnergy, a_reactionIndex, std::make_pair(speciesIdx, reactionTable));
  }
  else if (lookup == "functionEN expA") {
    if (!(a_R.contains("c1"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionEN expA' but field 'c1' is required but not specified");
}
    if (!(a_R.contains("c2"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionEN expA' but field 'c2' is required but not specified");
}
    if (!(a_R.contains("c3"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionEN expA' but field 'c3' is required but not specified");
}
    if (!(a_R.contains("c4"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionEN expA' but field 'c4' is required but not specified");
}
    if (!(a_R.contains("c5"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "and got 'functionEN expA' but field 'c5' is required but not specified");
}

    // Get the constants
    const Real c1 = JsonChecks::get<Real>(a_R["c1"], "c1");
    const Real c2 = JsonChecks::get<Real>(a_R["c2"], "c2");
    const Real c3 = JsonChecks::get<Real>(a_R["c3"], "c3");
    const Real c4 = JsonChecks::get<Real>(a_R["c4"], "c4");
    const Real c5 = JsonChecks::get<Real>(a_R["c5"], "c5");

    auto func = [c1, c2, c3, c4, c5](const Real a_E, const Real a_N) -> Real {
      return c1 * exp(-std::pow(c2 / (c3 + c4 * (a_E / (Units::Td * a_N))), c5));
    };

    // Add the function and identifier.
    setIndexedEntry(m_plasmaReactionLookup, a_reactionIndex, LookupMethod::FunctionEN);
    setIndexedEntry(m_plasmaReactionFunctionsEN, a_reactionIndex, func);
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(std::string{baseError}.append("but lookup = '").append(lookup).append("' is not recognized"));
  }
}

void
CdrPlasmaJSON::parsePlasmaReactionScaling(const int a_index, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionScaling()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionScaling()" << endl;
  }

  // clang-format off
  // TLDR: This routine tries to figure out how we should scale reactions. In general, reactions are scaled parametrically by a function f = f(E,x)
  //       where E is the electric field magnitude and x is the physical position. This is completely general, but there are many, many ways that
  //       such functions could be formed. Currently, we put these functions as one of the following:
  //
  //       f = s
  //         s -> scaling
  //
  //       f = s * pq/(p(x) + pq)
  //         s  -> scaling
  //         pq -> quenching pressure (in Pa)
  //
  //
  //       f = s * kr/(kr + kp + kq(N)) * nu * mu
  //          s  -> scaling
  //          kr -> radiation rate
  //          kp -> predissociation rate
  //          kq -> quenching rate
  //          nu -> photoionization efficiency
  //          mu -> excitation efficiency efficiency
  // clang-format on

  // This is the reaction name. We need it for debugging.
  const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
  const std::string baseError = "CdrPlasmaJSON::parsePlasmaReactionScaling for reaction '" + reaction + "' ";

  // Scaling factor for reaction.
  Real scale = 1.0;

  // Quenching pressure in case that is specified.
  Real pq = 0.0;

  // Stuff for when "photoionization" is specified.
  Real kr        = 0.0;
  Real kp        = 0.0;
  Real kqN       = 0.0;
  Real photoiEff = 0.0;
  Real exciteEff = 0.0;

  // Flags for determining how to scale the reaction.
  bool doPressureQuenching = false;
  bool doPhotoIonization   = false;

  // Get the scaling factor.
  if (a_R.contains("scale")) {
    scale = JsonChecks::get<Real>(a_R["scale"], "scale");
  }

  if (a_R.contains("quenching pressure")) {
    doPressureQuenching = true;

    pq = JsonChecks::get<Real>(a_R["quenching pressure"], "quenching pressure");
  }

  // Parse the photoionization field.
  if (a_R.contains("photoionization")) {
    const json& photoi = a_R["photoionization"];

    checkKeys(photoi, {"kr", "kp", "kq/N", "photoi eff", "excite eff"}, reaction + "/photoionization");

    // These fields are required.
    if (!(photoi.contains("kr"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "got 'photoionization' but field 'kr' is missing");
    }
    if (!(photoi.contains("kp"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "got 'photoionization' but field 'kp' is missing");
    }
    if (!(photoi.contains("kq/N"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "got 'photoionization' but field 'kq/N' is missing");
    }
    if (!(photoi.contains("photoi eff"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "got 'photoionization' but field 'photoi eff' is missing");
    }
    if (!(photoi.contains("excite eff"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + "got 'photoionization' but field 'excite eff' is missing");
    }

    kr        = JsonChecks::get<Real>(photoi["kr"], "photoionization/kr");
    kp        = JsonChecks::get<Real>(photoi["kp"], "photoionization/kp");
    kqN       = JsonChecks::get<Real>(photoi["kq/N"], "photoionization/kq/N");
    photoiEff = JsonChecks::get<Real>(photoi["photoi eff"], "photoionization/photoi eff");
    exciteEff = JsonChecks::get<Real>(photoi["excite eff"], "photoionization/excite eff");

    doPhotoIonization = true;
  }

  // This is the scaling function. It will be stored in m_plasmaReactionEfficiencies.
  FunctionEX func;

  // Now make ourselves a lambda that we can use for scaling the reactions.
  if (doPhotoIonization && doPressureQuenching) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      baseError + "- cannot specify both 'photoionization' and 'quenching pressure'");
  }
  else if (doPressureQuenching && !doPhotoIonization) {
    func = [scale, pq, p = this->m_gasPressure](const Real /*E*/, const RealVect& x) {
      return scale * pq / (pq + p(x));
    };
  }
  else if (!doPressureQuenching && doPhotoIonization) {
    func = [scale, kr, kp, kqN, photoiEff, exciteEff, &N = this->m_gasDensity](const Real /*E*/,
                                                                               const RealVect& x) -> Real {
      const Real kq = kqN * N(x);

      return scale * kr / (kr + kp + kq) * photoiEff * exciteEff;
    };
  }
  else {
    func = [scale](const Real /*E*/, const RealVect& /*x*/) -> Real {
      return scale;
    };
  }

  // Add it to the pile. A constant efficiency is also stored as a number, so that the function need not be called.
  const bool constantEfficiency = !doPressureQuenching && !doPhotoIonization;

  setIndexedEntry(m_plasmaReactionEfficiencies, a_index, func);
  setIndexedEntry(m_plasmaReactionConstantEfficiency, a_index, constantEfficiency);
  setIndexedEntry(m_plasmaReactionScales, a_index, constantEfficiency ? scale : 0.0);
}

void
CdrPlasmaJSON::parsePlasmaReactionPlot(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionPlot");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionPlot" << endl;
  }

  bool plot = false;

  if (a_R.contains("plot")) {
    plot = JsonChecks::get<bool>(a_R["plot"], "plot");
  }

  m_plasmaReactionPlot.emplace(a_reactionIndex, plot);
}

void
CdrPlasmaJSON::parsePlasmaReactionDescription(const int a_reactionIndex, const json& a_R, const std::string& a_wildcard)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionDescription");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionDescription" << endl;
  }

  // Reaction name.
  const std::string reactionString = JsonChecks::get<std::string>(a_R["reaction"], "reaction");

  // Determine if the reaction had a field "description". If it did, we will use that description in I/O files
  std::string description;
  if (a_R.contains("description")) {
    description = JsonChecks::get<std::string>(a_R["description"], "description");
  }
  else {
    description = reactionString;
  }

  // If the reaction string contained a wildcard, we append the description with the wildcard name.
  if (containsWildcard(reactionString)) {
    description = description + " " + a_wildcard;
  }

  m_plasmaReactionDescriptions.emplace(a_reactionIndex, description);
}

void
CdrPlasmaJSON::parsePlasmaReactionSoloviev(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionScaling");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionScaling" << endl;
  }

  // TLDR: This will look through reactions and check if we should use the Soloviev energy correction for LFA-based
  // models.
  if (a_R.contains("soloviev")) {

    const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
    const std::string baseError = "CdrPlasmaJSON::parsePlasmaReactionSoloviev for '" + reaction + "' ";

    const json& solo = a_R["soloviev"];

    checkKeys(solo, {"correction", "species"}, reaction + "/soloviev");

    if (!solo.contains("correction")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                           "but did not find field 'correction'");
    }
    if (!solo.contains("species")) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                           "but did not find field 'species'");
    }

    const auto correct = JsonChecks::get<bool>(solo["correction"], "soloviev/correction");
    const auto species = JsonChecks::get<std::string>(solo["species"], "soloviev/species");

    if (correct) {
      if (!isPlasmaSpecies(species)) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but '").append(species).append("' is not a plasma species"));
      }

      const int plasmaSpecies = m_cdrSpeciesMap.at(species);

      const bool isMobile    = m_cdrSpecies[plasmaSpecies]->isMobile();
      const bool isDiffusive = m_cdrSpecies[plasmaSpecies]->isDiffusive();

      if (!isMobile) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species  + '").append(species).append("' isn't mobile."));
      }
      if (!isDiffusive) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species  + '").append(species).append("' isn't diffusive."));
      }

      setIndexedEntry(m_plasmaReactionSolovievCorrection, a_reactionIndex, std::make_pair(true, plasmaSpecies));
    }
    else {
      setIndexedEntry(m_plasmaReactionSolovievCorrection, a_reactionIndex, std::make_pair(false, -1));
    }
  }
  else {
    setIndexedEntry(m_plasmaReactionSolovievCorrection, a_reactionIndex, std::make_pair(false, -1));
  }
}

void
CdrPlasmaJSON::parsePlasmaReactionEnergyLosses(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePlasmaReactionEnergyLosses()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePlasmaReactionEnergyLosses()" << endl;
  }

  std::list<std::pair<int, Real>> reactionEnergyLosses2;

  std::map<int, std::pair<ReactiveEnergyLoss, Real>> reactionEnergyLosses;

  // TLDR: This will look through reactions and check if we should use the Soloviev energy correction for LFA-based
  // models.
  if (a_R.contains("energy losses")) {

    const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
    const std::string baseError = "CdrPlasmaJSON::parsePlasmaReactionEnergyLosses for '" + reaction + "' ";

    for (const auto& energyLoss : a_R["energy losses"]) {
      checkKeys(energyLoss, {"species", "eV"}, reaction + "/energy losses");

      if (!energyLoss.contains("species")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                             "but did not find field 'species'");
      }
      if (!energyLoss.contains("eV")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "but did not find field 'eV'");
      }

      // Get the species name (string) and associated energy loss.
      const std::string speciesName = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(energyLoss["species"], "energy losses/species"));

      // It's an error if the species name is not in the list of plasma species, or if the user has specified an energy
      // solver as a plasma species.
      if (!(this->isPlasmaSpecies(speciesName))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is not a plasma species"));
      }
      const int speciesIndex = m_cdrSpeciesMap.at(speciesName);
      if (m_cdrIsEnergySolver[speciesIndex]) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is an energy solver"));
      }

      // It's also an error to specify the reactive energy loss twice. Make sure the species is not already in the list
      // of losses.
      if (reactionEnergyLosses.find(speciesIndex) != reactionEnergyLosses.end()) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}
            .append("but it's an error to specify a loss more than once (for species '")
            .append(speciesName)
            .append("')"));
      }

      // Now parse the energy loss. If the 'eV' field is a string then we check if we should add the average energy loss
      // or not.
      Real loss = 0.0;

      ReactiveEnergyLoss lossMethod;

      const auto& j = energyLoss["eV"];
      if (j.type() == json::value_t::string) {
        const std::string str = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
          JsonChecks::get<std::string>(energyLoss["eV"], "energy losses/eV"));

        if (str == "+mean" || str == "+avg") {
          lossMethod = ReactiveEnergyLoss::AddMean;
        }
        else if (str == "-mean" || str == "-avg") {
          lossMethod = ReactiveEnergyLoss::SubtractMean;
        }
        else if (str == "+direct") {
          lossMethod = ReactiveEnergyLoss::AddDirect;
        }
        else if (str == "-direct") {
          lossMethod = ReactiveEnergyLoss::SubtractDirect;
        }
        else {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            std::string{baseError}.append("and got 'eV' = '").append(str).append("', which is not supported"));
        }

        // In the reaction routines we will compute the loss/gain using the mean energy. I'm leaving the number as a
        // back door in case we ever want to use this number for scaling the mean energy loss.
        loss = 1.0;
      }
      else {
        lossMethod = ReactiveEnergyLoss::External;

        loss = JsonChecks::get<Real>(energyLoss["eV"], "energy losses/eV");
      }

      // Append energy losses to the list of losses, but ONLY if there is a corresponding energy solver for the
      // specified species. This allows us to ignore all energy losses for a species by just turning off energy
      // transport in the input script.
      if (m_cdrHasEnergySolver[speciesIndex]) {
        reactionEnergyLosses.emplace(speciesIndex, std::make_pair(lossMethod, loss));
      }
    }

    // If none if the species are associated with an energy solver, just ignore the entire thing.
    bool hasEnergySolver = false;
    for (const auto& p : reactionEnergyLosses) {
      if (m_cdrHasEnergySolver[p.first]) {
        hasEnergySolver = true;
      }
    }

    m_plasmaReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    setIndexedEntry(m_plasmaReactionHasEnergyLoss, a_reactionIndex, hasEnergySolver);
  }
  else {
    m_plasmaReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    setIndexedEntry(m_plasmaReactionHasEnergyLoss, a_reactionIndex, false);
  }
}

void
CdrPlasmaJSON::parsePhotoReactions()
{
  CH_TIME("CdrPlasmaJSON::parsePhotoReactions()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePhotoReactions()" << endl;
  }

  for (const auto& R : m_json["photo reactions"]) {
    if (!(R.contains("reaction"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        "CdrPlasmaJSON::parsePhotoReactions -- field 'reaction' is missing from one of the reactions");
    }

    const std::string reaction = trim(JsonChecks::get<std::string>(R["reaction"], "reaction"));

    checkKeys(R, {"reaction", "scale", "helmholtz", "energy losses"}, "photo reactions/" + reaction);

    std::vector<std::string> reactants;
    std::vector<std::string> products;

    // Index.
    const int reactionIndex = static_cast<int>(m_photoReactions.size());

    // Parse the reaction string.
    this->parseReactionString(reactants, products, reaction);

    // Ignore products on the right-hand side that are bracketed.
    std::vector<std::string> trimmedProducts;
    for (const auto& p : products) {
      if (!(isBracketed(p))) {
        trimmedProducts.emplace_back(p);
      }
    }

    // Ensure that the reaction string makes sense.
    this->sanctifyPhotoReaction(reactants, trimmedProducts, reaction);

    // Parse if we use Helmholtz reconstruction for this photoionization method.
    this->parsePhotoReactionScaling(reactionIndex, R);
    this->parsePhotoReactionEnergyLosses(reactionIndex, R);

    // Make the string-int encoding so we can encode the reaction properly. Then add the reaction to the pile.
    std::list<int> plasmaReactants;
    std::list<int> neutralReactants;
    std::list<int> photonReactants;
    std::list<int> plasmaProducts;
    std::list<int> neutralProducts;
    std::list<int> photonProducts;

    this->getReactionSpecies(plasmaReactants,
                             neutralReactants,
                             photonReactants,
                             plasmaProducts,
                             neutralProducts,
                             photonProducts,
                             reactants,
                             trimmedProducts);

    // Add the reaction to the pile.
    m_photoReactions.emplace_back(plasmaReactants, neutralReactants, photonReactants, plasmaProducts, neutralProducts);
  }
}

void
CdrPlasmaJSON::parsePhotoReactionScaling(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePhotoReactionScale");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePhotoReactionScale" << endl;
  }

  // clang-format off
  // TLDR: This routine tries to figure out how we should scale photo-reactions. In general, reactions are scaled parametrically by a function f = f(E,x)
  //       where E is the electric field magnitude and x is the physical position. This is completely general, but there are many, many ways that
  //       such functions could be formed. Currently, we put these functions as one of the following:
  //
  //       f = s
  //         s -> scaling
  //
  //       f = s * c * A * pX/(sqrt(3) * l)
  //         s  -> scaling
  //         c  -> Speed of light
  //         A  -> Helmholtz constants
  //         pX -> Partial pressure
  //         pq -> quenching pressure (in atm)
  // clang-format on

  // This is the reaction name. We need it for debugging.
  const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
  const std::string baseError = "CdrPlasmaJSON::parsePhotoReactionScaling for reaction '" + reaction + "' ";

  // Regular scale
  Real scale = 1.0;

  // Parameters for the Helmholtz reconstruction.
  Real helmholtzFactor = 0.0;
  bool doHelmholtz     = false;

  if (a_R.contains("scale")) {
    scale = JsonChecks::get<Real>(a_R["scale"], "scale");
  }

  if (a_R.contains("helmholtz")) {
    const json& helm = a_R["helmholtz"];

    checkKeys(helm, {"A", "lambda", "species"}, reaction + "/helmholtz");

    if (!(helm.contains("A"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'helmholtz' kappa but field 'A' is missing");
    }
    if (!(helm.contains("lambda"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'helmholtz' kappa but field 'lambda' is missing");
    }
    if (!(helm.contains("species"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'helmholtz' kappa but field 'neutral' is missing");
    }

    const auto A       = JsonChecks::get<Real>(helm["A"], "helmholtz/A");
    const auto lambda  = JsonChecks::get<Real>(helm["lambda"], "helmholtz/lambda");
    const auto neutral = JsonChecks::get<std::string>(helm["species"], "helmholtz/species");

    // Get the specified species and it's molar fraction.
    // Make sure that it's a neutral species.
    if (!(this->isNeutralSpecies(neutral))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        std::string{baseError}
          .append(" and got 'helmholtz' kappa but species '")
          .append(neutral)
          .append("' is not a neutral species"));
    }

    // Make the Helmholtz factor
    const Real molarFraction = m_neutralSpecies[m_neutralSpeciesMap.at(neutral)]->getMolarFraction();

    helmholtzFactor = (Units::c * A * molarFraction) / (sqrt(3.0) * lambda);

    doHelmholtz = true;
  }

  // Make the function object that we scale with.
  FunctionEX func;

  if (doHelmholtz) {
    func = [scale, helmholtzFactor, &p = this->m_gasPressure](const Real /*E*/, const RealVect& x) {
      return scale * helmholtzFactor * p(x);
    };
  }
  else {
    func = [scale](const Real /*E*/, const RealVect& /*x*/) {
      return scale;
    };
  }

  m_photoReactionEfficiencies.emplace(a_reactionIndex, func);
  m_photoReactionUseHelmholtz.emplace(a_reactionIndex, doHelmholtz);
}

void
CdrPlasmaJSON::parsePhotoReactionEnergyLosses(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parsePhotoReactionEnergyLosses()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parsePhotoReactionEnergyLosses()" << endl;
  }

  std::list<std::pair<int, Real>> reactionEnergyLosses;

  // TLDR: This will look through reactions and check if we should use the Soloviev energy correction for LFA-based
  // models.
  if (a_R.contains("energy losses")) {

    const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
    const std::string baseError = "CdrPlasmaJSON::parsePhotoReactionEnergyLosses for '" + reaction + "' ";

    for (const auto& energyLoss : a_R["energy losses"]) {
      checkKeys(energyLoss, {"species", "eV"}, reaction + "/energy losses");

      if (!energyLoss.contains("species")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                             "but did not find field 'species'");
      }
      if (!energyLoss.contains("eV")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "but did not find field 'eV'");
      }

      // Get the species name (string) and associated energy loss.
      const std::string speciesName = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(energyLoss["species"], "energy losses/species"));
      const Real loss = JsonChecks::get<Real>(energyLoss["eV"], "energy losses/eV");

      // It's an error if the species name is not in the list of plasma species.
      if (!(this->isPlasmaSpecies(speciesName))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is not a plasma species"));
      }

      // Get the species index, and make sure the specified species is not an energy solver.
      const int speciesIndex = m_cdrSpeciesMap.at(speciesName);
      if (m_cdrIsEnergySolver[speciesIndex]) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is an energy solver"));
      }

      // Append energy losses to the list of losses, but ONLY if there is a corresponding energy solver for the
      // specified species. This allows us to ignore all energy losses for a species by just turning off energy
      // transport in the input script.
      if (m_cdrHasEnergySolver[speciesIndex]) {
        reactionEnergyLosses.emplace_back(speciesIndex, loss);
      }
    }

    // If none if the species are associated with an energy solver, just ignore the entire thing.
    bool hasEnergySolver = false;
    for (const auto& p : reactionEnergyLosses) {
      if (m_cdrHasEnergySolver[p.first]) {
        hasEnergySolver = true;
      }
    }

    m_photoReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_photoReactionHasEnergyLoss.emplace(a_reactionIndex, hasEnergySolver);
  }
  else {
    m_photoReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_photoReactionHasEnergyLoss.emplace(a_reactionIndex, false);
  }
}

void
CdrPlasmaJSON::parseElectrodeReactions()
{
  CH_TIME("CdrPlasmaJSON::parseElectrodeReactions()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseElectrodeReactions()" << endl;
  }

  // For all our species, set the extrap BC flag to 'false'. Specifying reactions to be 'extrap' is equivalent
  // to adding an extrapolated influx to the species.
  for (const auto& m : m_cdrSpeciesMap) {
    m_electrodeExtrapBC.emplace(m.second, false);
  }

  // Check if our JSON file contains the electrode reactions flag.
  if (m_json.contains("electrode reactions")) {
    const json& electrodeReactions = m_json["electrode reactions"];

    // Base error used when parsing the reactions
    const std::string baseError = "CdrPlasmaJSON::parseElectrodeReactions ";

    // Iterate through the reactions.
    for (const auto& electrodeReaction : electrodeReactions) {

      // Get the reaction string
      if (!(electrodeReaction.contains("reaction"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "- found 'electrode reactions' but field 'reaction' was not specified");
      }
      const std::string reaction = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(electrodeReaction["reaction"], "reaction"));

      checkKeys(electrodeReaction,
                {"reaction", "@", "lookup", "value", "scale", "energy losses"},
                "electrode reactions/" + reaction);

      // Parse the reaction string so we get a list of reactants and products
      std::vector<std::string> reactants;
      std::vector<std::string> products;

      this->parseReactionString(reactants, products, reaction);

      // Electrode reactions can contain wildcards -- if the current reaction contains a wildcard
      // we create a list of more reactions.
      const auto reactionSets = this->parseReactionWildcards(reactants, products, electrodeReaction);

      // Define special case. If the right-hand side is just 'extrap', we enable m_electrodeExtrapBC for
      // the specified species.
      const bool specialCase1 = products.size() == 1 &&
                                ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(products.front()) == "extrap";

      // Go through cases.
      if (specialCase1) { // Enable m_electrodeExtrapBC for the specified species.

        // Go through the reaction set. We should make sure reactants and products make sense, but our 'extrap' keyword
        // doesn't belong in the list of species so just do a clearout of the products.
        for (const auto& curReaction : reactionSets) {
          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts;

          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          for (const auto& reactant : curReactants) {
            m_electrodeExtrapBC.at(m_cdrSpeciesMap.at(reactant)) = true;
          }
        }
      }
      else { // Normal code.

        // Get the lookup string
        if (!(electrodeReaction.contains("lookup"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "- found 'electrode reactions' but field 'lookup' was not specified");
        }

        // Go through all the reactions now.
        for (const auto& curReaction : reactionSets) {

          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts  = std::get<2>(curReaction);

          // Sanctify the reaction -- make sure that all left-hand side and right-hand side species make sense.
          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          // This is the reaction index for the current index. The reaction we are currently
          // dealing with is put in m_electrodeReactions[reactionIndex].
          const int reactionIndex = static_cast<int>(m_electrodeReactions.size());

          // Parse the scaling factor for the electrode surface reaction
          this->parseElectrodeReactionRate(reactionIndex, electrodeReaction);
          this->parseElectrodeReactionScaling(reactionIndex, electrodeReaction);
          this->parseElectrodeReactionEnergyLosses(reactionIndex, electrodeReaction);

          // Make the string-int encoding so we can encode the reaction properly. Then add the reaction to the pile.
          std::list<int> plasmaReactants;
          std::list<int> neutralReactants;
          std::list<int> photonReactants;
          std::list<int> plasmaProducts;
          std::list<int> neutralProducts;
          std::list<int> photonProducts;

          this->getReactionSpecies(plasmaReactants,
                                   neutralReactants,
                                   photonReactants,
                                   plasmaProducts,
                                   neutralProducts,
                                   photonProducts,
                                   curReactants,
                                   curProducts);

          // Now create the reaction -- note that surface reactions support both plasma species and photon species on
          // the left hand side of the reaction.
          m_electrodeReactions.emplace_back(plasmaReactants, photonReactants, plasmaProducts);
        }
      }
    }
  }
}

void
CdrPlasmaJSON::parseElectrodeReactionRate(const int a_reactionIndex, const json& a_reactionJSON)
{
  CH_TIME("CdrPlasmaJSON::parseElectrodeReactionRate()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseElectrodeReactionRate()" << endl;
  }

  // This is the reaction string -- we happen to know that, if we make it to this code, it exists.
  const std::string reaction = trim(JsonChecks::get<std::string>(a_reactionJSON["reaction"], "reaction"));

  // Create a basic error message for error handling.
  const std::string baseError = "CdrPlasmaJSON::parseElectrodeReactionRate for reaction '" + reaction + "' ";

  // We MUST have a field lookup because it determines how we compute the efficiencies for surface reactions.
  if (!(a_reactionJSON.contains("lookup"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                         "but field 'lookup' was not specified");
  }

  // Get the lookup method
  const std::string lookup = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
    JsonChecks::get<std::string>(a_reactionJSON["lookup"], "lookup"));

  // Now go through the various rate-computation methods and populated the
  // relevant data holders.
  if (lookup == "constant") {
    // If using a constant emission rate, we must get the field 'value'.

    if (!(a_reactionJSON.contains("value"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'constant' lookup but field 'value' is missing");
    }

    const Real rate = JsonChecks::get<Real>(a_reactionJSON["value"], "value");

    // Add the constant reaction rate to the appropriate data holder.
    m_electrodeReactionLookup.emplace(a_reactionIndex, LookupMethod::Constant);
    m_electrodeReactionConstants.emplace(a_reactionIndex, rate);
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{baseError}.append("but lookup specification '").append(lookup).append("' is not supported"));
  }
}

void
CdrPlasmaJSON::parseElectrodeReactionScaling(const int a_reactionIndex, const json& a_reactionJSON)
{
  CH_TIME("CdrPlasmaJSON::parseElectrodeReactionScaling()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseElectrodeReactionScaling()" << endl;
  }

  Real scale = 1.0;
  if (a_reactionJSON.contains("scale")) {
    scale = JsonChecks::get<Real>(a_reactionJSON["scale"], "scale");
  }

  // Create a function = scale everywhere. Extensions to scaling of more generic types of surface
  // reactions can be done by expanding this routine.
  auto func = [scale](const Real /*E*/, const RealVect& /*x*/) -> Real {
    return scale;
  };

  // Add it to the pile.
  m_electrodeReactionEfficiencies.emplace(a_reactionIndex, func);
}

void
CdrPlasmaJSON::parseElectrodeReactionEnergyLosses(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parseElectrodeReactionEnergyLosses()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseElectrodeReactionEnergyLosses()" << endl;
  }

  std::list<std::pair<int, Real>> reactionEnergyLosses;

  // TLDR: This will look through reactions and check if we should use the Soloviev energy correction for LFA-based
  // models.
  if (a_R.contains("energy losses")) {

    const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
    const std::string baseError = "CdrPlasmaJSON::parseElectrodeReactionEnergyLosses for '" + reaction + "' ";

    for (const auto& energyLoss : a_R["energy losses"]) {
      checkKeys(energyLoss, {"species", "eV"}, reaction + "/energy losses");

      if (!energyLoss.contains("species")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                             "but did not find field 'species'");
      }
      if (!energyLoss.contains("eV")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "but did not find field 'eV'");
      }

      // Get the species name (string) and associated energy loss.
      const std::string speciesName = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(energyLoss["species"], "energy losses/species"));
      const Real loss = JsonChecks::get<Real>(energyLoss["eV"], "energy losses/eV");

      // It's an error if the species name is not in the list of plasma species.
      if (!(this->isPlasmaSpecies(speciesName))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is not a plasma species"));
      }

      // Get the species index, and make sure the specified species is not an energy solver.
      const int speciesIndex = m_cdrSpeciesMap.at(speciesName);
      if (m_cdrIsEnergySolver[speciesIndex]) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is an energy solver"));
      }

      // Append energy losses to the list of losses, but ONLY if there is a corresponding energy solver for the
      // specified species. This allows us to ignore all energy losses for a species by just turning off energy
      // transport in the input script.
      if (m_cdrHasEnergySolver[speciesIndex]) {
        reactionEnergyLosses.emplace_back(speciesIndex, loss);
      }
    }

    // If none if the species are associated with an energy solver, just ignore the entire thing.
    bool hasEnergySolver = false;
    for (const auto& p : reactionEnergyLosses) {
      if (m_cdrHasEnergySolver[p.first]) {
        hasEnergySolver = true;
      }
    }

    m_electrodeReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_electrodeReactionHasEnergyLoss.emplace(a_reactionIndex, hasEnergySolver);
  }
  else {
    m_electrodeReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_electrodeReactionHasEnergyLoss.emplace(a_reactionIndex, false);
  }
}

void
CdrPlasmaJSON::parseDielectricReactions()
{
  CH_TIME("CdrPlasmaJSON::parseDielectricReactions()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDielectricReactions()" << endl;
  }

  // For all our species, set the extrap BC flag to 'false'. Specifying reactions to be 'extrap' is equivalent
  // to adding an extrapolated influx to the species.
  for (const auto& m : m_cdrSpeciesMap) {
    m_dielectricExtrapBC.emplace(m.second, false);
  }

  // Check if our JSON f
  if (m_json.contains("dielectric reactions")) {
    const json& dielectricReactions = m_json["dielectric reactions"];

    // Base error used when parsing the reactions
    const std::string baseError = "CdrPlasmaJSON::parseDielectricReactions ";

    // Iterate through the reactions.
    for (const auto& dielectricReaction : dielectricReactions) {

      // Get the reaction string
      if (!(dielectricReaction.contains("reaction"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + "- found 'dielectric reactions' but field 'reaction' was not specified");
      }
      const std::string reaction = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(dielectricReaction["reaction"], "reaction"));

      checkKeys(dielectricReaction,
                {"reaction", "@", "lookup", "value", "scale", "energy losses"},
                "dielectric reactions/" + reaction);

      // Parse the reaction string so we get a list of reactants and products
      std::vector<std::string> reactants;
      std::vector<std::string> products;

      this->parseReactionString(reactants, products, reaction);

      // Dielectric reactions can contain wildcards -- if the current reaction contains a wildcard
      // we create a list of more reactions.
      const auto reactionSets = this->parseReactionWildcards(reactants, products, dielectricReaction);

      // Define special case. If the right-hand side just 'extrap', we enable m_dielectricExtrapBC for
      // the specified species.
      const bool specialCase1 = products.size() == 1 &&
                                ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(products.front()) == "extrap";

      // Go through cases.
      if (specialCase1) {

        // Go through the reaction set. We should make sure reactants and products make sense, but our 'extrap' keyword
        // doesn't belong in the list of species so just do a clearout of the products.
        for (const auto& curReaction : reactionSets) {
          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts;

          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          for (const auto& reactant : curReactants) {
            m_dielectricExtrapBC.at(m_cdrSpeciesMap.at(reactant)) = true;
          }
        }
      }
      else { // Normal code

        // Get the lookup string
        if (!(dielectricReaction.contains("lookup"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + "- found 'dielectric reactions' but field 'lookup' was not specified");
        }

        // Go through all the reactions now.
        for (const auto& curReaction : reactionSets) {

          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts  = std::get<2>(curReaction);

          // Sanctify the reaction -- make sure that all left-hand side and right-hand side species make sense.
          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          // This is the reaction index for the current index. The reaction we are currently
          // dealing with is put in m_plasmaReactions[reactionIdex].
          const int reactionIndex = static_cast<int>(m_dielectricReactions.size());

          // Parse the scaling factor for the dielectric surface reaction
          this->parseDielectricReactionRate(reactionIndex, dielectricReaction);
          this->parseDielectricReactionScaling(reactionIndex, dielectricReaction);
          this->parseDielectricReactionEnergyLosses(reactionIndex, dielectricReaction);

          // Make the string-int encoding so we can encode the reaction properly. Then add the reaction to the pile.
          std::list<int> plasmaReactants;
          std::list<int> neutralReactants;
          std::list<int> photonReactants;
          std::list<int> plasmaProducts;
          std::list<int> neutralProducts;
          std::list<int> photonProducts;

          this->getReactionSpecies(plasmaReactants,
                                   neutralReactants,
                                   photonReactants,
                                   plasmaProducts,
                                   neutralProducts,
                                   photonProducts,
                                   curReactants,
                                   curProducts);

          // Now create the reaction -- note that surface reactions support both plasma species and photon species on
          // the left hand side of the reaction.
          m_dielectricReactions.emplace_back(plasmaReactants, photonReactants, plasmaProducts);
        }
      }
    }
  }
}

void
CdrPlasmaJSON::parseDielectricReactionRate(const int a_reactionIndex, const json& a_reactionJSON)
{
  CH_TIME("CdrPlasmaJSON::parseDielectricReactionRate()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDielectricReactionRate()" << endl;
  }

  // This is the reaction string -- we happen to know that, if we make it to this code, it exists.
  const std::string reaction = trim(JsonChecks::get<std::string>(a_reactionJSON["reaction"], "reaction"));

  // Create a basic error message for error handling.
  const std::string baseError = "CdrPlasmaJSON::parseDielectricReactionRate for reaction '" + reaction + "' ";

  // We MUST have a field lookup because it determines how we compute the efficiencies for surface reactions.
  if (!(a_reactionJSON.contains("lookup"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                         "but field 'lookup' was not specified");
  }

  // Get the lookup method
  const std::string lookup = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
    JsonChecks::get<std::string>(a_reactionJSON["lookup"], "lookup"));

  // Now go through the various rate-computation methods and populated the
  // relevant data holders.
  if (lookup == "constant") {
    // If using a constant emission rate, we must get the field 'value'.

    if (!(a_reactionJSON.contains("value"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'constant' lookup but field 'value' is missing");
    }

    const Real rate = JsonChecks::get<Real>(a_reactionJSON["value"], "value");

    // Add the constant reaction rate to the appropriate data holder.
    m_dielectricReactionLookup.emplace(a_reactionIndex, LookupMethod::Constant);
    m_dielectricReactionConstants.emplace(a_reactionIndex, rate);
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{baseError}.append("but lookup specification '").append(lookup).append("' is not supported"));
  }
}

void
CdrPlasmaJSON::parseDielectricReactionScaling(const int a_reactionIndex, const json& a_reactionJSON)
{
  CH_TIME("CdrPlasmaJSON::parseDielectricReactionScaling()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDielectricReactionScaling()" << endl;
  }

  Real scale = 1.0;
  if (a_reactionJSON.contains("scale")) {
    scale = JsonChecks::get<Real>(a_reactionJSON["scale"], "scale");
  }

  // Create a function = scale everywhere. Extensions to scaling of more generic types of surface
  // reactions can be done by expanding this routine.
  auto func = [scale](const Real /*E*/, const RealVect& /*x*/) -> Real {
    return scale;
  };

  // Add it to the pile.
  m_dielectricReactionEfficiencies.emplace(a_reactionIndex, func);
}

void
CdrPlasmaJSON::parseDomainReactions()
{
  CH_TIME("CdrPlasmaJSON::parseDomainReactions()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDomainReactions()" << endl;
  }

  // For all our species, set the extrap BC flag to 'false'. Specifying reactions to be 'extrap' is equivalent
  // to adding an extrapolated influx to the species.

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      for (const auto& m : m_cdrSpeciesMap) {
        m_domainExtrapBC.emplace(std::make_tuple(dir, sit(), m.second), false);
      }
    }
  }

  // Populate the map for each dir-side
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      m_domainReactions.emplace(std::make_pair(dir, sit()), std::vector<CdrPlasmaSurfaceReactionJSON>());
    }
  }

  // Check if JSON file contains domain reactions
  if (m_json.contains("domain reactions")) {
    const json& domainReactions = m_json["domain reactions"];

    // Base error when parsing the reactions
    const std::string baseError = "CdrPlasmaJSON::parseDomainReactions ";

    // const std::map<char, int> dirMap{{'x', 0}, {'y', 1}, {'z', 2}};
    // const std::map<std::string, Side::LoHiSide> sideMap{{"lo", Side::Lo}, {"hi", Side::Hi}};

    // Iterate through the reactions
    for (const auto& domainReaction : domainReactions) {

      // These fields are required
      if (!(domainReaction.contains("reaction"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + " - found 'domain reactions' but field 'reaction' was not specified");
      }
      if (!(domainReaction.contains("side"))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          baseError + " - found 'domain reactions' but field 'side' was not specified");
      }

      // Get the reaction string and sides
      const std::string reaction = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(domainReaction["reaction"], "reaction"));

      checkKeys(domainReaction, {"reaction", "@", "lookup", "value", "scale", "side"}, "domain reactions/" + reaction);
      const std::vector<std::string> sides = JsonChecks::get<std::vector<std::string>>(domainReaction["side"], "side");

      // Parse the reaction string so we get a list of reactants and products
      std::vector<std::string> reactants;
      std::vector<std::string> products;
      this->parseReactionString(reactants, products, reaction);

      // Domain reactions can contain wildcards -- if the current reaction contains a wildcard
      // we create a list of more reactions.
      const auto reactionSets = this->parseReactionWildcards(reactants, products, domainReaction);

      // Define special case. If the right-hand side is just "extrap" then the specified species influx will
      // be extrapolated from the interior.
      const bool specialCase1 = products.size() == 1 &&
                                ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(products.front()) == "extrap";

      // Go through cases.
      if (specialCase1) { // Enable m_domainExtrapBC for the specified species and sides.

        // Go through reactants and then specify that we should use an extrapolated condition on the specified species
        // and dir-side.
        for (const auto& curReaction : reactionSets) {

          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts;

          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          // Go through the reactants and sides and set the extrapolated BC to true wherever appropriate.
          for (const auto& reactant : curReactants) {
            for (std::string dirSide : sides) {

              dirSide = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(dirSide);

              const int            dir     = m_dirCharToInt.at(dirSide.at(0));
              const Side::LoHiSide side    = m_sideStringToSide.at(dirSide.substr(2, 2));
              const int            species = m_cdrSpeciesMap.at(reactant);

              m_domainExtrapBC.at(std::make_tuple(dir, side, species)) = true;
            }
          }
        }
      }
      else { // "Normal" code

        // Create vector for temporary storage of reactions
        std::vector<CdrPlasmaSurfaceReactionJSON> domainReactionsVec;

        // Get reaction lookup string
        if (!(domainReaction.contains("lookup"))) {
          ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
            baseError + " - found 'domain reactions' but field 'lookup' was not specified");
        }

        // Go through reaction sets.
        for (const auto& curReaction : reactionSets) {
          const std::vector<std::string> curReactants = std::get<1>(curReaction);
          const std::vector<std::string> curProducts  = std::get<2>(curReaction);

          // Sanctify the reaction -- make sure that all left-hand side and right-hand side species make sense
          this->sanctifySurfaceReaction(curReactants, curProducts, reaction);

          // This is the reaction index for the current index. The reaction we are currently
          // dealing with is put in domainReactionsVec[reactionIndex]
          const int reactionIndex = static_cast<int>(domainReactionsVec.size());

          // Parse the scaling factor for the electrode surface reaction
          this->parseDomainReactionRate(reactionIndex, domainReaction, sides);
          this->parseDomainReactionScaling(reactionIndex, domainReaction, sides);

          // Make the string-int encoding so we can encode the reaction properly. Then add the reaction to the pile.
          std::list<int> plasmaReactants;
          std::list<int> neutralReactants;
          std::list<int> photonReactants;
          std::list<int> plasmaProducts;
          std::list<int> neutralProducts;
          std::list<int> photonProducts;

          this->getReactionSpecies(plasmaReactants,
                                   neutralReactants,
                                   photonReactants,
                                   plasmaProducts,
                                   neutralProducts,
                                   photonProducts,
                                   curReactants,
                                   curProducts);

          // Now create the reaction -- note that the surface reactions support both plasma species and photon species
          // on the left hand side of the reaction
          domainReactionsVec.emplace_back(plasmaReactants, photonReactants, plasmaProducts);
        }

        // Add this reaction to all the specified sides.
        for (std::string curSide : sides) {
          // Create an int, Side::LoHiSide pair of dir, side for the m_domainReactions-map
          curSide                                = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(curSide);
          std::pair<int, Side::LoHiSide> curPair = std::make_pair(m_dirCharToInt.at(curSide.at(0)),
                                                                  m_sideStringToSide.at(curSide.substr(2, 2)));

          std::vector<CdrPlasmaSurfaceReactionJSON>& reactions = m_domainReactions.at(curPair);
          reactions.insert(std::end(reactions), std::begin(domainReactionsVec), std::end(domainReactionsVec));
        }
      }
    }
  }
}

void
CdrPlasmaJSON::parseDomainReactionRate(const int                       a_reactionIndex,
                                       const json&                     a_reactionJSON,
                                       const std::vector<std::string>& a_sides)
{
  CH_TIME("CdrPlasmaJSON::parseDomainReactionRate()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDomainReactionRate()" << endl;
  }

  // This is the reaction string -- it exists if we make it to this code (we know this based on tests earlier in the
  // code)
  const std::string reaction = trim(JsonChecks::get<std::string>(a_reactionJSON["reaction"], "reaction"));

  // Create a basic error message for error handling
  const std::string baseError = "CdrPlasmaJSON::parseDomainReactionRate for reaction '" + reaction + "' ";

  // We MUST have a field lookup because it determines how we compute the efficiencies for surface reactions
  if (!(a_reactionJSON.contains("lookup"))) {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                         "but field 'lookup' was not specified");
  }

  // Get the lookup method
  const std::string lookup = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
    JsonChecks::get<std::string>(a_reactionJSON["lookup"], "lookup"));

  // Now go through the various rate-computation methods and fill the relevant containers
  if (lookup == "constant") {
    // If using a constant emission rate, we must get the field 'value'
    if (!(a_reactionJSON.contains("value"))) {
      ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
        baseError + " and got 'constant' lookup but field 'value' is missing");
    }

    const Real rate = JsonChecks::get<Real>(a_reactionJSON["value"], "value");

    for (std::string curSide : a_sides) {
      // Create an int, Side::LoHiSide pair of dir, side for the m_domainReactionLookup- and
      // m_domainReactionConstants-map
      curSide                                = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(curSide);
      std::pair<int, Side::LoHiSide> curPair = std::make_pair(m_dirCharToInt.at(curSide.at(0)),
                                                              m_sideStringToSide.at(curSide.substr(2, 2)));

      // Duplicated inputs are not handled here (they are handled in CdrPlasmaJSON::parseDomainReactions() )
      // Add the constant reaction rate to the appropriate container
      m_domainReactionLookup[curPair].emplace(a_reactionIndex, LookupMethod::Constant);
      m_domainReactionConstants[curPair].emplace(a_reactionIndex, rate);
    }
  }
  else {
    ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
      std::string{baseError}.append("but lookup specification '").append(lookup).append("' is not supported"));
  }
}

void
CdrPlasmaJSON::parseDomainReactionScaling(const int                       a_reactionIndex,
                                          const json&                     a_reactionJSON,
                                          const std::vector<std::string>& a_sides)
{
  CH_TIME("CdrPlasmaJSON::parseDomainReactionScaling()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDomainReactionScaling()" << endl;
  }

  Real scale = 1.0;
  if (a_reactionJSON.contains("scale")) {
    scale = JsonChecks::get<Real>(a_reactionJSON["scale"], "scale");
  }

  // Create a function = scale everywhere. Extensions to scaling of more generic types of surface
  // reactions can be done by expanding this routine.
  auto func = [scale](const Real /*E*/, const RealVect& /*x*/) -> Real {
    return scale;
  };

  for (std::string curSide : a_sides) {
    // Create an int, Side::LoHiSide pair of dir, side for the m_domainReactionLookup- and m_domainReactionConstants-map
    curSide                                = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(curSide);
    std::pair<int, Side::LoHiSide> curPair = std::make_pair(m_dirCharToInt.at(curSide.at(0)),
                                                            m_sideStringToSide.at(curSide.substr(2, 2)));

    // Duplicated inputs are not handled here (they are handled in CdrPlasmaJSON::parseDomainReactions() )
    // Add to the pile
    m_domainReactionEfficiencies[curPair].emplace(a_reactionIndex, func);
  }
}

int
CdrPlasmaJSON::getNumberOfPlotVariables() const
{
  int ret = 0;

  // one energy per species with an energy solver
  for (const bool hasEnergySolver : m_cdrHasEnergySolver) {
    if (hasEnergySolver) {
      ret++;
    }
  }

  if (m_plotGas) {
    ret += 3;
  }

  for (const auto& m : m_plasmaReactionPlot) {
    if (m.second) {
      ret++;
    }
  }

  if (m_plotAlpha) {
    ret++;
  }

  if (m_plotEta) {
    ret++;
  }

  return ret;
}

void
CdrPlasmaJSON::parseDielectricReactionEnergyLosses(const int a_reactionIndex, const json& a_R)
{
  CH_TIME("CdrPlasmaJSON::parseDielectricReactionEnergyLosses()");
  if (m_verbose) {
    pout() << "CdrPlasmaJSON::parseDielectricReactionEnergyLosses()" << endl;
  }

  std::list<std::pair<int, Real>> reactionEnergyLosses;

  // TLDR: This will look through reactions and check if we should use the Soloviev energy correction for LFA-based
  // models.
  if (a_R.contains("energy losses")) {

    const std::string reaction  = JsonChecks::get<std::string>(a_R["reaction"], "reaction");
    const std::string baseError = "CdrPlasmaJSON::parseDielectricReactionEnergyLosses for '" + reaction + "' ";

    for (const auto& energyLoss : a_R["energy losses"]) {
      checkKeys(energyLoss, {"species", "eV"}, reaction + "/energy losses");

      if (!energyLoss.contains("species")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError +
                                                                             "but did not find field 'species'");
      }
      if (!energyLoss.contains("eV")) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(baseError + "but did not find field 'eV'");
      }

      // Get the species name (string) and associated energy loss.
      const std::string speciesName = ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::trim(
        JsonChecks::get<std::string>(energyLoss["species"], "energy losses/species"));
      const Real loss = JsonChecks::get<Real>(energyLoss["eV"], "energy losses/eV");

      // It's an error if the species name is not in the list of plasma species.
      if (!(this->isPlasmaSpecies(speciesName))) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is not a plasma species"));
      }

      // Get the species index, and make sure the specified species is not an energy solver.
      const int speciesIndex = m_cdrSpeciesMap.at(speciesName);
      if (m_cdrIsEnergySolver[speciesIndex]) {
        ChomboDischarge::Physics::CdrPlasma::CdrPlasmaJSON::throwParserError(
          std::string{baseError}.append("but species '").append(speciesName).append("' is an energy solver"));
      }

      // Append energy losses to the list of losses, but ONLY if there is a corresponding energy solver for the
      // specified species. This allows us to ignore all energy losses for a species by just turning off energy
      // transport in the input script.
      if (m_cdrHasEnergySolver[speciesIndex]) {
        reactionEnergyLosses.emplace_back(speciesIndex, loss);
      }
    }

    // If none if the species are associated with an energy solver, just ignore the entire thing.
    bool hasEnergySolver = false;
    for (const auto& p : reactionEnergyLosses) {
      if (m_cdrHasEnergySolver[p.first]) {
        hasEnergySolver = true;
      }
    }

    m_dielectricReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_dielectricReactionHasEnergyLoss.emplace(a_reactionIndex, hasEnergySolver);
  }
  else {
    m_dielectricReactionEnergyLosses.emplace(a_reactionIndex, reactionEnergyLosses);
    m_dielectricReactionHasEnergyLoss.emplace(a_reactionIndex, false);
  }
}

Vector<std::string>
CdrPlasmaJSON::getPlotVariableNames() const
{
  Vector<std::string> ret(0);

  // If using the LEA, the energy of each species should be plotted as well.
  for (int solverIndex = 0; solverIndex < static_cast<int>(m_cdrHasEnergySolver.size()); solverIndex++) {
    const bool hasEnergySolver = m_cdrHasEnergySolver[solverIndex];

    if (hasEnergySolver) {
      const RefCountedPtr<CdrSpecies>& species = m_cdrSpecies[solverIndex];
      ret.push_back(species->getName() + " energy");
    }
  }

  if (m_plotGas) {
    ret.push_back("gas pressure");
    ret.push_back("gas temperature");
    ret.push_back("gas number density");
  }

  for (const auto& m : m_plasmaReactionPlot) {
    if (m.second) {
      ret.push_back(m_plasmaReactionDescriptions.at(m.first));
    }
  }

  if (m_plotAlpha) {
    ret.push_back("Townsend ionization coefficient");
  }

  if (m_plotEta) {
    ret.push_back("Townsend attachment coefficient");
  }

  return ret;
}

void
CdrPlasmaJSON::getPlotVariables(Vector<Real>&           a_plotVariables,
                                const Vector<Real>&     a_cdrDensities,
                                const Vector<RealVect>& a_cdrGradients,
                                const Vector<Real>& /*a_rteDensities*/,
                                const RealVect& a_E,
                                const RealVect& a_pos,
                                const RealVect& /*a_dx*/,
                                const Real /*a_dt*/,
                                const Real a_time,
                                const Real /*a_kappa*/) const noexcept
{
  CH_assert(a_plotVariables.size() == this->getNumberOfPlotVariables());

  int k = 0;

  // God how I hate the Chombo Vector.
  const std::vector<Real>&     cdrDensities = ((Vector<Real>&)a_cdrDensities).stdVector();
  const std::vector<RealVect>& cdrGradients = ((Vector<RealVect>&)a_cdrGradients).stdVector();

  // Electric field and reduce electric field.
  const Real E   = a_E.vectorLength();
  const Real N   = m_gasDensity(a_pos);
  const Real Etd = (E / (N * Units::Td));

  // These may or may not be needed.
  thread_local std::vector<Real> cdrMobilities;
  thread_local std::vector<Real> cdrDiffusionCoefficients;
  thread_local std::vector<Real> cdrTemperatures;
  thread_local std::vector<Real> cdrEnergies;

  cdrMobilities.resize(m_numCdrSpecies);
  cdrDiffusionCoefficients.resize(m_numCdrSpecies);
  cdrTemperatures.resize(m_numCdrSpecies);
  cdrEnergies.resize(m_numCdrSpecies);

  this->computePlasmaSpeciesEnergies(cdrEnergies, a_pos, Etd, cdrDensities);
  this->computePlasmaSpeciesTemperatures(cdrTemperatures, cdrEnergies);
  this->computePlasmaSpeciesMobilities(cdrMobilities, a_pos, E, N, Etd, cdrEnergies);
  this->computePlasmaSpeciesDiffusion(cdrDiffusionCoefficients, a_pos, E, N, Etd, cdrEnergies);

  thread_local std::vector<Real> rateCoefficients;

  rateCoefficients.resize(m_plasmaReactions.size());

  this->computePlasmaReactionCoefficients(rateCoefficients, a_pos, E, N, Etd);

  // Townsend ionization and attachment coefficients. May or may not be used.
  const Real alpha = this->computeAlpha(E, a_pos);
  const Real eta   = this->computeEta(E, a_pos);

  // If using the LEA, the energy of each species should be plotted as well.
  for (int solverIndex = 0; solverIndex < static_cast<int>(m_cdrHasEnergySolver.size()); solverIndex++) {
    const bool hasEnergySolver = m_cdrHasEnergySolver[solverIndex];

    if (hasEnergySolver) {
      a_plotVariables[k++] = cdrEnergies[solverIndex];
    }
  }

  // Plot the gas data.
  if (m_plotGas) {
    a_plotVariables[k++] = m_gasPressure(a_pos);
    a_plotVariables[k++] = m_gasTemperature(a_pos);
    a_plotVariables[k++] = m_gasDensity(a_pos);
  }

  for (const auto& m : m_plasmaReactionPlot) {
    if (m.second) {
      const int reactionIndex = m.first;

      // Compute the reaction rate for the current reaction.
      const Real rate = this->computePlasmaReactionRate(reactionIndex,
                                                        rateCoefficients,
                                                        cdrDensities,
                                                        cdrMobilities,
                                                        cdrDiffusionCoefficients,
                                                        cdrTemperatures,
                                                        cdrEnergies,
                                                        cdrGradients,
                                                        a_pos,
                                                        a_E,
                                                        E,
                                                        alpha,
                                                        eta,
                                                        a_time);

      a_plotVariables[k++] = rate;
    }
  }

  if (m_plotAlpha) {
    a_plotVariables[k++] = alpha;
  }

  if (m_plotEta) {
    a_plotVariables[k++] = eta;
  }

  CH_assert(k == a_plotVariables.size());
}

bool
CdrPlasmaJSON::isNeutralSpecies(const std::string& a_name) const
{
  bool found = false;

  if (m_neutralSpeciesMap.find(a_name) != m_neutralSpeciesMap.end()) {
    found = true;
  }
  else {
    found = false;
  }

  return found;
}

bool
CdrPlasmaJSON::isPlasmaSpecies(const std::string& a_name) const
{
  bool found = false;

  if (m_cdrSpeciesMap.find(a_name) != m_cdrSpeciesMap.end()) {
    found = true;
  }
  else {
    found = false;
  }

  return found;
}

bool
CdrPlasmaJSON::isPhotonSpecies(const std::string& a_name) const
{
  bool found = false;

  if (m_rteSpeciesMap.find(a_name) != m_rteSpeciesMap.end()) {
    found = true;
  }
  else {
    found = false;
  }

  return found;
}

bool
CdrPlasmaJSON::doesFileExist(const std::string& a_filename)
{
  std::ifstream istream(a_filename);

  bool exists = false;
  if (istream.good()) {
    exists = true;
  }

  return exists;
}

void
CdrPlasmaJSON::computePlasmaSpeciesMobilities(std::vector<Real>&       a_mobilities,
                                              const RealVect&          a_position,
                                              const Real               a_E,
                                              const Real               a_N,
                                              const Real               a_Etd,
                                              const std::vector<Real>& a_energies) const noexcept
{
  const Real E   = a_E;
  const Real N   = a_N;
  const Real Etd = a_Etd;

  const std::vector<Real>& energies = a_energies;

  std::vector<Real>& mu = a_mobilities;

  for (int i = 0; i < m_numCdrSpecies; i++) {
    mu[i] = 0.0;
  }

  // Go through each species and compute mobilities.
  for (int i = 0; i < m_numCdrSpecies; i++) {
    const bool isMobile       = m_cdrSpecies[i]->isMobile();
    const bool isEnergySolver = m_cdrIsEnergySolver[i];

    // Figure out how to compute the mobility for the various species.
    if (isMobile && !isEnergySolver) {
      const LookupMethod& method = m_mobilityLookup[i];

      switch (method) {
      case LookupMethod::Constant: {
        mu[i] = m_mobilityConstants[i];

        break;
      }
      case LookupMethod::FunctionEN: {
        mu[i] = m_mobilityFunctionsEN[i](E, N);

        break;
      }
      case LookupMethod::FunctionEX: {
        mu[i] = m_mobilityFunctionsEX[i](E, a_position);

        break;
      }
      case LookupMethod::TableEN: {
        // Recall; the mobility tables are stored as (E/N, mu*N) so we need to extract mu from that.
        const LookupTable1D<Real, 1>& mobilityTable = m_mobilityTablesEN[i];

        mu[i] = mobilityTable.interpolate<1>(Etd); // Get mu*N
        mu[i] /= N;                                // Get mu

        break;
      }
      case LookupMethod::TableEnergy: {
        const LookupTable1D<Real, 1>& mobilityTable = m_mobilityTablesEnergy[i];

        mu[i] = mobilityTable.interpolate<1>(energies[i]);
        mu[i] /= N;

        break;
      }
      default: {
        MayDay::Error("CdrPlasmaJSON::computePlasmaSpeciesMobilities -- logic bust when computing the mobility. ");
      }
      }
    }
  }

  // Go through the energy solvers and set mobilities as scaled transport solver mobilities.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIdx = m.first;
    const int energyIdx    = m.second;

    mu[energyIdx] = 5. / 3. * mu[transportIdx];
  }
}

void
CdrPlasmaJSON::computePlasmaSpeciesDiffusion(std::vector<Real>&       a_diffusionCoefficients,
                                             const RealVect&          a_position,
                                             const Real               a_E,
                                             const Real               a_N,
                                             const Real               a_Etd,
                                             const std::vector<Real>& a_energies) const noexcept
{
  std::vector<Real>& diffusionCoefficients = a_diffusionCoefficients;

  for (int i = 0; i < m_numCdrSpecies; i++) {
    diffusionCoefficients[i] = 0.0;
  }

  const Real E   = a_E;
  const Real N   = a_N;
  const Real Etd = a_Etd;

  const std::vector<Real>& energies = a_energies;

  for (int i = 0; i < m_numCdrSpecies; i++) {
    const bool isDiffusive    = m_cdrSpecies[i]->isDiffusive();
    const bool isEnergySolver = m_cdrIsEnergySolver[i];

    if (isDiffusive && !isEnergySolver) {

      // Figure out how we compute the diffusion coefficient for this species.
      const LookupMethod& method = m_diffusionLookup[i];

      Real Dco = 0.0;

      switch (method) {
      case LookupMethod::Constant: {
        Dco = m_diffusionConstants[i];

        break;
      }
      case LookupMethod::FunctionEN: {
        Dco = m_diffusionFunctionsEN[i](E, N);

        break;
      }
      case LookupMethod::TableEN: {
        // Recall; the diffusion tables are stored as (E/N, D*N) so we need to extract D from that.
        const LookupTable1D<Real, 1>& diffusionTable = m_diffusionTablesEN[i];

        Dco = diffusionTable.interpolate<1>(Etd); // Get D*N
        Dco /= N;                                 // Get D

        break;
      }
      case LookupMethod::TableEnergy: {
        // Recall: The diffusion tables are stored as (eV, D*N) so we just get D from that.
        const LookupTable1D<Real, 1>& diffusionTable = m_diffusionTablesEnergy[i];

        Dco = diffusionTable.interpolate<1>(energies[i]);
        Dco /= N;

        break;
      }
      default: {
        MayDay::Error("CdrPlasmaJSON::computePlasmaSpeciesDiffusion -- logic bust");
      }
      }

      diffusionCoefficients[i] = Dco;
    }
  }

  // Go through the energy solvers and set diffusion coefficients as scaled transport solver diffusion coefficients.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIdx = m.first;
    const int energyIdx    = m.second;

    diffusionCoefficients[energyIdx] = 5. / 3. * diffusionCoefficients[transportIdx];
  }
}

void
CdrPlasmaJSON::computePlasmaSpeciesTemperatures(std::vector<Real>&       a_temperatures,
                                                const std::vector<Real>& a_energies) const noexcept
{
  // Convert the energies (electron volts) to Kelvin.
  constexpr Real factor = 2.0 * Units::Qe / (3.0 * Units::kb);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    a_temperatures[i] = a_energies[i] * factor;
  }
}

void
CdrPlasmaJSON::computePlasmaSpeciesEnergies(std::vector<Real>&       a_energies,
                                            const RealVect&          a_position,
                                            const Real               a_Etd,
                                            const std::vector<Real>& a_cdrDensities) const noexcept
{
  const Real Etd = a_Etd;

  std::vector<Real>& energies = a_energies;

  for (int i = 0; i < m_numCdrSpecies; i++) {
    energies[i] = 0.0;
  }

  for (int i = 0; i < m_numCdrSpecies; i++) {
    const bool isEnergySolver = m_cdrIsEnergySolver[i];

    // Energy solvers don't have temperatures silly. They ARE temperatures. We skip these here and just
    // define them below in a second hook.
    if (!isEnergySolver) {

      // This is not an energy solver then we should have populated a map about whether or not
      // this solver is _associated_ with an energy solver.
      const bool hasEnergySolver = m_cdrHasEnergySolver[i];

      if (hasEnergySolver) {
        // Energy solver solves for the energy in electron volts. We compute average_energy = n_energy/n_density and
        // avoid division by zero.
        const int energyIdx = m_cdrTransportEnergyMap.at(i);

        const Real& minEnergy = std::get<0>(m_cdrEnergyComputation[i]);
        const Real& maxEnergy = std::get<1>(m_cdrEnergyComputation[i]);
        const Real& safety    = std::get<2>(m_cdrEnergyComputation[i]);

        const Real safeEnergy = std::max(a_cdrDensities[energyIdx], (Real)0.0) / (std::max(a_cdrDensities[i], safety));

        energies[i] = std::max(minEnergy, std::min(maxEnergy, safeEnergy));
      }
      else {
        // Otherwise -- we need to look up the
        const LookupMethod lookup = m_temperatureLookup[i];

        // Switch between various lookup methods.
        Real T = 0.0;
        switch (lookup) {
        case LookupMethod::FunctionX: {
          T = (m_temperatureConstants[i])(a_position);

          break;
        }
        case LookupMethod::TableEN: {
          // Recall; the temperature tables are stored as (E/N, K) so we can fetch the temperature immediately.
          const LookupTable1D<Real, 1>& temperatureTable = m_temperatureTablesEN[i];

          T = temperatureTable.interpolate<1>(Etd);

          break;
        }
        default: {
          MayDay::Error(
            "CdrPlasmaJSON::computePlasmaSpeciesTemperatures -- logic bust when computing species energies");

          break;
        }
        }

        // Convert to energy in electron-volts. We assume energy = 3/2 * kB*T but we also want it in electron-volts.
        energies[i] = 1.5 * Units::kb * T / Units::Qe;
      }
    }
  }

  // Now go through the energy solvers and make sure energy is well-defined for them also.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIdx = m.first;
    const int energyIdx    = m.second;

    energies[energyIdx] = energies[transportIdx];
  }
}

void
CdrPlasmaJSON::computePlasmaReactionCoefficients(std::vector<Real>& a_coefficients,
                                                 const RealVect&    a_pos,
                                                 const Real         a_E,
                                                 const Real         a_N,
                                                 const Real         a_Etd) const noexcept
{
  // Neutral densities, evaluated once for all reactions.
  thread_local std::vector<Real> neutralDensities;

  const int numNeutralSpecies = static_cast<int>(m_neutralSpeciesDensities.size());
  const int numReactions      = static_cast<int>(m_plasmaReactions.size());

  neutralDensities.resize(numNeutralSpecies);

  for (int n = 0; n < numNeutralSpecies; n++) {
    neutralDensities[n] = (m_neutralSpeciesDensities[n])(a_pos);
  }

  for (int i = 0; i < numReactions; i++) {
    if (m_plasmaReactionDensityIndependent[i]) {
      Real k = 0.0;

      switch (m_plasmaReactionLookup[i]) {
      case LookupMethod::Constant: {
        k = m_plasmaReactionConstants[i];

        break;
      }
      case LookupMethod::FunctionEN: {
        k = m_plasmaReactionFunctionsEN[i](a_E, a_N);

        break;
      }
      case LookupMethod::TableEN: {
        k = m_plasmaReactionTablesEN[i].interpolate<1>(a_Etd);

        break;
      }
      default: {
        MayDay::Error("CdrPlasmaJSON::computePlasmaReactionCoefficients -- logic bust");

        break;
      }
      }

      for (const auto& n : m_plasmaReactions[i].getNeutralReactants()) {
        k *= neutralDensities[n];
      }

      a_coefficients[i] = k;
    }
  }
}

Real
CdrPlasmaJSON::computeDensityDependentRateCoefficient(const int                a_reactionIndex,
                                                      const std::vector<Real>& a_cdrMobilities,
                                                      const std::vector<Real>& a_cdrTemperatures,
                                                      const std::vector<Real>& a_cdrEnergies,
                                                      const RealVect&          a_pos,
                                                      const Real               a_E,
                                                      const Real               a_alpha,
                                                      const Real               a_eta) const
{
  const LookupMethod&     method           = m_plasmaReactionLookup[a_reactionIndex];
  const std::vector<int>& neutralReactants = m_plasmaReactions[a_reactionIndex].getNeutralReactants();

  Real k = 0.0;

  switch (method) {
  case LookupMethod::TableEnergy: {
    const int&                    speciesIndex  = m_plasmaReactionTablesEnergy[a_reactionIndex].first;
    const LookupTable1D<Real, 1>& reactionTable = m_plasmaReactionTablesEnergy[a_reactionIndex].second;

    const Real energy = a_cdrEnergies[speciesIndex];

    // Get the reaction rate.
    k = reactionTable.interpolate<1>(energy);

    // Multiply by neutral species densities.
    for (const auto& n : neutralReactants) {
      k *= (m_neutralSpeciesDensities[n])(a_pos);
    }

    break;
  }
  case LookupMethod::AlphaV: {
    const int idx = m_plasmaReactionAlphaV[a_reactionIndex];

    k = a_alpha * a_E * a_cdrMobilities[idx];

    break;
  }
  case LookupMethod::EtaV: {
    const int idx = m_plasmaReactionEtaV[a_reactionIndex];

    k = a_eta * a_E * a_cdrMobilities[idx];

    break;
  }
  case LookupMethod::FunctionT: {
    const std::pair<int, FunctionT>& p = m_plasmaReactionFunctionsT[a_reactionIndex];

    const int        idx  = p.first;
    const FunctionT& func = p.second;

    const Real T = (idx < 0) ? m_gasTemperature(a_pos) : a_cdrTemperatures[idx];

    k = func(T);

    for (const auto& n : neutralReactants) {
      k *= (m_neutralSpeciesDensities[n])(a_pos);
    }

    break;
  }
  case LookupMethod::FunctionTT: {
    const std::tuple<int, int, FunctionTT>& tup = m_plasmaReactionFunctionsTT[a_reactionIndex];

    const int         idx1 = std::get<0>(tup);
    const int         idx2 = std::get<1>(tup);
    const FunctionTT& func = std::get<2>(tup);

    const Real T1 = (idx1 < 0) ? m_gasTemperature(a_pos) : a_cdrTemperatures[idx1];
    const Real T2 = (idx2 < 0) ? m_gasTemperature(a_pos) : a_cdrTemperatures[idx2];

    k = func(T1, T2);

    for (const auto& n : neutralReactants) {
      k *= (m_neutralSpeciesDensities[n])(a_pos);
    }

    break;
  }
  default: {
    MayDay::Error("CdrPlasmaJSON::computeDensityDependentRateCoefficient -- logic bust");

    break;
  }
  }

  return k;
}

Real
CdrPlasmaJSON::computePlasmaReactionRate(const int                    a_reactionIndex,
                                         const std::vector<Real>&     a_rateCoefficients,
                                         const std::vector<Real>&     a_cdrDensities,
                                         const std::vector<Real>&     a_cdrMobilities,
                                         const std::vector<Real>&     a_cdrDiffusionCoefficients,
                                         const std::vector<Real>&     a_cdrTemperatures,
                                         const std::vector<Real>&     a_cdrEnergies,
                                         const std::vector<RealVect>& a_cdrGradients,
                                         const RealVect&              a_pos,
                                         const RealVect&              a_vectorE,
                                         const Real                   a_E,
                                         const Real                   a_alpha,
                                         const Real                   a_eta,
                                         const Real /*a_time*/) const
{
  const std::vector<int>& plasmaReactants = m_plasmaReactions[a_reactionIndex].getPlasmaReactants();

  // Reactions whose coefficient does not depend on the plasma densities were computed once for this cell.
  Real k = 0.0;

  if (m_plasmaReactionDensityIndependent[a_reactionIndex]) {
    k = a_rateCoefficients[a_reactionIndex];
  }
  else {
    k = this->computeDensityDependentRateCoefficient(a_reactionIndex,
                                                     a_cdrMobilities,
                                                     a_cdrTemperatures,
                                                     a_cdrEnergies,
                                                     a_pos,
                                                     a_E,
                                                     a_alpha,
                                                     a_eta);
  }

  // Now multiply by the rest of the left-hand side -- all neutrals should be done above so we are only missing the
  // plasma reactants. After this, the reaction is essentially k -> k * n[A] * n[B] * ... as it should be.
  for (const auto& r : plasmaReactants) {
    k *= a_cdrDensities[r];
  }

  // Modify by user-provided reaction efficiencies and scales.
  if (m_plasmaReactionConstantEfficiency[a_reactionIndex]) {
    k *= m_plasmaReactionScales[a_reactionIndex];
  }
  else {
    k *= m_plasmaReactionEfficiencies[a_reactionIndex](a_E, a_pos);
  }

  // This is a hook that uses the Soloviev correction. It modifies the reaction rate according to k = k * (1 +
  // (E.D*grad(n))/(K * n * E^2) where K is the electron mobility.
  if ((m_plasmaReactionSolovievCorrection[a_reactionIndex]).first) {
    const int species = (m_plasmaReactionSolovievCorrection[a_reactionIndex]).second;

    const Real&     n  = a_cdrDensities[species];
    const Real&     mu = a_cdrMobilities[species];
    const Real&     D  = a_cdrDiffusionCoefficients[species];
    const RealVect& g  = a_cdrGradients[species];

    // Compute correction factor 1 + E.(D*grad(n))/(K * n * E^2).
    constexpr Real safety = 1.0;

    Real fcorr = 1.0 + (a_vectorE.dotProduct(D * g)) / (safety + n * mu * a_E * a_E);

    fcorr = std::max(fcorr, (Real)0.0);
    fcorr = std::min(fcorr, (Real)1.0);

    k *= fcorr;
  }

  return k;
}

Real
CdrPlasmaJSON::computeAlpha(const Real a_E, const RealVect& a_position) const noexcept
{
  Real alpha = 0.0;

  const Real N   = m_gasDensity(a_position);
  const Real Etd = a_E / (Units::Td * N);

  switch (m_alphaLookup) {
  case LookupMethod::TableEN: {
    alpha = m_alphaTableEN.interpolate<1>(Etd); // Get alpha/N
    alpha *= N;                                 // Get alpha

    break;
  }
  case LookupMethod::FunctionEN: {
    alpha = m_alphaFunctionEN(a_E, N);

    break;
  }
  default: {
    MayDay::Error("CdrPlasmaJSON::computeAlpha -- logic bust");

    break;
  }
  }

  return alpha;
}

Real
CdrPlasmaJSON::computeEta(const Real a_E, const RealVect& a_position) const noexcept
{
  Real eta = 0.0;

  const Real N   = m_gasDensity(a_position);
  const Real Etd = a_E / (Units::Td * N);

  switch (m_etaLookup) {
  case LookupMethod::Constant: {
    eta = m_etaConstant;

    break;
  }
  case LookupMethod::TableEN: {
    eta = m_etaTableEN.interpolate<1>(Etd); // Get eta/N
    eta *= N;                               // Get eta

    break;
  }
  case LookupMethod::FunctionEN: {
    eta = m_etaFunctionEN(a_E, N);

    break;
  }
  default: {
    MayDay::Error("CdrPlasmaJSON::computeEta -- logic bust");

    break;
  }
  }

  return eta;
}

void
CdrPlasmaJSON::advanceReactionNetwork(Vector<Real>&           a_cdrSources,
                                      Vector<Real>&           a_rteSources,
                                      const Vector<Real>&     a_cdrDensities,
                                      const Vector<RealVect>& a_cdrGradients,
                                      const Vector<Real>&     a_rteDensities,
                                      const RealVect&         a_E,
                                      const RealVect&         a_pos,
                                      const RealVect&         a_dx,
                                      const Real              a_dt,
                                      const Real              a_time,
                                      const Real              a_kappa) const noexcept
{
  // I really hate Chombo sometimes.
  std::vector<Real>& cdrSources = a_cdrSources.stdVector();
  std::vector<Real>& rteSources = a_rteSources.stdVector();

  // Set all sources to zero.
  for (auto& S : cdrSources) {
    S = 0.0;
  }

  for (auto& S : rteSources) {
    S = 0.0;
  }

  const std::vector<Real>&     cdrDensities = ((Vector<Real>&)a_cdrDensities).stdVector();
  const std::vector<Real>&     rteDensities = ((Vector<Real>&)a_rteDensities).stdVector();
  const std::vector<RealVect>& cdrGradients = ((Vector<RealVect>&)a_cdrGradients).stdVector();

  // Hook for turning off all reactions.
  if (!m_skipReactions) {

    // Rate coefficients that do not depend on the plasma densities, computed once for all integrator stages.
    thread_local std::vector<Real> rateCoefficients;

    rateCoefficients.resize(m_plasmaReactions.size());

    {
      const Real E   = a_E.vectorLength();
      const Real N   = m_gasDensity(a_pos);
      const Real Etd = (E / (N * Units::Td));

      this->computePlasmaReactionCoefficients(rateCoefficients, a_pos, E, N, Etd);
    }

    // Solve the reactive problem. The first hook will INTEGRATE the reactive problem (and then linearize the source
    // terms). The other hook will just fill the source terms.
    if (m_reactionIntegrator != ReactionIntegrator::None) {
      thread_local std::vector<Real> finalCdrDensities;
      thread_local std::vector<Real> photonProduction;

      finalCdrDensities.assign(cdrDensities.begin(), cdrDensities.end());
      photonProduction.assign(m_numRtSpecies, 0.0);

      this->integrateReactions(finalCdrDensities,
                               photonProduction,
                               rateCoefficients,
                               cdrGradients,
                               a_E,
                               a_pos,
                               a_dx,
                               a_dt,
                               a_time,
                               a_kappa);

      // Linearize the source terms.
      for (int i = 0; i < m_numCdrSpecies; i++) {
        cdrSources[i] = (finalCdrDensities[i] - cdrDensities[i]) / a_dt;
      }

      for (int i = 0; i < m_numRtSpecies; i++) {
        rteSources[i] = photonProduction[i] / a_dt;
      }
    }
    else {
      this->fillSourceTerms(cdrSources,
                            rteSources,
                            rateCoefficients,
                            cdrDensities,
                            cdrGradients,
                            a_E,
                            a_pos,
                            a_dx,
                            a_dt,
                            a_kappa);
    }

    // Add the photoionization products
    const Real E = a_E.vectorLength();

    this->addPhotoIonization(cdrSources, rteDensities, a_pos, E, a_dt, a_dx);
  }

  // If using stochastic photons -- then we need to run Poisson sampling of the photons.
  if (m_discretePhotons) {
    // Grid cell volume. In an axisymmetric build it is that of the ring at the cell's radius; the position is the cell
    // center in regular cells.
    const Real vol = Measure::cellVolume(a_pos, a_dx);

    for (auto& S : rteSources) {
      const auto poissonSample = Random::getPoisson<unsigned long long>(S * vol * a_dt);

      S = Real(poissonSample);
    }
  }
}

void
CdrPlasmaJSON::computeCdrDriftVelocities(Vector<RealVect>& a_velocities,
                                         const Real /*a_time*/,
                                         const RealVect&     a_position,
                                         const RealVect&     a_E,
                                         const Vector<Real>& a_cdrDensities) const noexcept
{
  CH_assert(a_velocities.size() == m_numCdrSpecies);

  // I really hate Chombo sometimes.
  const std::vector<Real>& cdrDensities = ((Vector<Real>&)a_cdrDensities).stdVector();

  // Electric field, neutral density and reduced field.
  const Real E   = a_E.vectorLength();
  const Real N   = m_gasDensity(a_position);
  const Real Etd = (E / (N * Units::Td));

  // Compute the mobilities for each species. The energies are only computed if a mobility is looked up from them.
  thread_local std::vector<Real> energies;
  thread_local std::vector<Real> mu;

  energies.resize(m_numCdrSpecies);
  mu.resize(m_numCdrSpecies);

  if (m_transportNeedsEnergies) {
    this->computePlasmaSpeciesEnergies(energies, a_position, Etd, cdrDensities);
  }

  this->computePlasmaSpeciesMobilities(mu, a_position, E, N, Etd, energies);

  // Species that are not given a velocity below drift with zero velocity.
  Vector<RealVect>& velocities = a_velocities;

  for (int i = 0; i < m_numCdrSpecies; i++) {
    velocities[i] = RealVect::Zero;
  }

  // Make sure v = +/- mu*E depending on the sign charge.
  for (int i = 0; i < a_cdrDensities.size(); i++) {
    const int Z = m_cdrSpecies[i]->getChargeNumber();

    const bool isEnergySolver = m_cdrIsEnergySolver[i];

    if (!isEnergySolver) {
      if (Z > 0) {
        velocities[i] = +mu[i] * a_E;
      }
      else if (Z < 0) {
        velocities[i] = -mu[i] * a_E;
      }
    }
  }

  // Now go through the energy solvers. The velocities should be multiplied by 5/3.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIdx = m.first;
    const int energyIdx    = m.second;

    velocities[energyIdx] = 5. / 3. * velocities[transportIdx];
  }
}

void
CdrPlasmaJSON::computeCdrDiffusionCoefficients(Vector<Real>& a_diffusionCoefficients,
                                               const Real /*a_time*/,
                                               const RealVect&     a_position,
                                               const RealVect&     a_E,
                                               const Vector<Real>& a_cdrDensities) const noexcept
{
  CH_assert(a_diffusionCoefficients.size() == m_numCdrSpecies);

  const std::vector<Real>& cdrDensities = ((Vector<Real>&)a_cdrDensities).stdVector();

  // Electric field, neutral density and reduced field.
  const Real E   = a_E.vectorLength();
  const Real N   = m_gasDensity(a_position);
  const Real Etd = (E / (N * Units::Td));

  // Compute diffusion coefficients. The energies are only computed if a coefficient is looked up from them.
  thread_local std::vector<Real> energies;
  thread_local std::vector<Real> diffusionCoefficients;

  energies.resize(m_numCdrSpecies);
  diffusionCoefficients.resize(m_numCdrSpecies);

  if (m_transportNeedsEnergies) {
    this->computePlasmaSpeciesEnergies(energies, a_position, Etd, cdrDensities);
  }

  this->computePlasmaSpeciesDiffusion(diffusionCoefficients, a_position, E, N, Etd, energies);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    a_diffusionCoefficients[i] = diffusionCoefficients[i];
  }
}

void
CdrPlasmaJSON::computeCdrElectrodeFluxes(Vector<Real>& a_fluxes,
                                         const Real /*a_time*/,
                                         const RealVect&     a_pos,
                                         const RealVect&     a_normal,
                                         const RealVect&     a_E,
                                         const Vector<Real>& a_cdrDensities,
                                         const Vector<Real>& /*a_cdrVelocities*/,
                                         const Vector<Real>& /*a_cdrGradients*/,
                                         const Vector<Real>& a_rteFluxes,
                                         const Vector<Real>& a_extrapCdrFluxes) const noexcept
{
  CH_assert(a_fluxes.size() == m_numCdrSpecies);

  // clang-format off
  // TLDR: This routine computes the finite volume fluxes on the EB. The input argument a_extrapCdrFluxes are the fluxes
  //       that were extrapolated from the inside of the domain. Likewise, a_rteFluxes are the photon fluxes onto the surfaces. We
  //       use these fluxes to specify an inflow due to secondary emission.
  // clang-format on

  // Storage for "natural" outflow fluxes, and inflow fluxes due to secondary emission.
  std::vector<Real> outflowFluxes(m_numCdrSpecies, 0.0);
  std::vector<Real> inflowFluxes(m_numCdrSpecies, 0.0);

  // Check if this is an anode or a cathode.
  const bool isCathode = a_E.dotProduct(a_normal) < 0;
  const bool isAnode   = a_E.dotProduct(a_normal) > 0;

  // Compute the magnitude of the electric field both in SI units and Townsend units
  const Real E = a_E.vectorLength();

  // Compute temperatures. They are only used for the thermal flux of species with an energy solver.
  thread_local std::vector<Real> cdrEnergies;
  thread_local std::vector<Real> cdrTemperatures;

  cdrEnergies.resize(m_numCdrSpecies);
  cdrTemperatures.resize(m_numCdrSpecies);

  if (!m_cdrTransportEnergyMap.empty()) {
    const Real N   = m_gasDensity(a_pos);
    const Real Etd = (E / (N * Units::Td));

    this->computePlasmaSpeciesEnergies(cdrEnergies, a_pos, Etd, ((Vector<Real>&)a_cdrDensities).stdVector());
    this->computePlasmaSpeciesTemperatures(cdrTemperatures, cdrEnergies);
  }

  // Compute the outflow fluxes.
  for (int i = 0; i < m_numCdrSpecies; i++) {
    const int Z = m_cdrSpecies[i]->getChargeNumber();

    // Outflow on of negative species on anodes.
    if (Z < 0 && isAnode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
    if (Z > 0 && isCathode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
  }

  // Go through our list of electrode reactions and compute the inflow fluxes from secondary emission from plasma
  // species and photon species.
  for (int i = 0; i < m_electrodeReactions.size(); i++) {

    // Get the reaction and lookup method.
    const LookupMethod&                 method   = m_electrodeReactionLookup.at(i);
    const CdrPlasmaSurfaceReactionJSON& reaction = m_electrodeReactions[i];

    // Get the outgoing species that are involved in the reaction.
    const std::list<int>& plasmaReactants = reaction.getPlasmaReactants();
    const std::list<int>& photonReactants = reaction.getPhotonReactants();
    const std::list<int>& plasmaProducts  = reaction.getPlasmaProducts();

    // Get the emission rate constant.
    Real emissionRate = 0.0;
    switch (method) {
    case LookupMethod::Constant: {
      emissionRate = m_electrodeReactionConstants.at(i);

      break;
    }
    default: {
      MayDay::Error("CdrPlasmaJSON::computeCdrElectrodeFluxes -- logic bust");
    }
    }

    // Scale the emission rate constant by whatever the user has put in the "scaling factor" field.
    const FunctionEX& scalingFunction = m_electrodeReactionEfficiencies.at(i);
    const Real        scalingFactor   = scalingFunction(E, a_pos);

    emissionRate *= scalingFactor;

    // Next, compute the total influx due to outflow of the specified surface reaction species.
    Real inflow = 0.0;

    // Inflow due to outflow of specified plasma species
    for (const auto& r : plasmaReactants) {
      inflow += outflowFluxes[r];
    }

    // Inflow due to outflow of specified photon flux
    for (const auto& r : photonReactants) {
      inflow += a_rteFluxes[r];
    }

    // Scale by emission rate in order to get total influx.
    inflow *= emissionRate;

    // Add the inflow flux to all species on the right-hand side of the reaction.
    for (const auto& p : plasmaProducts) {
      inflowFluxes[p] += inflow;
    }

    // If there is an energy loss associated with this reaction we need to add the energies to the relevant energy
    // transport equations.
    if (m_electrodeReactionHasEnergyLoss.at(i)) {
      const std::list<std::pair<int, Real>>& energyLosses = m_electrodeReactionEnergyLosses.at(i);

      for (const auto& curReactionLoss : energyLosses) {
        const int&  transportIndex = curReactionLoss.first;
        const Real& loss           = curReactionLoss.second;
        const int&  energyIndex    = m_cdrTransportEnergyMap.at(transportIndex);

        inflowFluxes[energyIndex] += inflow * loss;
      }
    }
  }

  // Now set the finite volume fluxes on the EB accordingly. The negative sign is because 'inflowFluxes' is the
  // magnitude, but in our finite-volume implementation a mass inflow into the cut-cell will have a negative sign.
  Vector<Real>& fluxes = a_fluxes;

  for (int i = 0; i < m_numCdrSpecies; i++) {

    // If there is an "extrap" flag we also add the extrapolated flux directly.
    if (m_electrodeExtrapBC.at(i)) {
      fluxes[i] = a_extrapCdrFluxes[i] - inflowFluxes[i];
    }
    else {
      fluxes[i] = outflowFluxes[i] - inflowFluxes[i];
    }
  }

  // Now add an outgoing thermal flux for all species that have an energy solver.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIndex = m.first;
    const int energyIndex    = m.second;

    const Real T   = cdrTemperatures[transportIndex];
    const Real vth = sqrt((Units::kb * T) / (m_cdrMasses[transportIndex]));

    fluxes[energyIndex] += (2. / 3.) * vth * a_cdrDensities[energyIndex];
  }
}

void
CdrPlasmaJSON::computeCdrDielectricFluxes(Vector<Real>& a_fluxes,
                                          const Real /*a_time*/,
                                          const RealVect&     a_pos,
                                          const RealVect&     a_normal,
                                          const RealVect&     a_E,
                                          const Vector<Real>& a_cdrDensities,
                                          const Vector<Real>& /*a_cdrVelocities*/,
                                          const Vector<Real>& /*a_cdrGradients*/,
                                          const Vector<Real>& a_rteFluxes,
                                          const Vector<Real>& a_extrapCdrFluxes) const noexcept
{
  CH_assert(a_fluxes.size() == m_numCdrSpecies);

  // clang-format off
  // TLDR: This routine computes the finite volume fluxes on the EB. The input argument a_extrapCdrFluxes are the fluxes
  //       that were extrapolated from the inside of the domain. Likewise, a_rteFluxes are the photon fluxes onto the surfaces. We
  //       use these fluxes to specify an inflow due to secondary emission.
  // clang-format on

  // Storage for "natural" outflow fluxes, and inflow fluxes due to secondary emission.
  std::vector<Real> outflowFluxes(m_numCdrSpecies, 0.0);
  std::vector<Real> inflowFluxes(m_numCdrSpecies, 0.0);

  // Check if this is an anode or a cathode.
  const bool isCathode = a_E.dotProduct(a_normal) < 0;
  const bool isAnode   = a_E.dotProduct(a_normal) > 0;

  const Real E = a_E.vectorLength();

  // Compute the outflow fluxes.
  for (int i = 0; i < m_numCdrSpecies; i++) {
    const int Z = m_cdrSpecies[i]->getChargeNumber();

    // Outflow on of negative species on anodes.
    if (Z < 0 && isAnode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
    if (Z > 0 && isCathode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
  }

  // Compute temperatures. They are only used for the thermal flux of species with an energy solver.
  thread_local std::vector<Real> cdrEnergies;
  thread_local std::vector<Real> cdrTemperatures;

  cdrEnergies.resize(m_numCdrSpecies);
  cdrTemperatures.resize(m_numCdrSpecies);

  if (!m_cdrTransportEnergyMap.empty()) {
    const Real N   = m_gasDensity(a_pos);
    const Real Etd = (E / (N * Units::Td));

    this->computePlasmaSpeciesEnergies(cdrEnergies, a_pos, Etd, ((Vector<Real>&)a_cdrDensities).stdVector());
    this->computePlasmaSpeciesTemperatures(cdrTemperatures, cdrEnergies);
  }

  // Go through our list of dielectric reactions and compute the inflow fluxes from secondary emission from plasma
  // species and photon species.
  for (int i = 0; i < m_dielectricReactions.size(); i++) {
    // Get the reaction and lookup method.
    const LookupMethod&                 method   = m_dielectricReactionLookup.at(i);
    const CdrPlasmaSurfaceReactionJSON& reaction = m_dielectricReactions[i];

    // Get the outgoing species that are involved in the reaction.
    const std::list<int>& plasmaReactants = reaction.getPlasmaReactants();
    const std::list<int>& photonReactants = reaction.getPhotonReactants();
    const std::list<int>& plasmaProducts  = reaction.getPlasmaProducts();

    // Get the emission rate constant.
    Real emissionRate = 0.0;
    switch (method) {
    case LookupMethod::Constant: {
      emissionRate = m_dielectricReactionConstants.at(i);

      break;
    }
    default: {
      MayDay::Error("CdrPlasmaJSON::computeCdrDielectricFluxes -- logic bust");
    }
    }

    // Scale the emission rate constant by whatever the user has put in the "scaling factor" field.
    const FunctionEX& scalingFunction = m_dielectricReactionEfficiencies.at(i);
    const Real        scalingFactor   = scalingFunction(E, a_pos);

    emissionRate *= scalingFactor;

    // Next, compute the total influx due to outflow of the specified surface reaction species.
    Real inflow = 0.0;

    // Inflow due to outflow of specified plasma species
    for (const auto& r : plasmaReactants) {
      inflow += outflowFluxes[r];
    }

    // Inflow due to outflow of specified photon flux
    for (const auto& r : photonReactants) {
      inflow += a_rteFluxes[r];
    }

    // Scale by emission rate in order to get total influx.
    inflow *= emissionRate;

    // Add the inflow flux to all species on the right-hand side of the reaction.
    for (const auto& p : plasmaProducts) {
      inflowFluxes[p] += inflow;
    }

    // If there is an energy loss associated with this reaction we need to add the energies to the relevant energy
    // transport equations.
    if (m_dielectricReactionHasEnergyLoss.at(i)) {
      const std::list<std::pair<int, Real>>& energyLosses = m_dielectricReactionEnergyLosses.at(i);

      for (const auto& curReactionLoss : energyLosses) {
        const int&  transportIndex = curReactionLoss.first;
        const Real& loss           = curReactionLoss.second;
        const int&  energyIndex    = m_cdrTransportEnergyMap.at(transportIndex);

        inflowFluxes[energyIndex] += inflow * loss;
      }
    }
  }

  // Now set the finite volume fluxes on the EB accordingly. The negative sign is because 'inflowFluxes' is the
  // magnitude, but in our finite-volume implementation a mass inflow into the cut-cell will have a negative sign.
  Vector<Real>& fluxes = a_fluxes;

  for (int i = 0; i < m_numCdrSpecies; i++) {

    // If there is an "extrap" flag we also add the extrapolated flux directly.
    if (m_dielectricExtrapBC.at(i)) {
      fluxes[i] = a_extrapCdrFluxes[i] - inflowFluxes[i];
    }
    else {
      fluxes[i] = outflowFluxes[i] - inflowFluxes[i];
    }
  }

  // Now add an outgoing thermal flux for all species that have an energy solver.
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIndex = m.first;
    const int energyIndex    = m.second;

    const Real T   = cdrTemperatures[transportIndex];
    const Real vth = sqrt((Units::kb * T) / (m_cdrMasses[transportIndex]));

    fluxes[energyIndex] += (2. / 3.) * vth * a_cdrDensities[energyIndex];
  }
}

void
CdrPlasmaJSON::computeCdrDomainFluxes(Vector<Real>& a_fluxes,
                                      const Real /*a_time*/,
                                      const RealVect&      a_pos,
                                      const int            a_dir,
                                      const Side::LoHiSide a_side,
                                      const RealVect&      a_E,
                                      const Vector<Real>& /*a_cdrDensities*/,
                                      const Vector<Real>& /*a_cdrVelocities*/,
                                      const Vector<Real>& /*a_cdrGradients*/,
                                      const Vector<Real>& a_rteFluxes,
                                      const Vector<Real>& a_extrapCdrFluxes) const noexcept
{
  CH_assert(a_fluxes.size() == m_numCdrSpecies);

  // clang-format off
  // TLDR: This routine computes the finite volume fluxes on the domain. The input argument a_extrapCdrFluxes are the fluxes
  //       that were extrapolated from the inside of the domain. Likewise, a_rteFluxes are the photon fluxes onto the surfaces. We
  //       use these fluxes to specify an inflow due to secondary emission.
  // clang-format on

  // The finite volume fluxes. In our finite-volume implementation, a mass inflow will have a negative sign.
  std::vector<Real> outflowFluxes(m_numCdrSpecies, 0.0);
  std::vector<Real> inflowFluxes(m_numCdrSpecies, 0.0);

  const int                            sign    = (a_side == Side::Lo) ? 1 : -1;
  const RealVect                       normal  = sign * BASISREALV(a_dir);
  const std::pair<int, Side::LoHiSide> dirSide = std::make_pair(a_dir, a_side);

  // Check if this is an anode or a cathode
  const bool isCathode = a_E.dotProduct(normal) < 0;
  const bool isAnode   = a_E.dotProduct(normal) > 0;

  // Compute the magnitude of the electric field in SI units
  const Real E = a_E.vectorLength();

  // Set outflow boundary conditions on charged species.
  for (int i = 0; i < m_numCdrSpecies; i++) {
    const int Z = m_cdrSpecies[i]->getChargeNumber();

    // Outflow on of negative species on anodes.
    if (Z < 0 && isAnode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
    if (Z > 0 && isCathode) {
      outflowFluxes[i] = std::max((Real)0.0, a_extrapCdrFluxes[i]);
    }
  }

  // Go through our list of dielectric reactions and compute the inflow fluxes from secondary emission from plasma
  // species and photon species
  for (int i = 0; i < m_domainReactions.at(dirSide).size(); ++i) {

    // Get the reaction and lookup method.
    const LookupMethod&                 method   = m_domainReactionLookup.at(dirSide).at(i);
    const CdrPlasmaSurfaceReactionJSON& reaction = m_domainReactions.at(dirSide)[i];

    // Get the outgoing species that are involved in the reaction
    const std::list<int>& plasmaReactants = reaction.getPlasmaReactants();
    const std::list<int>& photonReactants = reaction.getPhotonReactants();
    const std::list<int>& plasmaProducts  = reaction.getPlasmaProducts();

    // Get the emission rate constant
    Real emissionRate = 0.0;
    switch (method) {
    case LookupMethod::Constant: {
      emissionRate = m_domainReactionConstants.at(dirSide).at(i);
      break;
    }
    default: {
      MayDay::Error("CdrPlasmaJSON::computeCdrDomainFluxes -- logic bust");
    }
    }

    // Scale the emission rate constant by whatever the user has put in the "scaling factor" field.
    const FunctionEX& scalingFunction = m_domainReactionEfficiencies.at(dirSide).at(i);
    const Real        scalingFactor   = scalingFunction(E, a_pos);

    emissionRate *= scalingFactor;

    // Next, compute the total influx due to outflow of the specified surface reaction species.
    Real inflow = 0.0;

    // Inflow due to outflow of specified plasma species
    for (const auto& r : plasmaReactants) {
      inflow += outflowFluxes[r];
    }

    // Inflow due to outflow of specified photon flux
    for (const auto& r : photonReactants) {
      inflow += a_rteFluxes[r];
    }

    // Scale by emission rate in order to get total influx
    inflow *= emissionRate;

    // Add the inflow flux to all species on the right-hand-side of the reaction, i.e. subtract it.
    // It is subtracted because 'inflowFluxes' is the magnitude, but in our
    // finite-volume implementation a mass inflow into the cut-cell will have a negative sign.
    for (const auto& p : plasmaProducts) {
      inflowFluxes[p] += inflow;
    }
  }

  // Now set the finite volume fluxes accordingly.
  Vector<Real>& fluxes = a_fluxes;

  for (int i = 0; i < m_numCdrSpecies; i++) {

    // If there is an "extrap" flag we also add the extrapolated flux directly.
    if (m_domainExtrapBC.at(std::make_tuple(a_dir, a_side, i))) {
      fluxes[i] = a_extrapCdrFluxes[i] - inflowFluxes[i];
    }
    else {
      fluxes[i] = outflowFluxes[i] - inflowFluxes[i];
    }
  }
}

Real
CdrPlasmaJSON::initialSigma(const Real a_time, const RealVect& a_pos) const noexcept
{
  return m_initialSigma(a_pos, a_time);
}

void
CdrPlasmaJSON::addPhotoIonization(std::vector<Real>&       a_cdrSources,
                                  const std::vector<Real>& a_rteDensities,
                                  const RealVect&          a_position,
                                  const Real               a_E,
                                  const Real               a_dt,
                                  const RealVect& /*a_dx*/) const
{
  // Add photo-ionization.
  for (int i = 0; i < m_photoReactions.size(); i++) {
    Real k = 0.0;

    const CdrPlasmaPhotoReactionJSON& reaction = m_photoReactions[i];

    // Get the photon and plasma products for the specified reaction.
    const std::list<int>& photonReactants = reaction.getPhotonReactants();
    const std::list<int>& plasmaProducts  = reaction.getPlasmaProducts();

    // Compute a rate. Note that if we use Helmholtz reconstruction this is a bit different.
    if (m_photoReactionUseHelmholtz.at(i)) {
      k = m_photoReactionEfficiencies.at(i)(a_E, a_position);
    }
    else {
      // This is the "regular" code where Psi is the number of ionizing photons. In this case the Psi is what appears in
      // the source terms, but the API says that we need to compute the rate, so we put rate = Psi/dt

      k = m_photoReactionEfficiencies.at(i)(a_E, a_position) / a_dt;
    }

    // Fire the reaction.
    for (const auto& y : photonReactants) {
      k *= a_rteDensities[y];
    }

    for (const auto& p : plasmaProducts) {
      a_cdrSources[p] += k;
    }

    // If there is an energy loss associated with this reaction, we need to add the losses to the corresponding energy
    // transport solvers.
    if (m_photoReactionHasEnergyLoss.at(i)) {
      const std::list<std::pair<int, Real>>& energyLosses = m_photoReactionEnergyLosses.at(i);

      for (const auto& curReactionLoss : energyLosses) {
        const int&  transportIndex = curReactionLoss.first;
        const int&  energyIndex    = m_cdrTransportEnergyMap.at(transportIndex);
        const Real& loss           = curReactionLoss.second;

        a_cdrSources[energyIndex] += loss * k;
      }
    }
  }
}

void
CdrPlasmaJSON::integrateReactions(std::vector<Real>&           a_cdrDensities,
                                  std::vector<Real>&           a_photonProduction,
                                  const std::vector<Real>&     a_rateCoefficients,
                                  const std::vector<RealVect>& a_cdrGradients,
                                  const RealVect&              a_E,
                                  const RealVect&              a_pos,
                                  const RealVect&              a_dx,
                                  const Real                   a_dt,
                                  const Real                   a_time,
                                  const Real                   a_kappa) const
{
  // Do substeps. We happen to know that we have m_reactionIntegrator.second substeps for the whole integration
  // interval.
  const int numSteps = std::ceil(a_dt / m_chemistryDt);

  for (int step = 0; step < numSteps; step++) {
    const Real dt   = a_dt / numSteps;
    const Real time = a_time + dt * step;

    switch (m_reactionIntegrator) {
    case ReactionIntegrator::ExplicitEuler: {
      this->integrateReactionsExplicitEuler(a_cdrDensities,
                                            a_photonProduction,
                                            a_rateCoefficients,
                                            a_cdrGradients,
                                            a_E,
                                            a_pos,
                                            a_dx,
                                            dt,
                                            time,
                                            a_kappa);

      break;
    }
    case ReactionIntegrator::ExplicitTrapezoidal: {
      this->integrateReactionsExplicitRK2(a_cdrDensities,
                                          a_photonProduction,
                                          a_rateCoefficients,
                                          a_cdrGradients,
                                          a_E,
                                          a_pos,
                                          a_dx,
                                          dt,
                                          time,
                                          a_kappa,
                                          1.0);

      break;
    }
    case ReactionIntegrator::ExplicitMidpoint: {
      this->integrateReactionsExplicitRK2(a_cdrDensities,
                                          a_photonProduction,
                                          a_rateCoefficients,
                                          a_cdrGradients,
                                          a_E,
                                          a_pos,
                                          a_dx,
                                          dt,
                                          time,
                                          a_kappa,
                                          0.5);

      break;
    }
    case ReactionIntegrator::ExplicitRK4: {
      this->integrateReactionsExplicitRK4(a_cdrDensities,
                                          a_photonProduction,
                                          a_rateCoefficients,
                                          a_cdrGradients,
                                          a_E,
                                          a_pos,
                                          a_dx,
                                          dt,
                                          time,
                                          a_kappa);

      break;
    }
    default: {
      MayDay::Error("CdrPlasmaJSON::integrateReactions - logic bust");
    }
    }
  }
}

void
CdrPlasmaJSON::fillSourceTerms(std::vector<Real>&           a_cdrSources,
                               std::vector<Real>&           a_rteSources,
                               const std::vector<Real>&     a_rateCoefficients,
                               const std::vector<Real>&     a_cdrDensities,
                               const std::vector<RealVect>& a_cdrGradients,
                               const RealVect&              a_E,
                               const RealVect&              a_pos,
                               const RealVect& /*a_dx*/,
                               const Real a_time,
                               const Real /*a_kappa*/) const
{
  // Electric field and reduce electric field.
  const Real E   = a_E.vectorLength();
  const Real N   = m_gasDensity(a_pos);
  const Real Etd = (E / (N * Units::Td));

  // Species energies, temperatures, mobilities and diffusion coefficients. Each is computed once, and only if the
  // reactions use it; the reactions never read the ones that are not computed.
  thread_local std::vector<Real> cdrMobilities;
  thread_local std::vector<Real> cdrDiffusionCoefficients;
  thread_local std::vector<Real> cdrTemperatures;
  thread_local std::vector<Real> cdrEnergies;

  cdrMobilities.resize(m_numCdrSpecies);
  cdrDiffusionCoefficients.resize(m_numCdrSpecies);
  cdrTemperatures.resize(m_numCdrSpecies);
  cdrEnergies.resize(m_numCdrSpecies);

  if (m_reactionsNeedEnergies) {
    this->computePlasmaSpeciesEnergies(cdrEnergies, a_pos, Etd, a_cdrDensities);
    this->computePlasmaSpeciesTemperatures(cdrTemperatures, cdrEnergies);
  }

  if (m_reactionsNeedMobilities) {
    this->computePlasmaSpeciesMobilities(cdrMobilities, a_pos, E, N, Etd, cdrEnergies);
  }

  if (m_reactionsNeedDiffusion) {
    this->computePlasmaSpeciesDiffusion(cdrDiffusionCoefficients, a_pos, E, N, Etd, cdrEnergies);
  }

  // Townsend ionization and attachment coefficients, if the reactions use them.
  const Real alpha = m_reactionsNeedAlpha ? this->computeAlpha(E, a_pos) : 0.0;
  const Real eta   = m_reactionsNeedEta ? this->computeEta(E, a_pos) : 0.0;

  // Set source terms to zero.
  for (auto& S : a_cdrSources) {
    S = 0.0;
  }

  // Set source terms to zero.
  for (auto& S : a_rteSources) {
    S = 0.0;
  }

  // Plasma reactions loop
  const int numReactions = static_cast<int>(m_plasmaReactions.size());

  for (int i = 0; i < numReactions; i++) {

    // Reaction and species involved in the reaction.
    const CdrPlasmaReactionJSON& reaction = m_plasmaReactions[i];

    const std::vector<int>& plasmaReactants = reaction.getPlasmaReactants();
    const std::vector<int>& plasmaProducts  = reaction.getPlasmaProducts();
    const std::vector<int>& photonProducts  = reaction.getPhotonProducts();

    // Compute the rate. This returns a volumetric rate in units of #/(m^3 * s) (or #/(m^2 * s) for Cartesian 2D).
    const Real k = this->computePlasmaReactionRate(i,
                                                   a_rateCoefficients,
                                                   a_cdrDensities,
                                                   cdrMobilities,
                                                   cdrDiffusionCoefficients,
                                                   cdrTemperatures,
                                                   cdrEnergies,
                                                   a_cdrGradients,
                                                   a_pos,
                                                   a_E,
                                                   E,
                                                   alpha,
                                                   eta,
                                                   a_time);

    // Remove consumption on the left-hand side.
    for (const auto& r : plasmaReactants) {
      a_cdrSources[r] -= k;
    }

    // Add mass on the right-hand side.
    for (const auto& p : plasmaProducts) {
      a_cdrSources[p] += k;
    }

    // Add photons on the right-hand side.
    for (const auto& p : photonProducts) {
      a_rteSources[p] += k;
    }

    // If there is an energy loss associated with this reaction, we need to add the losses to the corresponding energy
    // transport solvers.
    if (m_plasmaReactionHasEnergyLoss[i]) {
      const auto& energyLosses = m_plasmaReactionEnergyLosses.at(i);

      for (const auto& curReactionLoss : energyLosses) {
        const int& transportIndex = curReactionLoss.first;
        const int& energyIndex    = m_cdrTransportEnergyMap.at(transportIndex);

        const auto& lossMethod = (curReactionLoss.second).first;
        const auto& lossFactor = (curReactionLoss.second).second;

        switch (lossMethod) {
        case ReactiveEnergyLoss::AddMean: {
          a_cdrSources[energyIndex] += lossFactor * cdrEnergies[transportIndex] * k;

          break;
        }
        case ReactiveEnergyLoss::SubtractMean: {
          a_cdrSources[energyIndex] -= lossFactor * cdrEnergies[transportIndex] * k;

          break;
        }
        case ReactiveEnergyLoss::AddDirect: {
          a_cdrSources[energyIndex] += k;

          break;
        }
        case ReactiveEnergyLoss::SubtractDirect: {
          a_cdrSources[energyIndex] -= k;

          break;
        }
        case ReactiveEnergyLoss::External: {
          a_cdrSources[energyIndex] += lossFactor * k;

          break;
        }
        }
      }
    }
  }

  // Energy solvers should be incremented by v * n - D * grad(n)
  for (const auto& m : m_cdrTransportEnergyMap) {
    const int transportIdx = m.first;
    const int energyIdx    = m.second;

    const Real      mu    = cdrMobilities[transportIdx];
    const Real      D     = cdrDiffusionCoefficients[transportIdx];
    const Real      n     = a_cdrDensities[transportIdx];
    const RealVect& gradn = a_cdrGradients[transportIdx];

    const int Z = m_cdrSpecies[transportIdx]->getChargeNumber();

    int sgn = 0;

    if (Z > 0) {
      sgn = 1;
    }
    else if (Z < 0) {
      sgn = -1;
    }

    const RealVect flux = sgn * n * mu * a_E - (D * gradn);

    a_cdrSources[energyIdx] += -flux.dotProduct(a_E);
  }
}

void
CdrPlasmaJSON::integrateReactionsExplicitEuler(std::vector<Real>&           a_cdrDensities,
                                               std::vector<Real>&           a_photonProduction,
                                               const std::vector<Real>&     a_rateCoefficients,
                                               const std::vector<RealVect>& a_cdrGradients,
                                               const RealVect&              a_E,
                                               const RealVect&              a_pos,
                                               const RealVect&              a_dx,
                                               const Real                   a_dt,
                                               const Real                   a_time,
                                               const Real                   a_kappa) const
{
  // Per-thread storage. fillSourceTerms writes every entry.
  thread_local std::vector<Real> cdrSources;
  thread_local std::vector<Real> rteSources;

  cdrSources.resize(m_numCdrSpecies);
  rteSources.resize(m_numRtSpecies);

  this->fillSourceTerms(cdrSources,
                        rteSources,
                        a_rateCoefficients,
                        a_cdrDensities,
                        a_cdrGradients,
                        a_E,
                        a_pos,
                        a_dx,
                        a_time,
                        a_kappa);

  // Advance states.
  for (int i = 0; i < m_numCdrSpecies; i++) {
    a_cdrDensities[i] += cdrSources[i] * a_dt;
  }

  for (int i = 0; i < m_numRtSpecies; i++) {
    a_photonProduction[i] += rteSources[i] * a_dt;
  }
}

void
CdrPlasmaJSON::integrateReactionsExplicitRK2(std::vector<Real>&           a_cdrDensities,
                                             std::vector<Real>&           a_photonProduction,
                                             const std::vector<Real>&     a_rateCoefficients,
                                             const std::vector<RealVect>& a_cdrGradients,
                                             const RealVect&              a_E,
                                             const RealVect&              a_pos,
                                             const RealVect&              a_dx,
                                             const Real                   a_dt,
                                             const Real                   a_time,
                                             const Real                   a_kappa,
                                             const Real                   a_tableuAlpha) const
{
  const Real c1 = 1.0 - 1.0 / (2.0 * a_tableuAlpha);
  const Real c2 = 1.0 / (2.0 * a_tableuAlpha);

  // Per-thread storage for k1- and k2- coefficients, and intermediate states. Every entry is written before it is read.
  thread_local std::vector<Real> cdrK1;
  thread_local std::vector<Real> cdrK2;
  thread_local std::vector<Real> cdrY1;

  thread_local std::vector<Real> rteK1;
  thread_local std::vector<Real> rteK2;

  cdrK1.resize(m_numCdrSpecies);
  cdrK2.resize(m_numCdrSpecies);
  cdrY1.resize(m_numCdrSpecies);

  rteK1.resize(m_numRtSpecies);
  rteK2.resize(m_numRtSpecies);

  // Compute k1 coefficient and fill intermediate states.
  this->fillSourceTerms(cdrK1,
                        rteK1,
                        a_rateCoefficients,
                        a_cdrDensities,
                        a_cdrGradients,
                        a_E,
                        a_pos,
                        a_dx,
                        a_time,
                        a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    cdrY1[i] = a_cdrDensities[i] + a_tableuAlpha * a_dt * cdrK1[i];
  }

  // Compute k2 coefficient and advance to final state.
  this->fillSourceTerms(cdrK2, rteK2, a_rateCoefficients, cdrY1, a_cdrGradients, a_E, a_pos, a_dx, a_time, a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    a_cdrDensities[i] = a_cdrDensities[i] + a_dt * (c1 * cdrK1[i] + c2 * cdrK2[i]);
  }

  for (int i = 0; i < m_numRtSpecies; i++) {
    a_photonProduction[i] += a_dt * (c1 * rteK1[i] + c2 * rteK2[i]);
  }
}

void
CdrPlasmaJSON::integrateReactionsExplicitRK4(std::vector<Real>&           a_cdrDensities,
                                             std::vector<Real>&           a_photonProduction,
                                             const std::vector<Real>&     a_rateCoefficients,
                                             const std::vector<RealVect>& a_cdrGradients,
                                             const RealVect&              a_E,
                                             const RealVect&              a_pos,
                                             const RealVect&              a_dx,
                                             const Real                   a_dt,
                                             const Real                   a_time,
                                             const Real                   a_kappa) const
{
  // TLDR: We are integrating over an interval (a_time, a_time + a_dt). The integration rule for dy/dt = f(y,t) is
  //
  //          y(t+dt) = y0 + a_dt/6 * (k1 + 2*k2 + 2*k3 + k4)
  //
  //       where
  //
  //          k1 = f(t     , y(t)            )
  //          k2 = f(t+dt/2, y(t) + 0.5*dt*k1)
  //          k3 = f(t+dt/2, y(t) + 0.5*dt*k2)
  //          k4 = f(t+dt  , y(t) +     dt*k3)

  // Per-thread storage for Runge-Kutta k-coefficients and intermediate states. Every entry is written before it is
  // read.
  thread_local std::vector<Real> cdrK1;
  thread_local std::vector<Real> cdrK2;
  thread_local std::vector<Real> cdrK3;
  thread_local std::vector<Real> cdrK4;
  thread_local std::vector<Real> cdrY1;

  thread_local std::vector<Real> rteK1;
  thread_local std::vector<Real> rteK2;
  thread_local std::vector<Real> rteK3;
  thread_local std::vector<Real> rteK4;

  cdrK1.resize(m_numCdrSpecies);
  cdrK2.resize(m_numCdrSpecies);
  cdrK3.resize(m_numCdrSpecies);
  cdrK4.resize(m_numCdrSpecies);
  cdrY1.resize(m_numCdrSpecies);

  rteK1.resize(m_numRtSpecies);
  rteK2.resize(m_numRtSpecies);
  rteK3.resize(m_numRtSpecies);
  rteK4.resize(m_numRtSpecies);

  // Compute k1-coefficients and intermediate states
  this->fillSourceTerms(cdrK1,
                        rteK1,
                        a_rateCoefficients,
                        a_cdrDensities,
                        a_cdrGradients,
                        a_E,
                        a_pos,
                        a_dx,
                        a_time,
                        a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    cdrY1[i] = a_cdrDensities[i] + 0.5 * a_dt * cdrK1[i];
  }

  // Compute k2-coefficients and intermediate states
  this->fillSourceTerms(cdrK2, rteK2, a_rateCoefficients, cdrY1, a_cdrGradients, a_E, a_pos, a_dx, a_time, a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    cdrY1[i] = a_cdrDensities[i] + 0.5 * a_dt * cdrK2[i];
  }

  // Compute k3-coefficients and intermediate states
  this->fillSourceTerms(cdrK3, rteK3, a_rateCoefficients, cdrY1, a_cdrGradients, a_E, a_pos, a_dx, a_time, a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    cdrY1[i] = a_cdrDensities[i] + a_dt * cdrK3[i];
  }

  // Compute k4-coefficients and final states.
  this->fillSourceTerms(cdrK4, rteK4, a_rateCoefficients, cdrY1, a_cdrGradients, a_E, a_pos, a_dx, a_time, a_kappa);

  for (int i = 0; i < m_numCdrSpecies; i++) {
    a_cdrDensities[i] = a_cdrDensities[i] + a_dt * (cdrK1[i] + 2.0 * cdrK2[i] + 2.0 * cdrK3[i] + cdrK4[i]) / 6.0;
  }

  for (int i = 0; i < m_numRtSpecies; i++) {
    a_photonProduction[i] += a_dt * (rteK1[i] + 2.0 * rteK2[i] + 2.0 * rteK3[i] + rteK4[i]) / 6.0;
  }
}

#include <CD_NamespaceFooter.H>
#include <utility>
